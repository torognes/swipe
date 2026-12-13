/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2014 Torbjorn Rognes, University of Oslo, 
    Oslo University Hospital and Sencel Bioinformatics AS

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

    Contact: Torbjorn Rognes <torognes@ifi.uio.no>, 
    Department of Informatics, University of Oslo, 
    PO Box 1080 Blindern, NO-0316 Oslo, Norway
*/

#include "swipe.h"  // SearchRun
#include "hits/hit_list.h"  // QueryResults, HitList, hit_entry, query_id
#include "hits/formats.h"  // the printers of the output formats
#include "print_view.h"  // fprint, fprint_integer
#include "blastkar_partial.h"  // length_adjustment
#include "fatal_allocator.h"  // Buffer
#include "symbol_type.h"  // database_is_translated, query_is_translated, SymbolType
#include "view.h"  // make_view, View
#include "align.h"  // align
#include "blastdb/database.h"  // blastdb::getheader, blastdb::getsequence, blastdb::getsequence_ntlength, blastdb::make_header_reader, ...
#include "fatal.h"  // fatal
#include "hits.h"  // QueryResultsPtr, Hit, hits_align, hits_enter, ...
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // OutputFormat, Parameters, QueryStrands
#include "query.h"  // Query
#include "stats.h"  // stats_getparams, StatisticsLookup, stats_getparams_nt
#include "strands.h"  // codon_length, frame_count, frame_index, frames_per_strand, ...
#include <algorithm>  // std::min, std::move_backward, std::sort
#include <cassert>
#include <cmath>  // std::isnan
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t, INT64_C
#include <cstdio>  // std::FILE
#include <iterator>  // std::next
#include <limits>
#include <mutex>  // std::mutex, std::lock_guard
#include <numeric>  // std::iota
#include <tuple>  // std::make_tuple

// the hit list (hits/hit_list.h)
using hits::Statistics;
using hits::HitList;
using hits::hits_entry;
using hits::hit_entry;
using hits::no_hit_left_out;
using hits::query_id;

/* gap penalties of the ungapped rows of the NCBI score matrix tables
   (INT2_MAX, see blastkar_partial.cc) */
constexpr long ungapped_penalty = 32767;

// the natural logarithm of 2: bit scores are in base 2
constexpr double ln_2 = 0.693147180559945309417;

namespace {

// the parameters of a lookup, if found: true (statistics available), or false
auto take_statistics(Statistics & statistics, StatisticsLookup const & lookup) -> bool
{
  if (not lookup.found)
  {
    return false;
  }
  statistics.lambda = lookup.values.lambda;
  statistics.K = lookup.values.K;
  statistics.H = lookup.values.H;
  statistics.alpha = lookup.values.alpha;
  statistics.beta = lookup.values.beta;
  return true;
}

// the most hits of a database sequence: one per searched pair of a
// query strand or frame and a database frame
auto hits_per_sequence(Parameters const & parameters) -> std::int64_t
{
  auto const strands = static_cast<std::int64_t>(strand_count);
  auto const frames = static_cast<std::int64_t>(frames_per_strand);
  auto const all_frames = static_cast<std::int64_t>(frame_count);
  auto const query_strands =
    (parameters.querystrands == QueryStrands::both) ? strands : 1;

  if (parameters.symtype == SymbolType::blastn)
  {
    return query_strands;
  }
  if (parameters.symtype == SymbolType::blastx)
  {
    return query_strands * frames;
  }
  if (parameters.symtype == SymbolType::tblastn)
  {
    return all_frames;
  }
  if (parameters.symtype == SymbolType::tblastx)
  {
    return query_strands * frames * all_frames;
  }
  return 1;  // blastp, sound
}

// effective length of the database in the search space: its length
// minus the length adjustment of each of its sequences, computed in
// 64 bits (KI-40: an int product overflowed for large databases)
constexpr auto effective_db_length(std::int64_t const db_length,
                                   std::int64_t const sequence_count,
                                   std::int64_t const length_adjustment) -> std::int64_t
{
  return db_length - (sequence_count * length_adjustment);
}

static_assert(effective_db_length(1000, 10, 3) == 970, "search space");

// 50 million sequences, adjustment of 100: the product (5e9) does not
// fit in an int (KI-40)
static_assert(effective_db_length(INT64_C(20000000000), 50000000, 100) == INT64_C(15000000000),
              "search space of a large database (KI-40)");

// the order of the hits for the alignment step: the hits to align
// first, then by query strand and frame, sequence, database strand and
// frame
auto hits_less(HitList const & hit_list, long const lhs, long const rhs) -> bool
{
  auto const & a = hit_entry(hit_list, lhs);
  auto const & b = hit_entry(hit_list, rhs);
  bool const a_unaligned = lhs >= hit_list.alignments;
  bool const b_unaligned = rhs >= hit_list.alignments;
  return std::make_tuple(a_unaligned, a.qstrand, a.qframe, a.seqno, a.dstrand, a.dframe) <
    std::make_tuple(b_unaligned, b.qstrand, b.qframe, b.seqno, b.dstrand, b.dframe);
}

// score thresholds computed from E-values can be infinite (e.g. an
// empty database, Kmn = 0) or beyond the range of long: converting
// them with a cast is undefined behaviour (KI-7)
auto threshold_to_long(double const value) -> long
{
  assert(not std::isnan(value));
  constexpr auto upper_limit = static_cast<double>(std::numeric_limits<long>::max());
  constexpr auto lower_limit = static_cast<double>(std::numeric_limits<long>::min());
  if (value >= upper_limit)
  {
    return std::numeric_limits<long>::max();
  }
  if (value <= lower_limit)
  {
    return std::numeric_limits<long>::min();
  }
  return static_cast<long>(value);
}

// the search space of a query of qlen residues against a database of
// db_length residues (or -z effdbsize, when set) and seqcount
// sequences, with the length adjustment, from the Karlin-Altschul
// parameters of statistics (statistics.available)
auto set_search_space(Statistics & statistics, long const qlen,
                      std::int64_t const db_length, std::int64_t const seqcount,
                      std::int64_t const effdbsize) -> void
{
  assert(statistics.available);
  statistics.logK = log(statistics.K);
  statistics.lambda_d_log2 = statistics.lambda / ln_2;
  statistics.logK_d_log2 = statistics.logK / ln_2;

  std::int64_t dlen = 0;
  if (effdbsize > 0)
  {
    dlen = effdbsize;
  }
  else
  {
    dlen = db_length;
  }

  int const lenadj = length_adjustment(statistics.K, statistics.logK, statistics.alpha / statistics.lambda, statistics.beta,
                                       qlen, dlen, seqcount);

  //      fprintf(stderr, "lenadj: %d\n", lenadj);

  std::int64_t const m = qlen - lenadj;

  std::int64_t const n = (effdbsize > 0)
    ? effdbsize
    : effective_db_length(dlen, seqcount, lenadj);

  statistics.Kmn = statistics.K * static_cast<double>(m) * static_cast<double>(n);
  statistics.length_adjustment = lenadj;
  statistics.search_space = static_cast<double>(m) * static_cast<double>(n);
}

}  // anonymous namespace

auto QueryResultsDelete::operator()(QueryResults * const results) const noexcept -> void
{
  delete results;
}

auto hits_sort(QueryResults const & results) -> Buffer<long>
{
  auto const & hit_list = results.hits;
  Buffer<long> hits_sorted(static_cast<std::size_t>(hit_list.count));
  std::iota(hits_sorted.begin(), hits_sorted.end(), 0L);
  std::sort(hits_sorted.begin(), hits_sorted.end(),
            [&hit_list](long const lhs, long const rhs) { return hits_less(hit_list, lhs, rhs); });
  return hits_sorted;
}

auto hits_enter(QueryResults & results, long seqno, long score,
                HitStrands const & strands) -> void
{
  auto & hit_list = results.hits;

  // show_progress();

  //  fprintf(out, "Entering score %u from sequence no %u.\n", score, seqno);
  
  // find correct place

  std::lock_guard<std::mutex> const lock(hit_list.mutex);

  if (score > hit_list.upper_score_threshold)
  {
    hit_list.obvious++;
  }

  if (score >= hit_list.init_threshold)
  {
    hit_list.totalhits++;
  }

  // the list is full: this hit, or the last hit of the list, is left
  // out (the lower score of the two)
  if ((hit_list.count == hit_list.keep) and
      (score >= hit_list.init_threshold) and
      (score <= hit_list.upper_score_threshold))
  {
    auto const left_out = (hit_list.keep > 0) ?
      std::min(score, hit_entry(hit_list, hit_list.keep - 1).score) : score;
    hit_list.best_left_out = std::max(hit_list.best_left_out, left_out);
  }

  if ((score < hit_list.score_threshold) || (score > hit_list.upper_score_threshold))
  {
    return;
  }

  long place = hit_list.count;

  while ((place > 0) && ((score > hit_entry(hit_list, place-1).score) ||
			 ((score == hit_entry(hit_list, place-1).score) &&
			  (seqno > hit_entry(hit_list, place-1).seqno))))
  {
    place--;
  }

  // move entries down
  
  long const move = (hit_list.count < hit_list.keep ? hit_list.count : hit_list.keep - 1) - place;

  //  fprintf(out, "Inserting at place %d, moving %d.\n", place, move);

  if (move > 0)
  {
    // entries place to place + move - 1 shift to place + 1 to place + move
    assert(static_cast<std::size_t>(place + move) < hit_list.entries.size());
    auto const first = std::next(hit_list.entries.begin(), place);
    auto const last = std::next(first, move);
    std::move_backward(first, last, std::next(last));
  }

  // fill new entry

  if (place < hit_list.keep)
  {
    hit_entry(hit_list, place).seqno = seqno;
    hit_entry(hit_list, place).qstrand = strands.qstrand;
    hit_entry(hit_list, place).qframe = strands.qframe;
    hit_entry(hit_list, place).dstrand = strands.dstrand;
    hit_entry(hit_list, place).dframe = strands.dframe;
    hit_entry(hit_list, place).score = score;
    // set by hits_enter_align_hint(), for the hits to align
    hit_entry(hit_list, place).align_hint = -1;
    hit_entry(hit_list, place).bestq = -1;
    if (hit_list.count < hit_list.keep)
    {
      hit_list.count++;
    }
  }
  
  // no hit is kept with -v 0 -b 0: the list is empty (KI-10)
  if ((hit_list.keep > 0) and (hit_list.count == hit_list.keep))
  {
    hit_list.score_threshold = hit_entry(hit_list, hit_list.keep - 1).score;
  }

}

auto hits_getcount(QueryResults const & results) -> long
{
  return results.hits.count;
}

auto hits_gethit(QueryResults const & results, long i) -> Hit
{
  auto const & h = hit_entry(results.hits, i);
  return {h.seqno, h.score, {h.qstrand, h.qframe, h.dstrand, h.dframe}};
}

auto hits_enter_align_hint(QueryResults & results, long i, long q_end, long d_end) -> void
{
  auto & entry = hit_entry(results.hits, i);
  entry.bestq = q_end;
  entry.align_hint = d_end;
}

auto hits_init(std::FILE * const out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> QueryResultsPtr
{
  QueryResultsPtr results(new QueryResults(query));
  auto & hit_list = results->hits;
  auto & statistics = results->statistics;

  long const descriptions = parameters.maxmatches;
  long const max_alignments = parameters.alignments;
  long const minscore = parameters.minscore;
  long const maxscore = parameters.maxscore;
  double const min_expect = parameters.minexpect;
  double const max_expect = parameters.expect;
  auto const show_nostats = (parameters.view == OutputFormat::plain);

  hit_list.descriptions = descriptions;
  hit_list.alignments = max_alignments;
  hit_list.keep = descriptions > max_alignments ? descriptions : max_alignments;
  
  auto const maxhits = summary.masked_seqcount * hits_per_sequence(parameters);

  hit_list.keep = static_cast<long>(std::min<std::int64_t>(hit_list.keep, maxhits));

  hit_list.obvious = 0;
  hit_list.count = 0;
  hit_list.best_left_out = no_hit_left_out;
  hit_list.entries.clear();
  hit_list.entries.resize(static_cast<std::size_t>(hit_list.keep));

  std::int64_t seqcount = 0;
  std::int64_t symcount = 0;

  if (summary.masked)
  {
    seqcount = summary.masked_seqcount;
    symcount = summary.masked_symcount;
  }
  else
  {
    seqcount = summary.seqcount;
    symcount = summary.symcount;
  }

  //fprintf(out, "matrix=%s, go=%ld, ge=%ld\n", matrixname, gapopen, gapextend);

  statistics.available = false;

  if (parameters.symtype == SymbolType::blastn)
  {
    statistics.available = take_statistics(statistics, stats_getparams_nt({parameters.matchscore, parameters.mismatchscore},
                                                                          {parameters.gapopen, parameters.gapextend}));
    if (statistics.available)
    {

      /*
      fprintf(out, "Params: lambda=%6.3g K=%6.3g H=%6.3g alpha=%6.3g beta=%6.3g\n",
	      lambda, K, H, alpha, beta);
      */

      long const qlen = query.nt[0].len;
      set_search_space(statistics, qlen, symcount, seqcount, parameters.effdbsize);
    }
  }
  else if (parameters.symtype != SymbolType::sound)
  {
    if (parameters.symtype == SymbolType::tblastx)
    {
      statistics.available = take_statistics(statistics, stats_getparams(parameters.matrixname,
                                                                         {ungapped_penalty, ungapped_penalty}));
    }
    else
    {
      statistics.available = take_statistics(statistics, stats_getparams(parameters.matrixname,
                                                                         {parameters.gapopen, parameters.gapextend}));
    }

    if (statistics.available)
    {
      long qlen = query.aa[0].len;
      if (query_is_translated(parameters.symtype))
      {
	qlen = query.nt[0].len / codon_length;
      }

      auto const db_length = database_is_translated(parameters.symtype) ? (symcount / codon_length) : symcount;
      set_search_space(statistics, qlen, db_length, seqcount, parameters.effdbsize);
    }
  }
  statistics.db_sequences = seqcount;
  statistics.db_residues = symcount;

  /* ungapped statistical parameters (-m 99): the (0, 0) rows of the
     nucleotide tables, the ungapped rows of the matrix tables; the
     gapped values when there are none (KI-31) */
  statistics.ungapped_lambda = statistics.lambda;
  statistics.ungapped_K = statistics.K;
  statistics.ungapped_H = statistics.H;
  StatisticsLookup ungapped {false, {0, 0, 0, 0, 0}};
  if (parameters.symtype == SymbolType::blastn)
  {
    ungapped = stats_getparams_nt({parameters.matchscore, parameters.mismatchscore}, {0, 0});
  }
  else if (parameters.symtype != SymbolType::sound)
  {
    ungapped = stats_getparams(parameters.matrixname, {ungapped_penalty, ungapped_penalty});
  }
  if (ungapped.found)
  {
    statistics.ungapped_lambda = ungapped.values.lambda;
    statistics.ungapped_K = ungapped.values.K;
    statistics.ungapped_H = ungapped.values.H;
  }

  hit_list.score_threshold = minscore;
  hit_list.upper_score_threshold = maxscore;
  
  if (statistics.available)
  {
    auto const minscore_expect = threshold_to_long(ceil(- log(max_expect / statistics.Kmn) / statistics.lambda));
    if (minscore_expect > minscore)
    {
      hit_list.score_threshold = minscore_expect;
    }

    if (min_expect > 0.0)
    {
      auto const maxscore_expect = threshold_to_long(floor(- log(min_expect / statistics.Kmn) / statistics.lambda));
      if (maxscore_expect < maxscore)
      {
	hit_list.upper_score_threshold = maxscore_expect;
      }
    }
  }
  else
  {
    if (show_nostats)
    {
      fprint(out, "Statistical parameters are not available for the scoring system specified.\nBit scores and E-values will not be computed.\n\n");
    }
    // every Hsp of BLAST XML has a bit score and an E-value (GitHub #2)
    if (parameters.view == OutputFormat::blast_xml)
    {
      fatal("Statistical parameters are not available for the scoring system specified: BLAST XML output (-m 5) needs E-values.");
    }
  }

  hit_list.init_threshold = hit_list.score_threshold;

  //  fprintf(out, "scorethreshold: %ld\n", scorethreshold);

  return results;
}

auto hits_align(Parameters const & parameters, ScoreMatrix63 const & scores,
                QueryResults & results, blastdb::Reader & t, long i) -> void
{
  auto & hit_list = results.hits;
  auto const & query = results.query;
  struct hits_entry * h = &hit_entry(hit_list, i);

  blastdb::mapheaders(*t.headers, h->seqno, h->seqno);

  auto const header = blastdb::getheader(*t.headers, h->seqno);
  h->header_address.assign(header.begin(), header.end());

  // the sequence length is needed for every hit shown (-m 7 <len>,
  // KI-37), the sequence itself only for hits with an alignment
  blastdb::mapsequences(*t.sequences, h->seqno, h->seqno);

  View<char> const sequence = blastdb::getsequence(*t.sequences, h->seqno, {h->dstrand, h->dframe}, 0);
  h->dlen = static_cast<long>(sequence.size());
  // the nucleotide length of a translated database sequence (0 for
  // the other search types, as before)
  bool const translated = database_is_translated(parameters.symtype);
  h->dlennt = translated ? blastdb::getsequence_ntlength(*t.sequences, h->seqno) : 0;

  if (i < hit_list.alignments)
  {
    h->dseq.assign(sequence.begin(), sequence.end());
    
    auto const & query_sequence = (parameters.symtype == SymbolType::blastn) ?
      query.nt[0] : query.aa[frame_index(h->qstrand, h->qframe)];

    // give hint of alignment end

    if ((h->bestq > 0) && (h->align_hint != 0))
    {
      h->score_align = h->score;
      h->align_q_end = h->bestq;
      h->align_d_end = h->align_hint;
    }
    else
    {
      h->score_align = 0;
      h->align_q_end = 0;
      h->align_d_end = 0;
    }

    auto const region = align(query_sequence.view(),
			      make_view(h->dseq),
			      scores,
			      {parameters.gapopen, parameters.gapextend},
			      {0, 0, h->align_q_end, h->align_d_end, h->score_align},
			      h->alignment);
    h->align_q_start = region.a_begin;
    h->align_d_start = region.b_begin;
    h->align_q_end = region.a_end;
    h->align_d_end = region.b_end;
    h->score_align = region.score;
  }
}

auto hits_show_begin(std::FILE * const out, OutputFormat view) -> void
{
  if (view == OutputFormat::plain)
  {
    hits::hits_show_begin_plain(out);
  }
  else if (view == OutputFormat::xml)
  {
    hits::hits_show_begin_xml(out);
  }
  else if (view == OutputFormat::paralign_xml)
  {
    hits::hits_show_begin_xml_paralign(out);
  }
}

auto hits_show_end(std::FILE * const out, Parameters const & parameters, long const queries) -> void
{
  auto const view = parameters.view;
  if (view == OutputFormat::blast_xml)
  {
    hits::hits_show_end_xml_blast(out, parameters, queries);
  }
  else if (view == OutputFormat::xml)
  {
    hits::hits_show_end_xml(out);
  }
  else if (view == OutputFormat::paralign_xml)
  {
    hits::hits_show_end_xml_paralign(out);
  }
}

// --show_best N (GitHub #37): only the hits with one of the N best
// scores are kept, before the alignments are computed. The list is
// sorted by decreasing score. A warning is printed when a hit left out
// of the full list (-v, -b) has one of these scores
auto hits_keep_best(Parameters const & parameters, QueryResults & results) -> void
{
  auto & hit_list = results.hits;
  auto const & query = results.query;
  auto const best_scores = parameters.show_best;
  assert(best_scores >= 0);
  if (best_scores == 0)
  {
    return;
  }

  long kept = 0;
  long scores = 0;  // different scores among the hits kept
  long last_score = 0;
  for (auto const & hit : make_view(hit_list.entries).first(static_cast<std::size_t>(hit_list.count)))
  {
    auto const is_new_score = (kept == 0) or (hit.score != last_score);
    if (is_new_score and (scores == best_scores))
    {
      break;
    }
    if (is_new_score)
    {
      ++scores;
      last_score = hit.score;
    }
    ++kept;
  }
  hit_list.count = kept;

  // the hits left out score at most the last hit of the list: they
  // have one of the best scores if the list holds fewer than N
  // different scores, or if they tie with the last score kept
  auto const has_best_score = (hit_list.best_left_out != no_hit_left_out) and
    ((scores < best_scores) or (hit_list.best_left_out >= last_score));
  if (not has_best_score)
  {
    return;
  }
  fprint(stderr, "Warning: query ");
  fprint(stderr, query_id(query.description));
  fprint(stderr, ": the list of hits is full, some hits with one of the ");
  fprint_integer(stderr, best_scores);
  fprint(stderr, " best scores are not shown (increase --num_descriptions and --num_alignments)\n");
}

auto hits_show(std::FILE * const out, Parameters const & parameters, ScoreMatrix63 const & scores,
               Database const & database, QueryResults const & results,
               SearchRun const & run) -> void
{
  auto const & hit_list = results.hits;
  OutputFormat const view = parameters.view;

  // compute number of hits and alignments to actually show

  long const count = hit_list.count;
  hits::ShownHits const shown {std::min(count, hit_list.descriptions),
                         std::min(count, hit_list.alignments)};

  auto const t = blastdb::make_header_reader(database);

  if(view == OutputFormat::plain)
  {
    hits::hits_show_plain(out, parameters, scores, results, shown, *t);
  }
  else if (view == OutputFormat::blast_xml)
  {
    hits::hits_show_xml_blast(out, parameters, scores, results, run, shown, *t);
  }
  else if (view==OutputFormat::xml)
  {
    hits::hits_show_xml(out, parameters, scores, results, shown, *t);
  }
  else if ((view==OutputFormat::tabular)||(view==OutputFormat::tabular_with_comments))
  {
    auto const comments = (view == OutputFormat::tabular_with_comments) ?
      hits::TabularComments::with : hits::TabularComments::without;
    hits::hits_show_tsv(out, parameters, scores, results, shown, comments, *t);
  }
  else if (view==OutputFormat::paralign_xml)
  {
    hits::hits_show_xml_paralign(out, parameters, scores, results, run, blastdb::summary(database),
                           shown, *t);
  }
}
