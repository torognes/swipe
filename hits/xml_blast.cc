/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2013 Torbjorn Rognes, University of Oslo,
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

#include "hits/formats.h"
#include "swipe.h"  // swipe_name_and_version, SearchRun
#include "hits/alignment.h"  // aligned_hit, whole_align
#include "hits/xml_print.h"  // xml_print
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include "hits/hit_list.h"  // hits::bit_score_of, hits::expect_value_of, hits::hit_entry
#include "symbol_type.h"  // database_is_translated, query_is_nucleotide, query_is_translated, SymbolType
#include "view.h"  // make_view, View
#include "blastdb/database.h"  // blastdb::HeaderReader, blastdb::parse_header
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // Parameters
#include "query.h"  // Query
#include <algorithm>  // std::transform
#include <cassert>
#include <cctype>  // std::toupper
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t
#include <cstdio>  // fprintf, std::FILE
#include <initializer_list>
#include <string>
#include <utility>  // std::swap
#include <vector>

namespace hits {

namespace {

// BLAST XML (-m 5, GitHub #2): the classic NCBI_BlastOutput.dtd of
// BLAST+ -outfmt 5. One Iteration per query; only the aligned hits
// (-b), each a Hit with one Hsp (a database sequence found on two
// strands or frames is two Hits)

// the name of the program, as BLAST names it (readers dispatch on it)
auto blast_program_name(SymbolType const symbol_type) -> char const *
{
  switch (symbol_type)
  {
  case SymbolType::blastn:
    return "blastn";
  case SymbolType::blastx:
    return "blastx";
  case SymbolType::tblastn:
    return "tblastn";
  case SymbolType::tblastx:
    return "tblastx";
  default:
    return "blastp";
  }
}

// the length of the query, in nucleotides for nucleotide queries
auto blast_query_length(Query const & query, SymbolType const symbol_type) -> long
{
  auto const nucleotide_query = query_is_nucleotide(symbol_type);
  return nucleotide_query ? query.nt[0].len : query.aa[0].len;
}

// an element of one line: "<name>text</name>", text escaped as XML
auto blast_xml_element(std::FILE * const out, char const * const indent, char const * const name,
                       View<char> const text) -> void
{
  fprint(out, as_c_string(indent));
  fprint(out, '<');
  fprint(out, as_c_string(name));
  fprint(out, '>');
  xml_print(out, text);
  fprint(out, "</");
  fprint(out, as_c_string(name));
  fprint(out, ">\n");
}

auto blast_xml_integer(std::FILE * const out, char const * const indent, char const * const name,
                       std::int64_t const value) -> void
{
  fprint(out, as_c_string(indent));
  fprint(out, '<');
  fprint(out, as_c_string(name));
  fprint(out, '>');
  fprint_integer(out, value);
  fprint(out, "</");
  fprint(out, as_c_string(name));
  fprint(out, ">\n");
}

// a real number, as BLAST+ prints them (%g: 6 significant digits)
auto blast_xml_real(std::FILE * const out, char const * const indent, char const * const name,
                    double const value) -> void
{
  fprintf(out, "%s<%s>%g</%s>\n", indent, name, value, name);
}

// the query ID of BLAST+ when the query deflines are not parsed
auto blast_query_id(long const query_index) -> std::string
{
  return "Query_" + std::to_string(query_index + 1);
}

// the head of the document, with the first query (an empty query if
// there is none: nullptr)
auto blast_xml_head(std::FILE * const out, Parameters const & parameters,
                    Query const * const query) -> void
{
  auto const query_index = 0L;
  fprint(out, "<?xml version=\"1.0\"?>\n");
  fprint(out, "<!DOCTYPE BlastOutput PUBLIC \"-//NCBI//NCBI BlastOutput/EN\" \"http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd\">\n");
  fprint(out, "<BlastOutput>\n");
  blast_xml_element(out, "  ", "BlastOutput_program",
                    as_c_string(blast_program_name(parameters.symtype)));
  blast_xml_element(out, "  ", "BlastOutput_version", as_c_string(swipe_name_and_version));
  blast_xml_element(out, "  ", "BlastOutput_reference",
                    as_c_string("T. Rognes (2011) Faster Smith-Waterman database searches with inter-sequence SIMD parallelisation, BMC Bioinformatics, 12:221."));
  blast_xml_element(out, "  ", "BlastOutput_db", as_c_string(parameters.databasename));
  if (query != nullptr)
  {
    blast_xml_element(out, "  ", "BlastOutput_query-ID", make_view(blast_query_id(query_index)));
    blast_xml_element(out, "  ", "BlastOutput_query-def", make_view(query->description));
    blast_xml_integer(out, "  ", "BlastOutput_query-len",
                      blast_query_length(*query, parameters.symtype));
  }
  else
  {
    blast_xml_element(out, "  ", "BlastOutput_query-ID", View<char>{});
    blast_xml_element(out, "  ", "BlastOutput_query-def", View<char>{});
    blast_xml_integer(out, "  ", "BlastOutput_query-len", 0);
  }
  fprint(out, "  <BlastOutput_param>\n");
  fprint(out, "    <Parameters>\n");
  if (parameters.symtype != SymbolType::blastn)
  {
    blast_xml_element(out, "      ", "Parameters_matrix", as_c_string(parameters.matrixname));
  }
  blast_xml_real(out, "      ", "Parameters_expect", parameters.expect);
  if (parameters.symtype == SymbolType::blastn)
  {
    blast_xml_integer(out, "      ", "Parameters_sc-match", parameters.matchscore);
    blast_xml_integer(out, "      ", "Parameters_sc-mismatch", parameters.mismatchscore);
  }
  blast_xml_integer(out, "      ", "Parameters_gap-open", parameters.gapopen);
  blast_xml_integer(out, "      ", "Parameters_gap-extend", parameters.gapextend);
  // no low-complexity filter
  blast_xml_element(out, "      ", "Parameters_filter", as_c_string("F"));
  fprint(out, "    </Parameters>\n");
  fprint(out, "  </BlastOutput_param>\n");
  fprint(out, "<BlastOutput_iterations>\n");
}

// the identifier of a defline (up to its first space), and the rest
struct BlastDefline
{
  View<char> id;
  View<char> title;
};

auto split_defline(std::string const & defline) -> BlastDefline
{
  auto const text = make_view(defline);
  auto const space = defline.find(' ');
  if (space == std::string::npos)
  {
    return {text, View<char>{}};
  }
  return {text.first(space), text.drop(space + 1)};
}

// the accession of a sequence identifier, as BLAST+ reports it: the
// gi is skipped when another identifier follows; "gnl|db|tag" gives
// tag, "pdb|1ABC|A" gives 1ABC_A, "db|acc.version|name" gives acc,
// and an identifier without a bar is its own accession
auto blast_accession(View<char> const id) -> std::string
{
  std::vector<std::string> fields;
  std::string field;
  for (auto const symbol : id)
  {
    if (symbol == '|')
    {
      fields.push_back(field);
      field.clear();
    }
    else
    {
      field += symbol;
    }
  }
  fields.push_back(field);

  std::size_t first = 0;
  if ((fields.size() > 2) && (fields[0] == "gi"))
  {
    first = 2;
  }
  auto const count = fields.size() - first;
  if (count == 1)
  {
    return fields[first];
  }
  auto const & type = fields[first];
  auto const & second = fields[first + 1];
  if ((type == "gnl") && (count > 2))
  {
    return fields[first + 2];
  }
  if ((type == "pdb") && (count > 2) && (not fields[first + 2].empty()))
  {
    return second + "_" + fields[first + 2];
  }
  auto const dot = second.find('.');
  return (dot == std::string::npos) ? second : second.substr(0, dot);
}

// the positions of a translated sequence are reported from the lowest
// to the highest (BLAST+), whatever the strand
auto ascending(long & from, long & to) -> void
{
  if (from > to)
  {
    std::swap(from, to);
  }
}

// a frame as BLAST numbers it: 1 to 3, negative on the minus strand
auto blast_frame(long const strand, long const frame) -> long
{
  return (strand != 0) ? -(frame + 1) : (frame + 1);
}

}  // anonymous namespace

auto hits_show_xml_blast(std::FILE * const out, Parameters const & parameters,
                         ScoreMatrix63 const & scores,
                         QueryResults const & results,
                         SearchRun const & run,
                         ShownHits const & shown,
                         blastdb::HeaderReader & t) -> void
{
  auto const & hit_list = results.hits;
  auto const & statistics = results.statistics;
  auto const & query = results.query;
  auto const symtype = parameters.symtype;
  auto const translated_query = query_is_translated(symtype);
  auto const translated_db = database_is_translated(symtype);

  if (run.queryno == 0)
  {
    blast_xml_head(out, parameters, & query);
  }

  fprint(out, "<Iteration>\n");
  blast_xml_integer(out, "  ", "Iteration_iter-num", run.queryno + 1);
  blast_xml_element(out, "  ", "Iteration_query-ID", make_view(blast_query_id(run.queryno)));
  blast_xml_element(out, "  ", "Iteration_query-def", make_view(query.description));
  blast_xml_integer(out, "  ", "Iteration_query-len", blast_query_length(query, symtype));
  fprint(out, "<Iteration_hits>\n");

  for (long i = 0; i < shown.alignments; i++)
  {
    auto const & entry = hit_entry(hit_list, i);
    auto const deflines = blastdb::parse_header(t, make_view(entry.header_address), parameters.show_gis);
    assert(not deflines.empty());
    auto const first = split_defline(deflines.front());
    // the other deflines of a redundant entry follow the title, as
    // in BLAST: " >id title"
    std::string definition(first.title.begin(), first.title.end());
    for (auto const & defline : make_view(deflines).drop(1))
    {
      definition += " >";
      definition += defline;
    }

    auto const hit = aligned_hit(parameters, scores, results, i);
    auto alignment = whole_align(hit);
    auto const & counts = alignment.counts;

    // nucleotides in upper case, as in BLAST+ (lower case in the
    // other outputs)
    if (symtype == SymbolType::blastn)
    {
      for (auto * line : {&alignment.qline, &alignment.dline})
      {
        std::transform(line->begin(), line->end(), line->begin(),
                       [](char const symbol) -> char
                       {
                         return static_cast<char>(std::toupper(static_cast<unsigned char>(symbol)));
                       });
      }
    }

    // the middle line of BLAST: the letter of an identical amino
    // acid, '+' for a positive score; '|' for identical nucleotides
    std::string midline = alignment.aline;
    for (std::size_t column = 0; column < midline.size(); column++)
    {
      auto & mark = midline[column];
      if (symtype == SymbolType::blastn)
      {
        mark = (mark == '|') ? '|' : ' ';
      }
      else if (mark == '|')
      {
        mark = alignment.qline[column];
      }
    }

    long q_from = hit.q_first;
    long q_to = hit.q_last;
    long d_from = hit.d_first;
    long d_to = hit.d_last;
    if (translated_query)
    {
      ascending(q_from, q_to);
    }
    if (translated_db)
    {
      ascending(d_from, d_to);
    }

    long query_frame = 0;
    long hit_frame = 0;
    if (symtype == SymbolType::blastn)
    {
      query_frame = 1;
      hit_frame = (entry.dstrand != 0) ? -1 : 1;
    }
    if (translated_query)
    {
      query_frame = blast_frame(entry.qstrand, entry.qframe);
    }
    if (translated_db)
    {
      hit_frame = blast_frame(entry.dstrand, entry.dframe);
    }

    fprint(out, "<Hit>\n");
    blast_xml_integer(out, "  ", "Hit_num", i + 1);
    blast_xml_element(out, "  ", "Hit_id", first.id);
    blast_xml_element(out, "  ", "Hit_def", make_view(definition));
    blast_xml_element(out, "  ", "Hit_accession", make_view(blast_accession(first.id)));
    blast_xml_integer(out, "  ", "Hit_len", translated_db ? entry.dlennt : entry.dlen);
    fprint(out, "  <Hit_hsps>\n");
    fprint(out, "    <Hsp>\n");
    blast_xml_integer(out, "      ", "Hsp_num", 1);
    blast_xml_real(out, "      ", "Hsp_bit-score", bit_score_of(statistics, entry.score));
    blast_xml_integer(out, "      ", "Hsp_score", entry.score);
    blast_xml_real(out, "      ", "Hsp_evalue", expect_value_of(statistics, entry.score));
    blast_xml_integer(out, "      ", "Hsp_query-from", q_from);
    blast_xml_integer(out, "      ", "Hsp_query-to", q_to);
    blast_xml_integer(out, "      ", "Hsp_hit-from", d_from);
    blast_xml_integer(out, "      ", "Hsp_hit-to", d_to);
    blast_xml_integer(out, "      ", "Hsp_query-frame", query_frame);
    blast_xml_integer(out, "      ", "Hsp_hit-frame", hit_frame);
    blast_xml_integer(out, "      ", "Hsp_identity", counts.identities);
    blast_xml_integer(out, "      ", "Hsp_positive",
                      (symtype == SymbolType::blastn) ? counts.identities : counts.positives);
    blast_xml_integer(out, "      ", "Hsp_gaps", counts.indels);
    blast_xml_integer(out, "      ", "Hsp_align-len", counts.aligned);
    blast_xml_element(out, "      ", "Hsp_qseq", make_view(alignment.qline));
    blast_xml_element(out, "      ", "Hsp_hseq", make_view(alignment.dline));
    blast_xml_element(out, "      ", "Hsp_midline", make_view(midline));
    fprint(out, "    </Hsp>\n");
    fprint(out, "  </Hit_hsps>\n");
    fprint(out, "</Hit>\n");
  }

  fprint(out, "</Iteration_hits>\n");
  fprint(out, "  <Iteration_stat>\n");
  fprint(out, "    <Statistics>\n");
  blast_xml_integer(out, "      ", "Statistics_db-num", statistics.db_sequences);
  blast_xml_integer(out, "      ", "Statistics_db-len", statistics.db_residues);
  blast_xml_integer(out, "      ", "Statistics_hsp-len", statistics.length_adjustment);
  // a product of two lengths: all its digits, as BLAST+
  fprintf(out, "      <Statistics_eff-space>%.0f</Statistics_eff-space>\n", statistics.search_space);
  blast_xml_real(out, "      ", "Statistics_kappa", statistics.K);
  blast_xml_real(out, "      ", "Statistics_lambda", statistics.lambda);
  blast_xml_real(out, "      ", "Statistics_entropy", statistics.H);
  fprint(out, "    </Statistics>\n");
  fprint(out, "  </Iteration_stat>\n");
  if (shown.alignments == 0)
  {
    fprint(out, "  <Iteration_message>No hits found</Iteration_message>\n");
  }
  fprint(out, "</Iteration>\n");
}

// the head of BLAST XML (-m 5) names the first query: it is printed
// with the results of the first query (hits_show(out)), or here if there
// is no query
auto hits_show_end_xml_blast(std::FILE * const out, Parameters const & parameters, long const queries) -> void
{
if (queries == 0)
{
  blast_xml_head(out, parameters, nullptr);
}
fprint(out, "</BlastOutput_iterations>\n");
fprint(out, "</BlastOutput>\n");
}

}  // namespace hits
