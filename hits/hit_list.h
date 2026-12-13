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

#ifndef SWIPE_HITS_HIT_LIST_H
#define SWIPE_HITS_HIT_LIST_H

#include "fatal_allocator.h"  // Buffer
#include "query.h"  // Query
#include "view.h"  // end, begin, size, first, ...
#include <algorithm>  // std::find_if
#include <cassert>
#include <cctype>  // std::isspace
#include <cmath>  // exp
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t
#include <iterator>  // std::distance
#include <limits>
#include <mutex>  // std::mutex
#include <string>

// the list of the best hits of a query and the statistical parameters
// of their scores: shared by the hit list (hits.cc) and the printers of
// the output formats (hits/)

namespace hits {

/* parameters for bit scores and expect values */

// the statistical parameters of the search (Karlin-Altschul), set by
// hits_init(out)
struct Statistics
{
  bool available = false;

  double alpha = 0;
  double beta = 0;
  double lambda = 0;
  double K = 0;
  double H = 0;
  double Kmn = 0;

  /* ungapped statistical parameters, only shown with -m 99 (KI-31) */
  double ungapped_lambda = 0;
  double ungapped_K = 0;
  double ungapped_H = 0;

  double logK = 0;
  double lambda_d_log2 = 0;
  double logK_d_log2 = 0;

  /* the search space, only shown with -m 5 (Iteration_stat) */
  std::int64_t db_sequences = 0;
  std::int64_t db_residues = 0;  // nucleotides for tblastn and tblastx
  long length_adjustment = 0;
  double search_space = 0;  // the effective lengths: query x database
};

// E-value and bit score of a raw score, and a percentage (the same
// expressions as at their former call sites: identical results)
inline auto expect_value_of(Statistics const & statistics, long const score) -> double
{
  return statistics.Kmn * exp(- statistics.lambda * static_cast<double>(score));
}

inline auto bit_score_of(Statistics const & statistics, long const score) -> double
{
  return (statistics.lambda_d_log2 * static_cast<double>(score)) - statistics.logK_d_log2;
}

inline auto percentage(long const part, long const whole) -> double
{
  return 100.0 * static_cast<double>(part) / static_cast<double>(whole);
}

struct hits_entry
{
  std::string alignment;
  Buffer<char> dseq;
  Buffer<char> header_address;
  long seqno;
  long qstrand;
  long qframe;
  long dstrand;
  long dframe;
  long dlen;
  long dlennt;
  long score;
  long score_align;
  long align_hint;
  long bestq;
  long align_q_start;
  long align_q_end;
  long align_d_start;
  long align_d_end;
};

// no hit has been left out of the list (scores are positive)
constexpr auto no_hit_left_out = std::numeric_limits<long>::min();

// the best hits of the query, sorted by decreasing score, entered by
// the search threads (hits_enter(), under the mutex)
struct HitList
{
  Buffer<hits_entry> entries;
  long count = 0;  // the hits in the list (at most keep)
  long keep = 0;  // the size of the list: the most descriptions or alignments
  long score_threshold = 0;  // a hit below it is not kept
  long upper_score_threshold = 0;
  long init_threshold = 0;
  long obvious = 0;  // the hits above upper_score_threshold
  // hits at or above the initial score threshold (-m 99 <totalCount>,
  // counted per query: KI-47)
  long totalhits = 0;
  long descriptions = 0;  // -v
  long alignments = 0;  // -b
  // the best score of the hits left out of the full list (--show_best)
  long best_left_out = no_hit_left_out;
  std::mutex mutex;
};

// the hit of rank i in the list (a long, as the hit counts)
inline auto hit_entry(HitList & hit_list, long const i) -> struct hits_entry &
{
  assert((i >= 0) and (static_cast<std::size_t>(i) < hit_list.entries.size()));
  return hit_list.entries[static_cast<std::size_t>(i)];
}

inline auto hit_entry(HitList const & hit_list, long const i) -> struct hits_entry const &
{
  assert((i >= 0) and (static_cast<std::size_t>(i) < hit_list.entries.size()));
  return hit_list.entries[static_cast<std::size_t>(i)];
}

// the query id ends at the first whitespace character (space, tab,
// ...), as in BLAST (KI-20)
inline auto ends_query_id(char const symbol) -> bool
{
  return (symbol == '\0') or
    (std::isspace(static_cast<unsigned char>(symbol)) != 0);
}

// the query id: the description up to its first whitespace character
inline auto query_id(std::string const & description) -> View<char>
{
  auto const end = std::find_if(description.begin(), description.end(), ends_query_id);
  return make_view(description).first(static_cast<std::size_t>(std::distance(description.begin(), end)));
}

}  // namespace hits

// the results of the search of a query: its best hits and the
// statistical parameters of their E-values and bit scores (owned by
// work() through a QueryResultsPtr, from hits_init(out))
struct QueryResults
{
  explicit QueryResults(Query const & searched) : query(searched) {}
  Query const & query;
  hits::HitList hits;
  hits::Statistics statistics;
};

#endif  // SWIPE_HITS_HIT_LIST_H
