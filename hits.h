/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2021 Torbjorn Rognes, University of Oslo,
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

#ifndef SWIPE_HITS_H
#define SWIPE_HITS_H

#include "fatal_allocator.h"  // Buffer
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // OutputFormat, Parameters
#include <cstdio>  // std::FILE
#include <memory>  // std::unique_ptr

struct Database;  // blastdb/database.h
struct DatabaseSummary;  // blastdb/database.h
struct Query;  // query.h
struct SearchRun;  // swipe.h
namespace blastdb {
struct Reader;  // blastdb/database.h
}  // namespace blastdb

// the results of the search of a query (hits.cc, defined in
// hits/hit_list.h): its best hits and their statistics, owned by work()
// through a QueryResultsPtr
struct QueryResults;

struct QueryResultsDelete
{
  auto operator()(QueryResults * results) const noexcept -> void;
};

using QueryResultsPtr = std::unique_ptr<QueryResults, QueryResultsDelete>;

// the results of the query (they hold a reference to it)
auto hits_init(std::FILE * out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> QueryResultsPtr;
// strands and frames of a hit: query and database sequence
struct HitStrands
{
  long qstrand;
  long qframe;
  long dstrand;
  long dframe;
};

auto hits_enter(QueryResults & results, long seqno, long score,
                HitStrands const & strands) -> void;
auto hits_sort(QueryResults const & results) -> Buffer<long>;
auto hits_keep_best(Parameters const & parameters, QueryResults & results) -> void;
auto hits_getcount(QueryResults const & results) -> long;
auto hits_align(Parameters const & parameters, ScoreMatrix63 const & scores,
                QueryResults & results, blastdb::Reader & t, long i) -> void;
auto hits_show_begin(std::FILE * out, OutputFormat view) -> void;
auto hits_show_end(std::FILE * out, Parameters const & parameters, long queries) -> void;
auto hits_show(std::FILE * out, Parameters const & parameters, ScoreMatrix63 const & scores,
               Database const & database, QueryResults const & results,
               SearchRun const & run) -> void;
// a hit of the list: its database sequence, score, strands and frames
struct Hit
{
  long seqno;
  long score;
  HitStrands strands;
};

auto hits_gethit(QueryResults const & results, long i) -> Hit;

auto hits_enter_align_hint(QueryResults & results, long i, long q_end, long d_end) -> void;

#endif  // SWIPE_HITS_H
