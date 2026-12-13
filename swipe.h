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

#ifndef SWIPE_H
#define SWIPE_H

#include <array>
#include <cassert>
#include <chrono>  // std::chrono::steady_clock
#include <climits>  // LONG_MAX
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int32_t, std::int64_t
#include <cstdio>  // FILE
#include <ctime>  // time_t
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>
#include "fatal_allocator.h"  // Buffer, xmalloc
#include "span.h"  // Span
#include "view.h"  // View
#include "symbol_type.h"  // SymbolType
// the headers split from swipe.h (F17), until each file includes its own
#include "fatal.h"
#include "basics.h"
#include "strands.h"
#include "symbols.h"
#include "kernel_sizes.h"
#include "gap_penalties.h"
#include "parameters.h"
#include "translation.h"
#include "query.h"
#include "matrices.h"
#include "align.h"
#include "stats.h"
#include "taxid_filter.h"
#include "asnparse.h"
#include "hits/xml_print.h"  // xml_putc
#include "blastdb/database.h"
#include "hits.h"

// "SWIPE X.Y.Z": the program name and its version (defined in swipe.cc)
extern char const * const swipe_name_and_version;

// a date of the outputs ("%a, %e %b %Y %T UTC"): at most 29 characters,
// "Wed, 30 Sep 2026 07:10:01 UTC", and the terminating NUL
constexpr std::size_t date_string_size = 30;

// a speed in GCUPS: billions of cell updates per second
inline auto gcups(double const cell_updates_per_second) -> double
{
  constexpr double billion = 1e9;
  return cell_updates_per_second / billion;
}

struct time_info
{
  time_t t1, t2;
  // monotonic clock for the elapsed time (KI-33)
  std::chrono::steady_clock::time_point clock1;
  std::chrono::steady_clock::time_point clock2;

  // kept until the results are shown (-m 99, KI-28)
  std::array<char, date_string_size> starttime;
  std::array<char, date_string_size> endtime;
  double elapsed;
  double speed;
};

// the state of the run (swipe.cc): the query being searched, the
// counts of the -m 99 output, and the timing of the search (one per
// query, local to work())
struct SearchRun
{
  long queryno = 0;  // the number of the query, from 0
  long compute7 = 0;  // sequences searched by the 7-bit stage
  struct time_info ti;
};

// the NCBI integer types of blastkar_partial.ccc: 4 and 8 bytes
using Int4 = std::int32_t;
using Int8 = std::int64_t;
using Nlm_FloatHi = double;

#endif  // SWIPE_H
