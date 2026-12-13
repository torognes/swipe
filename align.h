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

#ifndef SWIPE_ALIGN_H
#define SWIPE_ALIGN_H

#include "gap_penalties.h"  // GapPenalties
#include "matrices.h"  // ScoreMatrix63
#include "span.h"  // Span
#include "view.h"  // View
#include <string>

// the cells where a local alignment begins and ends (a: in the query,
// b: in the database sequence) and its score; as a hint to align(), a
// non-zero score with the end cell (the beginning is then ignored)
struct AlignmentRegion
{
  long a_begin;
  long b_begin;
  long a_end;
  long b_end;
  long score;
};

// the optimal local alignment of the two sequences (align.cc), as a
// string of operations (e.g. M12D1M5) in alignment, and its region
auto align(View<char> query_sequence,
           View<char> database_sequence,
           ScoreMatrix63 const & scorematrix,
           GapPenalties gaps,
           AlignmentRegion const & hint,
           std::string & alignment) -> AlignmentRegion;

// the score of the optimal local alignment of the two sequences, with
// 63-bit scores (search63.cc), when the 16-bit kernels overflow; work
// holds the H and E scores of the query positions (2 per position)
auto fullsw(View<char> query_sequence,
            View<char> database_sequence,
            ScoreMatrix63 const & score_matrix,
            GapPenalties gaps,
            Span<long> work) -> long;

#endif  // SWIPE_ALIGN_H
