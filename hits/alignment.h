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

#ifndef SWIPE_HITS_ALIGNMENT_H
#define SWIPE_HITS_ALIGNMENT_H

#include "hits/hit_list.h"  // QueryResults
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // default_symtype, Parameters
#include "symbol_type.h"  // SymbolType
#include <cstdio>  // std::FILE
#include <string>

// the alignment of a hit, for the printers of the output formats

namespace hits {

// a hit, as seen by the alignment printers: its sequences, strands
// and frames, and the first and last positions of its alignment, as
// displayed (1-based, in nucleotides for translated sequences)
struct AlignedHit
{
  SymbolType symtype = default_symtype;
  ScoreMatrix63 const * scores = nullptr;  // the positives of the alignment
  char const * alignment = nullptr;
  char const * sym = nullptr;
  char const * q_seq = nullptr;
  char const * d_seq = nullptr;
  long q_align_start = 0;
  long d_align_start = 0;
  long q_len = 0;
  long q_len_nt = 0;
  long d_len = 0;
  long d_len_nt = 0;
  long q_strand = 0;
  long q_frame = 0;
  long d_strand = 0;
  long d_frame = 0;
  long q_first = 0;
  long q_last = 0;
  long d_first = 0;
  long d_last = 0;
  int poswidth = 1;
};

// the counts of an alignment, for its summaries
struct AlignmentCounts
{
  long identities = 0;
  long positives = 0;
  long indels = 0;  // gap positions
  long aligned = 0;  // alignment columns
  long gaps = 0;  // gap openings
};

// an alignment: its counts, and its query, middle and database lines
struct WholeAlignment
{
  AlignmentCounts counts;
  std::string qline;
  std::string aline;
  std::string dline;
};

// the hit i of the results, as seen by the alignment printers
auto aligned_hit(Parameters const & parameters, ScoreMatrix63 const & scores,
                 QueryResults const & results, long i) -> AlignedHit;

// the alignment of a hit, in lines of ALIGNLEN columns (-m 0)
auto show_align(std::FILE * out, AlignedHit const & hit) -> void;

auto whole_align(AlignedHit const & hit) -> WholeAlignment;

auto count_align(AlignedHit const & hit) -> AlignmentCounts;

}  // namespace hits

#endif  // SWIPE_HITS_ALIGNMENT_H
