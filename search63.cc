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

#include "align.h"  // fullsw
#include "span.h"  // Span
#include "view.h"  // View
#include "gap_penalties.h"  // GapPenalties
#include "matrices.h"  // score_matrix_cell, ScoreMatrix63
#include <algorithm>  // std::fill_n, std::max
#include <initializer_list>  // std::max({...})
#include <cassert>
#include <cstddef>  // std::size_t
#include <iterator>  // std::next

auto fullsw(View<char> const query_sequence,
            View<char> const database_sequence,
            ScoreMatrix63 const & score_matrix,
            GapPenalties const gaps,
            Span<long> const work) -> long
{
  assert(work.size() >= 2 * query_sequence.size());
  long const gap_open_extend = gaps.open + gaps.extend;
  long best_score = 0;
  std::fill_n(work.begin(), 2 * query_sequence.size(), 0L);

  for (auto const database_residue : database_sequence)
  {
    auto const row = static_cast<std::size_t>(database_residue);
    long f_score = 0;  // gap in the query
    long h_score = 0;  // diagonal, then the cell
    auto * h_and_e = work.begin();

    for (auto const query_residue : query_sequence)
    {
      long const h_next_diagonal = *h_and_e;
      long e_score = *std::next(h_and_e);  // gap in the database sequence
      h_score += score_matrix[score_matrix_cell(row, static_cast<std::size_t>(query_residue))];

      h_score = std::max({h_score, e_score, f_score, 0L});
      best_score = std::max(h_score, best_score);

      *h_and_e = h_score;
      e_score -= gaps.extend;
      f_score -= gaps.extend;
      h_score -= gap_open_extend;

      e_score = std::max(h_score, e_score);
      f_score = std::max(h_score, f_score);

      *std::next(h_and_e) = e_score;
      h_score = h_next_diagonal;
      h_and_e = std::next(h_and_e, 2);
    }
  }

  return best_score;
}

