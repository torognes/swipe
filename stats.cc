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

#include "blastkar_partial.h"  // array_of_8, blast_matrix_prefs, blast_matrix_values, blastn_tables, BlastnColumn, MatrixColumn, value_of
#include "view.h"  // View
#include "gap_penalties.h"  // GapPenalties
#include "stats.h"  // StatisticsLookup, DefaultGaps, BlastnScores, stats_getparams, ...
#include <algorithm>  // std::find_if
#include <cmath>
#include <cstddef>  // std::size_t

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the row of a table for these gap penalties (the tables store the
// integer penalties as doubles); the first two columns are the same in
// both kinds of tables
auto has_penalties(array_of_8 const & row, long const gopen, long const gextend) -> bool
{
  constexpr double tolerance = 0.1;
  return (fabs(value_of(row, MatrixColumn::gap_open) - static_cast<double>(gopen)) < tolerance) and
    (fabs(value_of(row, MatrixColumn::gap_extend) - static_cast<double>(gextend)) < tolerance);
}

// the first row of a statistics table with these gap penalties, or
// nullptr
auto find_penalties(View<array_of_8> const rows, long const gopen, long const gextend) -> array_of_8 const *
{
  auto const * const found = std::find_if(rows.begin(), rows.end(),
                                          [gopen, gextend](array_of_8 const & row) -> bool {
                                            return has_penalties(row, gopen, gextend);
                                          });
  return (found == rows.end()) ? nullptr : found;
}

}  // anonymous namespace

auto stats_getparams_nt(BlastnScores const scores, GapPenalties const gaps) -> StatisticsLookup
{
  StatisticsLookup const not_found {false, {0, 0, 0, 0, 0}};
  long gopen = gaps.open;
  long gextend = gaps.extend;
  auto const tables = blastn_tables(scores.match, scores.mismatch);
  auto const bv = tables.values;
  if (bv.empty())
  {
    return not_found;
  }

  if ((gopen >= tables.gap_open_max) && (gextend >= tables.gap_extend_max))
  {
    gopen = 0;
    gextend = 0;
  }

  auto const * const row = find_penalties(bv, gopen, gextend);
  if (row != nullptr)
  {
    return {true, {value_of(*row, BlastnColumn::lambda),
                   value_of(*row, BlastnColumn::K),
                   value_of(*row, BlastnColumn::H),
                   value_of(*row, BlastnColumn::alpha),
                   value_of(*row, BlastnColumn::beta)}};
  }

  return not_found;
}

auto stats_getparams(char const * matrix, GapPenalties const gaps) -> StatisticsLookup
{
  StatisticsLookup const not_found {false, {0, 0, 0, 0, 0}};
  long const gopen = gaps.open;
  long const gextend = gaps.extend;
  auto const mat = blast_matrix_values(matrix);
  if (mat.empty())
  {
    return not_found;
  }

  auto const * const row = find_penalties(mat, gopen, gextend);
  if (row != nullptr)
  {
    return {true, {value_of(*row, MatrixColumn::lambda),
                   value_of(*row, MatrixColumn::K),
                   value_of(*row, MatrixColumn::H),
                   value_of(*row, MatrixColumn::alpha),
                   value_of(*row, MatrixColumn::beta)}};
  }

  return not_found;
}

auto stats_getprefs(char const * matrix) -> DefaultGaps
{
  DefaultGaps const not_found {false, {0, 0}};
  auto const mat = blast_matrix_values(matrix);
  auto const prefs = blast_matrix_prefs(matrix);
  if (mat.empty())
  {
    return not_found;
  }

  for (std::size_t i = 0; i < mat.size(); i++)
  {
    if (prefs[i] != 0)
    {
      return {true, {static_cast<long>(value_of(mat[i], MatrixColumn::gap_open)),
                     static_cast<long>(value_of(mat[i], MatrixColumn::gap_extend))}};
    }
  }

  return not_found;
}
