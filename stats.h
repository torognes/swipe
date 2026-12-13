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

#ifndef SWIPE_STATS_H
#define SWIPE_STATS_H

#include "gap_penalties.h"  // GapPenalties

// the scores of a nucleotide match and mismatch (blastn)
struct BlastnScores
{
  long match;
  long mismatch;
};

// the Karlin-Altschul parameters of a scoring system (NCBI tables)
struct KarlinAltschul
{
  double lambda;
  double K;
  double H;
  double alpha;
  double beta;
};

// the parameters of a scoring system, if the NCBI tables have them
struct StatisticsLookup
{
  bool found;
  KarlinAltschul values;
};

// the default gap penalties of a score matrix, if it has some
struct DefaultGaps
{
  bool found;
  GapPenalties penalties;
};

auto stats_getparams_nt(BlastnScores scores, GapPenalties gaps) -> StatisticsLookup;
auto stats_getparams(char const * matrix, GapPenalties gaps) -> StatisticsLookup;
auto stats_getprefs(char const * matrix) -> DefaultGaps;

#endif  // SWIPE_STATS_H
