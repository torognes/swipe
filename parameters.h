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

#ifndef SWIPE_PARAMETERS_H
#define SWIPE_PARAMETERS_H

#include "symbol_type.h"  // SymbolType
#include <climits>  // LONG_MAX
#include <cstdint>  // std::int64_t
#include <cstdio>  // std::FILE

struct DatabaseSummary;  // blastdb/database.h

// output format of the results (option -m, --outfmt)
enum struct OutputFormat : long
{
  plain = 0,                  // BLAST-like plain text
  blast_xml = 5,              // BLAST XML (BLAST+ -outfmt 5, GitHub #2)
  xml = 7,                    // simple XML
  tabular = 8,                // tabular (BLAST -m 8)
  tabular_with_comments = 9,  // tabular with comment lines (BLAST -m 9)
  paralign_xml = 99,           // ParAlign XML
};

// query strands to search (option -S, --strand): a bit mask of the
// plus (1) and minus (2) strands
enum struct QueryStrands : long
{
  plus = 1,
  minus = 2,
  both = 3,
};

// true when the query strand of index strand (0: plus, 1: minus) is
// searched
inline auto searches_strand(QueryStrands const strands, long const strand) -> bool
{
  return ((strand + 1) & static_cast<long>(strands)) != 0;
}

/* ARGUMENTS AND THEIR DEFAULTS */

constexpr long default_maxmatches = 250;
constexpr long default_alignments = 100;
constexpr long default_show_best = 0;  // 0: all the hits, whatever their score
constexpr long default_minscore = 1;
constexpr long default_maxscore = LONG_MAX;
constexpr char const * default_queryname = "-";
constexpr char const * default_databasename = "";
constexpr long default_gapopen = 0;
constexpr long default_gapextend = 0;
// the gap penalties of blastn and of sound searches when not given
constexpr long default_blastn_gapopen = 5;
constexpr long default_blastn_gapextend = 2;
constexpr long default_sound_gapopen = 15;
constexpr long default_sound_gapextend = 5;
constexpr char const * default_sound_matrixname = "IDENTITY_5_1";
constexpr char const * default_matrixname = "BLOSUM62";
constexpr long default_matchscore = 1;
constexpr long default_mismatchscore = -3;
constexpr long default_threads = 1;
constexpr OutputFormat default_view = OutputFormat::plain;
constexpr SymbolType default_symtype = SymbolType::blastp;
// the gi numbers in the deflines (-I), the taxids and memberships (-H)
enum struct GiNumbers : unsigned char { hidden, shown };
enum struct TaxidInfo : unsigned char { hidden, shown };

constexpr GiNumbers default_show_gis = GiNumbers::hidden;
constexpr TaxidInfo default_show_taxid = TaxidInfo::hidden;
constexpr double default_expect = 10.0;
constexpr double default_minexpect = 0.0;
constexpr QueryStrands default_querystrands = QueryStrands::both;
constexpr long default_query_gencode = 1;
constexpr long default_db_gencode = 1;
// -K (--subalignments): accepted for compatibility with BLAST, and
// ignored (README, man page): swipe reports one alignment per hit
constexpr long default_subalignments = 1;
// the database dump (-N): none, or each sequence with its deflines on
// one header line (joined) or with one record per defline (split)
enum struct DumpMode : unsigned char { none = 0, joined = 1, split = 2 };

constexpr DumpMode default_dump = DumpMode::none;
constexpr std::int64_t default_effdbsize = 0;

// the command-line options, final once args_init() has parsed and
// checked them (including the gap penalties that default to those of
// the score matrix or of the symbol type); gapopenextend is derived
struct Parameters
{
  char const * progname = nullptr;
  char const * matrixname = "";
  char const * databasename = default_databasename;
  char const * queryname = default_queryname;
  char const * taxidfilename = nullptr;
  char const * outfile = nullptr;
  double expect = default_expect;
  double minexpect = default_minexpect;
  long alignments = default_alignments;
  long maxmatches = default_maxmatches;
  long show_best = default_show_best;  // hits with one of the N best scores (GitHub #37)
  long minscore = default_minscore;
  long maxscore = default_maxscore;
  long gapopen = default_gapopen;
  long gapextend = default_gapextend;
  long gapopenextend = 0;
  long matchscore = default_matchscore;
  long mismatchscore = default_mismatchscore;
  long threads = default_threads;
  SymbolType symtype = default_symtype;
  QueryStrands querystrands = default_querystrands;
  OutputFormat view = default_view;
  GiNumbers show_gis = default_show_gis;
  TaxidInfo show_taxid = default_show_taxid;
  long query_gencode = default_query_gencode;
  long db_gencode = default_db_gencode;
  long subalignments = default_subalignments;  // -K: parsed, never used (ignored)
  DumpMode dump = default_dump;
  std::int64_t effdbsize = default_effdbsize;
};

struct Query;  // a query (query.h)

// options.cc
auto args_init(int argc, char * const * argv) -> Parameters;
auto args_show(std::FILE * out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> void;

#endif  // SWIPE_PARAMETERS_H
