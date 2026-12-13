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
#include "swipe.h"  // swipe_name_and_version
#include "hits/alignment.h"  // aligned_hit, count_align, show_align
#include "hits/hit_list.h"  // hit_entry, bit_score_of, expect_value_of
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include "symbol_type.h"  // SymbolType, database_is_translated
#include "view.h"  // make_view
#include "asnparse.h"  // HeaderLayout
#include "blastdb/database.h"  // blastdb::HeaderReader, blastdb::showheader
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // Parameters
#include "strands.h"  // strand_sign
#include <array>
#include <cassert>
#include <climits>  // LONG_MAX
#include <cmath>  // floor
#include <cstddef>  // std::size_t
#include <cstdio>  // std::FILE, fprintf, snprintf
#include <iterator>  // std::next

namespace hits {

namespace {

// the plain output: the list of hits has a description column, then
// the strand or frames of the hit, then the score column(s); the
// header of an alignment is indented and wrapped
constexpr long description_width = 67;

constexpr std::size_t score_width = 5;

constexpr long alignment_header_indent = 10;

constexpr long alignment_header_width = 79;

// the width of the strand or frames of a hit, after its description:
// " +" (blastn), " +1" (blastx, tblastn), " +1/-2" (tblastx)
auto frame_mark_width(SymbolType const symbol_type) -> long
{
  constexpr long strand_mark = 2;
  constexpr long frame_mark = 3;
  constexpr long frame_pair_mark = 6;
  if (symbol_type == SymbolType::blastn)
  {
    return strand_mark;
  }
  if ((symbol_type == SymbolType::blastx) or (symbol_type == SymbolType::tblastn))
  {
    return frame_mark;
  }
  if (symbol_type == SymbolType::tblastx)
  {
    return frame_pair_mark;
  }
  return 0;
}

// a whole percentage, rounded down, as in "Identities = 9/12 (75%)"
auto whole_percentage(long const part, long const whole) -> long
{
  constexpr long hundred = 100;
  return part * hundred / whole;
}

auto hits_show_expect(std::FILE * const out, double expect_value) -> void
{
  // the format of an expect value depends on its range: each bound is
  // where the rounded value would need one more character
  constexpr double zero_below = 1e-180;
  constexpr double three_digit_exponent_below = 9.5e-100;
  constexpr double exponent_below = 0.00095;
  constexpr double three_decimals_below = 0.0995;
  constexpr double two_decimals_below = 0.95;
  constexpr double one_decimal_below = 9.5;
  // "%-6.0e" of a value from 1e-180 on: at most 6 characters and the NUL
  constexpr std::size_t exponent_text_size = 10;

  std::array<char, exponent_text_size> temp {{}};
  if (expect_value < zero_below)
  {
    fprint(out, "0.0  ");
  }
  else if (expect_value < three_digit_exponent_below)
  {
    // C++17 refactoring: replace the printf() formats of this function with std::to_chars
    snprintf(temp.data(), temp.size(), "%-6.0e", expect_value);
    fprint(out, as_c_string(std::next(temp.data())));  // without the first character
  }
  else if (expect_value < exponent_below)
  {
    fprintf(out, "%-5.0e", expect_value);
  }
  else if (expect_value < three_decimals_below)
  {
    fprintf(out, "%-5.3f", expect_value);
  }
  else if (expect_value < two_decimals_below)
  {
    fprintf(out, "%-5.2f", expect_value);
  }
  else if (expect_value < one_decimal_below)
  {
    fprintf(out, "%-5.1f", expect_value);
  }
  else
  {
    fprintf(out, "%5.0f", expect_value);
  }
}

}  // anonymous namespace

auto hits_show_begin_plain(std::FILE * const out) -> void
{
  fprint(out, as_c_string(swipe_name_and_version));
  fprint(out, "\n\n");
  fprint(out, as_c_string("Reference: T. Rognes (2011) Faster Smith-Waterman database searches\nwith inter-sequence SIMD parallelisation, BMC Bioinformatics, 12:221."));
  fprint(out, "\n\n");
}

auto hits_show_plain(std::FILE * const out, Parameters const & parameters,
		     ScoreMatrix63 const & scores,
		     QueryResults const & results,
		     ShownHits const & shown,
		     blastdb::HeaderReader & t) -> void
{
  auto const & hit_list = results.hits;
  auto const & statistics = results.statistics;
    if (hit_list.count == 0)
    {
      fprint(out, "\nNo hits.\n");
    }
    else
    {
      if (statistics.available)
      {
	fprint(out, "                                                                 Score    E\n");
	fprint(out, "Sequences producing significant alignments:                      (bits) Value\n\n");
      }
      else
      {
	fprint(out, "Sequences producing significant alignments:                         Score\n\n");
      }
	  
      assert(shown.descriptions <= hit_list.count);
      for (auto const & hit : make_view(hit_list.entries).first(static_cast<std::size_t>(shown.descriptions)))
      {
	long const headerlen = description_width - frame_mark_width(parameters.symtype);

	HeaderLayout layout;
	layout.show_gis = parameters.show_gis;
	layout.maxlen = headerlen;
	layout.linelen = headerlen;
	blastdb::showheader(out, t, 
		      make_view(hit.header_address), layout);

	auto const score = hit.score;

	if (parameters.symtype == SymbolType::blastn)
	{
	  fprint(out, ' ');
	  fprint(out, strand_sign(hit.dstrand));
	}
	else if (parameters.symtype == SymbolType::blastx)
	{
	  fprint(out, ' ');
	  fprint_frame(out, hit.qstrand, hit.qframe);
	}
	else if (parameters.symtype == SymbolType::tblastn)
	{
	  fprint(out, ' ');
	  fprint_frame(out, hit.dstrand, hit.dframe);
	}
	else if (parameters.symtype == SymbolType::tblastx)
	{
	  fprint(out, ' ');
	  fprint_frame(out, hit.qstrand, hit.qframe);
	  fprint(out, '/');
	  fprint_frame(out, hit.dstrand, hit.dframe);
	}

	if (statistics.available)
	{
	  auto const bits = static_cast<long>(floor(bit_score_of(statistics, score) + 0.5));
	  auto const expect_value = expect_value_of(statistics, score);
		
	  fprint(out, ' ');
	  fprint_integer(out, bits, score_width);
		
	  fprint(out, "   ");
		
	  hits_show_expect(out, expect_value);
	}
	else
	{
	  fprint(out, ' ');
	  fprint_integer(out, score, score_width);
	}

	fprint(out, '\n');
      }

      for(long i=0; i<shown.alignments; i++)
      {
	fprint(out, "\n");
	HeaderLayout layout;
	layout.show_gis = parameters.show_gis;
	layout.indent = alignment_header_indent;
	layout.linelen = alignment_header_width;
	layout.maxdeflines = LONG_MAX;
	blastdb::showheader(out, t, make_view(hit_entry(hit_list, i).header_address), layout);
	if (database_is_translated(parameters.symtype))
	{
	  fprint(out, "          Length = ");
	  fprint_integer(out, hit_entry(hit_list, i).dlennt);
	  fprint(out, '\n');
	}
	else
	{
	  fprint(out, "          Length = ");
	  fprint_integer(out, hit_entry(hit_list, i).dlen);
	  fprint(out, '\n');
	}
	fprint(out, "\n");
	      
	auto const score = hit_entry(hit_list, i).score;

	if (statistics.available)
	{
	  auto const bits = bit_score_of(statistics, score);
	  auto const expect_value = expect_value_of(statistics, score);
		
	  fprintf(out, " Score = %.1lf bits (%ld), Expect = ", bits, score);
	  hits_show_expect(out, expect_value);
	}
	else
	{
	  fprint(out, " Score = ");
	  fprint_integer(out, score);
	}

	fprint(out, '\n');

	auto const hit = aligned_hit(parameters, scores, results, i);
	auto const counts = count_align(hit);
	      
	fprint(out, " Identities = ");
	fprint_integer(out, counts.identities);
	fprint(out, '/');
	fprint_integer(out, counts.aligned);
	fprint(out, " (");
	fprint_integer(out, whole_percentage(counts.identities, counts.aligned));
	fprint(out, "%)");
	if (parameters.symtype != SymbolType::blastn)
	{
	  fprint(out, ", Positives = ");
	  fprint_integer(out, counts.positives);
	  fprint(out, '/');
	  fprint_integer(out, counts.aligned);
	  fprint(out, " (");
	  fprint_integer(out, whole_percentage(counts.positives, counts.aligned));
	  fprint(out, "%)");
	}
	if (counts.indels != 0)
	{
	  fprint(out, ", Gaps = ");
	  fprint_integer(out, counts.indels);
	  fprint(out, '/');
	  fprint_integer(out, counts.aligned);
	  fprint(out, " (");
	  fprint_integer(out, whole_percentage(counts.indels, counts.aligned));
	  fprint(out, "%)");
	}
	fprint(out, "\n");

	if (parameters.symtype == SymbolType::blastn)
	{
	  fprint(out, " Strand = ");
	  fprint(out, as_c_string((hit_entry(hit_list, i).dstrand != 0) ? "Plus / Minus" : "Plus / Plus"));
	  fprint(out, '\n');
	}
	else if (parameters.symtype == SymbolType::blastx)
	{
	  fprint(out, " Frame = ");
	  fprint_frame(out, hit_entry(hit_list, i).qstrand, hit_entry(hit_list, i).qframe);
	  fprint(out, '\n');
	}
	else if (parameters.symtype == SymbolType::tblastn)
	{
	  fprint(out, " Frame = ");
	  fprint_frame(out, hit_entry(hit_list, i).dstrand, hit_entry(hit_list, i).dframe);
	  fprint(out, '\n');
	}
	else if (parameters.symtype == SymbolType::tblastx)
	{
	  fprint(out, " Frame = ");
	  fprint_frame(out, hit_entry(hit_list, i).qstrand, hit_entry(hit_list, i).qframe);
	  fprint(out, " / ");
	  fprint_frame(out, hit_entry(hit_list, i).dstrand, hit_entry(hit_list, i).dframe);
	  fprint(out, '\n');
	}

	show_align(out, hit);
	fprint(out, "\n");
      }
	  
    }
    //      fprintf(out, "\n");
}

}  // namespace hits
