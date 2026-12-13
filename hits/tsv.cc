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
#include "hits/alignment.h"  // aligned_hit, count_align
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include "hits/hit_list.h"  // hits::bit_score_of, hits::expect_value_of, hits::hit_entry, hits::percentage, hits::query_id
#include "view.h"  // make_view
#include "asnparse.h"  // DeflineText, HeaderLayout
#include "blastdb/database.h"  // blastdb::HeaderReader, blastdb::showheader
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // GiNumbers, Parameters
#include <cstdio>  // fprintf, std::FILE
#include <string>

namespace hits {

namespace {

auto show_description(std::FILE * const out, std::string const & description) -> void
{
  fprint(out, query_id(description));
}

}  // anonymous namespace

auto hits_show_tsv(std::FILE * const out, Parameters const & parameters,
		   ScoreMatrix63 const & scores,
		   QueryResults const & results,
		   ShownHits const & shown,
		   TabularComments const comments,
		   blastdb::HeaderReader & t) -> void
{
  auto const & hit_list = results.hits;
  auto const & statistics = results.statistics;
  auto const & query = results.query;
  if (comments == TabularComments::with)
    {
      constexpr char const * ref = "Reference: T. Rognes (2011) Faster Smith-Waterman database searches with inter-sequence SIMD parallelisation, BMC Bioinformatics, 12:221.";
      fprint(out, "# ");
      fprint(out, as_c_string(swipe_name_and_version));
      fprint(out, " - ");
      fprint(out, as_c_string(ref));
      fprint(out, '\n');
      fprint(out, "# Query: ");
      fprint(out, as_c_string(query.description.c_str()));
      fprint(out, '\n');
      fprint(out, "# Database: ");
      fprint(out, as_c_string(parameters.databasename));
      fprint(out, '\n');
      if (statistics.available)
      {
	fprint(out, "# Fields: Query id, Subject id, % identity, alignment length, mismatches, gap openings, q. start, q. end, s. start, s. end, e-value, bit score\n");
      }
      else
      {
	fprint(out, "# Fields: Query id, Subject id, % identity, alignment length, mismatches, gap openings, q. start, q. end, s. start, s. end, score\n");
      }
    }

  for(long i=0; i<shown.alignments; i++)
  {
    show_description(out, query.description);
    fprint(out, '\t');
    HeaderLayout layout;
    layout.show_gis = GiNumbers::shown;
    layout.text = DeflineText::identifier;
    blastdb::showheader(out, t, make_view(hit_entry(hit_list, i).header_address), layout);
    
    
    auto const hit = aligned_hit(parameters, scores, results, i);
    auto const counts = count_align(hit);
    
    auto const score = hit_entry(hit_list, i).score;
    
    fprintf(out, "\t%.2f\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld", 
	    percentage(counts.identities, counts.aligned),
	    counts.aligned,
	    counts.aligned - counts.identities - counts.indels,
	    counts.gaps,
	    hit.q_first,
	    hit.q_last,
	    hit.d_first,
	    hit.d_last);
    
    if (statistics.available)
    {
      auto const expect_value = expect_value_of(statistics, score);
      fprintf(out, "\t%.2g", expect_value);
      auto const bits = bit_score_of(statistics, score);
      fprintf(out, "\t%.1f", bits);
    }
    else
    {
      fprint(out, "\t");
      fprint_integer(out, score);
    }

    fprint(out, "\n");
  }
}

}  // namespace hits
