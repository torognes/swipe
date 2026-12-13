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
#include "hits/alignment.h"  // aligned_hit, whole_align
#include "hits/xml_print.h"  // xml_print
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include "hits/hit_list.h"  // hits::hit_entry, hits::query_id
#include "symbol_type.h"  // database_is_translated
#include "view.h"  // make_view
#include "asnparse.h"  // Escaping, HeaderLayout
#include "blastdb/database.h"  // blastdb::HeaderReader, blastdb::showheader
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // Parameters
#include <cstdio>  // std::FILE
#include <string>

namespace hits {

namespace {

// query id (the description up to its first whitespace character),
// escaped as XML
// (KI-27)
auto show_description_xml(std::FILE * const out, std::string const & description) -> void
{
  xml_print(out, query_id(description));
}

}  // anonymous namespace

auto hits_show_begin_xml(std::FILE * const out) -> void
{
  // one root element around the results of all queries (KI-26)
  fprint(out, "<?xml version=\"1.0\"?>\n");
  fprint(out, "<results>\n");
}

auto hits_show_xml(std::FILE * const out, Parameters const & parameters,
		   ScoreMatrix63 const & scores,
		   QueryResults const & results,
		   ShownHits const & shown,
		   blastdb::HeaderReader & t) -> void
{
  auto const & hit_list = results.hits;
  auto const & query = results.query;
  /* Simple XML */
  
  fprint(out, "<result>\n");
  fprint(out, "  <general>\n");
  fprint(out, "    <hitcount>");
  fprint_integer(out, hit_list.count);
  fprint(out, "</hitcount>\n");
  fprint(out, "  </general>\n");
  fprint(out, "  <hits>\n");
  
  for(long i=0; i<shown.descriptions; i++)
  {
    auto const seqno = hit_entry(hit_list, i).seqno;
    auto const score = hit_entry(hit_list, i).score;
    // the database sequence length in nucleotides for tblastn and
    // tblastx, as in the other outputs (KI-36)
    long const dlen = database_is_translated(parameters.symtype) ?
      hit_entry(hit_list, i).dlennt : hit_entry(hit_list, i).dlen;
    
    fprint(out, "    <hit>\n");
    fprint(out, "      <hitno>");
    fprint_integer(out, i+1);
    fprint(out, "</hitno>\n");
    fprint(out, "      <track>");
    fprint_integer(out, seqno);
    fprint(out, "</track>\n");
    fprint(out, "      <query>");
    show_description_xml(out, query.description);
    fprint(out, "</query>\n");
    fprint(out, "      <name>");
    HeaderLayout layout;
    layout.show_gis = parameters.show_gis;
    layout.escaping = Escaping::xml;
    blastdb::showheader(out, t, make_view(hit_entry(hit_list, i).header_address), layout);
    fprint(out, "</name>\n");
    fprint(out, "      <len>");
    fprint_integer(out, dlen);
    fprint(out, "</len>\n");
    fprint(out, "      <score>");
    fprint_integer(out, score);
    fprint(out, "</score>\n");
    
    if (i < shown.alignments)
    {

        
      auto const hit = aligned_hit(parameters, scores, results, i);
      auto const alignment = whole_align(hit);

      fprint(out, "      <alignment>");
      fprint(out, as_c_string(hit_entry(hit_list, i).alignment.c_str()));
      fprint(out, "</alignment>\n");

      fprint(out, "      <qpos>");
      fprint_integer(out, hit.q_first);
      fprint(out, ',');
      fprint_integer(out, hit.q_last);
      fprint(out, "</qpos>\n");
      fprint(out, "      <dpos>");
      fprint_integer(out, hit.d_first);
      fprint(out, ',');
      fprint_integer(out, hit.d_last);
      fprint(out, "</dpos>\n");
      
      fprint(out, "      <qseq>");
      fprint(out, as_c_string(alignment.qline.c_str()));
      fprint(out, "</qseq>\n");
      fprint(out, "      <aseq>");
      fprint(out, as_c_string(alignment.aline.c_str()));
      fprint(out, "</aseq>\n");
      fprint(out, "      <dseq>");
      fprint(out, as_c_string(alignment.dline.c_str()));
      fprint(out, "</dseq>\n");

    }
    fprint(out, "    </hit>\n");
  }
  fprint(out, "  </hits>\n");
  fprint(out, "</result>\n");
}

auto hits_show_end_xml(std::FILE * const out) -> void
{
fprint(out, "</results>\n");
}

}  // namespace hits
