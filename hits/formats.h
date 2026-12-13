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

#ifndef SWIPE_HITS_FORMATS_H
#define SWIPE_HITS_FORMATS_H

#include "swipe.h"  // SearchRun
#include "hits/hit_list.h"  // QueryResults
#include "print_view.h"  // fprint, fprint_integer
#include "blastdb/database.h"  // blastdb::HeaderReader, DatabaseSummary
#include "matrices.h"  // ScoreMatrix63
#include "parameters.h"  // Parameters
#include "strands.h"  // strand_sign
#include <cstdio>  // std::FILE

namespace hits {

// a reading frame in the outputs: the mark of its strand and its
// number (1 to 3), e.g. -2
inline auto fprint_frame(std::FILE * out, long const strand, long const frame) -> void
{
  fprint(out, strand_sign(strand));
  fprint_integer(out, frame + 1);
}

// the output formats (-m): each prints the results of a query, and
// some a head before the first query and an end after the last one
// (hits_show(), hits_show_begin() and hits_show_end() in hits.cc)

// the numbers of hits shown: descriptions (-v) and alignments (-b),
// at most the hits found
struct ShownHits
{
  long descriptions;
  long alignments;
};

// the tabular output (-m 8, -m 9): with or without comment lines
enum struct TabularComments : bool { without, with };

// plain text (-m 0, hits/plain.cc)
auto hits_show_begin_plain(std::FILE * out) -> void;
auto hits_show_plain(std::FILE * out, Parameters const & parameters,
                     ScoreMatrix63 const & scores,
                     QueryResults const & results,
                     ShownHits const & shown,
                     blastdb::HeaderReader & t) -> void;

// tabular (-m 8, -m 9, hits/tsv.cc)
auto hits_show_tsv(std::FILE * out, Parameters const & parameters,
                   ScoreMatrix63 const & scores,
                   QueryResults const & results,
                   ShownHits const & shown,
                   TabularComments comments,
                   blastdb::HeaderReader & t) -> void;

// XML (-m 7, hits/xml.cc)
auto hits_show_begin_xml(std::FILE * out) -> void;
auto hits_show_xml(std::FILE * out, Parameters const & parameters,
                   ScoreMatrix63 const & scores,
                   QueryResults const & results,
                   ShownHits const & shown,
                   blastdb::HeaderReader & t) -> void;
auto hits_show_end_xml(std::FILE * out) -> void;

// BLAST XML (-m 5, hits/xml_blast.cc)
auto hits_show_xml_blast(std::FILE * out, Parameters const & parameters,
                         ScoreMatrix63 const & scores,
                         QueryResults const & results,
                         SearchRun const & run,
                         ShownHits const & shown,
                         blastdb::HeaderReader & t) -> void;
auto hits_show_end_xml_blast(std::FILE * out, Parameters const & parameters, long queries) -> void;

// ParAlign XML (-m 99, hits/xml_paralign.cc)
auto hits_show_begin_xml_paralign(std::FILE * out) -> void;
auto hits_show_xml_paralign(std::FILE * out, Parameters const & parameters,
                            ScoreMatrix63 const & scores,
                            QueryResults const & results,
                            SearchRun const & run,
                            DatabaseSummary const & summary,
                            ShownHits const & shown,
                            blastdb::HeaderReader & t) -> void;
auto hits_show_end_xml_paralign(std::FILE * out) -> void;

}  // namespace hits

#endif  // SWIPE_HITS_FORMATS_H
