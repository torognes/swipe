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

// the database dump (-N): each sequence with its deflines, in FASTA

#include "print_view.h"  // as_c_string, fprint
#include "symbol_type.h"  // database_is_nucleotide, database_is_translated, SymbolType
#include "view.h"  // View
#include "blastdb/database.h"  // blastdb::SequenceReader, blastdb::getheader, blastdb::getsequence, blastdb::mapheaders, ...
#include "parameters.h"  // DumpMode, GiNumbers
#include "strands.h"  // StrandFrame
#include "symbols.h"  // sym_ncbi_aa, sym_ncbi_nt16u, sym_sound
#include <algorithm>  // std::min
#include <cstddef>  // std::size_t
#include <cstdio>  // std::FILE

namespace {

auto db_print_seq_map(std::FILE * const out, View<char> const sequence, char const * map) -> void
{
  constexpr std::size_t linelength = 80;
  auto remaining = sequence;
  while (not remaining.empty())
  {
    auto const line = remaining.first(std::min(linelength, remaining.size()));
    for (auto const symbol : line)
    {
      fprint(out, map[static_cast<int>(symbol)]);
    }
    fprint(out, '\n');
    remaining = remaining.drop(line.size());
  }
}

auto db_print_seq(std::FILE * const out, blastdb::SequenceReader & t, long seqno,
                  StrandFrame const where) -> void
{
  long const strand = where.strand;
  long frame = where.frame;
  auto const symtype = blastdb::symtype_of(t);

  // databases of translated searches are dumped as nucleotides,
  // not translated (KI-24)
  if (database_is_translated(symtype))
  {
    frame = untranslated_frame;
  }

  auto const sequence = blastdb::getsequence(t, seqno, {strand, frame}, 0);

  if ((symtype == SymbolType::blastp) || (symtype == SymbolType::blastx))
  {
    db_print_seq_map(out, sequence, sym_ncbi_aa);
  }
  else if (database_is_nucleotide(symtype))
  {
    db_print_seq_map(out, sequence, sym_ncbi_nt16u);
  }
  else
  {
    db_print_seq_map(out, sequence, sym_sound);
  }
}

}  // anonymous namespace

auto blastdb::show_fasta(std::FILE * const out, Reader & t, long seqno, StrandFrame const where,
                         DumpMode const mode) -> void
{
  long const strand = where.strand;
  long const frame = where.frame;

  /* 
     Some fastacmd -D 1 peculiarities not implemented here:

     - Adds "TPA: " to the beginning of title of TPA records
     - Remove ~~ from end of line (in 113 nt entries, e.g. gi 71912122)
     - Remove dot (and space) from end of line (in PDB entries)
  */
  
  blastdb::mapheaders(*t.headers, seqno, seqno);

  auto const header = blastdb::getheader(*t.headers, seqno);

  auto const deflinetable = blastdb::parse_header(*t.headers, header, GiNumbers::shown);
  auto const deflines = static_cast<long>(deflinetable.size());
  
  if (deflines != 0)
  {
    blastdb::mapsequences(*t.sequences, seqno, seqno);

    for(long i=0; i<deflines; i++)
    {
      if (mode == DumpMode::split)
      {
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	fprint(out, '\n');
	db_print_seq(out, *t.sequences, seqno, {strand, frame});
      }
      else
      {
	if (i != 0)
	{
	  fprint(out, ' ');
	}
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	if (i==deflines-1)
	{
	  fprint(out, '\n');
	  db_print_seq(out, *t.sequences, seqno, {strand, frame});
	}
      }
    }
    
  }

}
