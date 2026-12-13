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

#ifndef SWIPE_TRANSLATION_H
#define SWIPE_TRANSLATION_H

#include "fatal_allocator.h"  // Buffer
#include "span.h"  // Span
#include "strands.h"  // StrandFrame
#include "symbols.h"  // nucleotide_codes
#include "view.h"  // View
#include <array>
#include <cstddef>  // std::size_t

// the genetic codes 1 to 23 (nullptr: no code of that number)
constexpr std::size_t gencode_count = 23;
extern std::array<char const *, gencode_count> const gencode_names;

constexpr std::size_t translation_table_size = nucleotide_codes * nucleotide_codes * nucleotide_codes;

// the codon translation table of a genetic code (16 x 16 x 16 codes of
// nucleotides), in query.cc: the one of the query (-Q) is held by the
// query reader (query_init()), the one of the database (-D) by the
// database (blastdb::open())
auto translation_table(long tableno) -> std::array<char, translation_table_size>;

// the reverse complement of a nucleotide sequence, NUL-terminated, into
// complement (at least sequence.size() + 1 bytes)
auto reverse_complement(View<char> sequence, Span<char> complement) -> void;
auto revcompl(View<char> sequence) -> Buffer<char>;

// the translation of one strand and frame of a nucleotide sequence
// with a genetic code table (of the query or of the database),
// NUL-terminated, into prot (at least length / 3 + 1 bytes); returns
// the protein length
auto translate_codons(View<char> sequence, StrandFrame where,
                      std::array<char, translation_table_size> const & table,
                      Span<char> prot) -> long;

#endif  // SWIPE_TRANSLATION_H
