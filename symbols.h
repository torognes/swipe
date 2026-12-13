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

#ifndef SWIPE_SYMBOLS_H
#define SWIPE_SYMBOLS_H

#include "basics.h"  // byte_values
#include <array>
#include <cstddef>  // std::size_t

// the symbol code (0 to 31) of each byte of a sequence, or -1 when it
// is not a symbol: signed char, as plain char is unsigned on aarch64,
// ppc64le and riscv64, where -1 would read 255
extern std::array<signed char, byte_values> const map_ncbi_nt16;
extern std::array<signed char, byte_values> const map_ncbi_aa;
extern std::array<signed char, byte_values> const map_sound;

extern char const * const sym_ncbi_nt16;
extern char const * const sym_ncbi_nt16u;
extern char const * const sym_ncbi_aa;
extern char const * const sym_sound;

// the 4-bit nucleotide codes: a bit per base (A, C, G, T), 16 values
// (0: none, 15: any base)
constexpr std::size_t nucleotide_codes = 16;

extern std::array<char, nucleotide_codes> const ntcompl;

#endif  // SWIPE_SYMBOLS_H
