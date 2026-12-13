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

#ifndef SWIPE_BASICS_H
#define SWIPE_BASICS_H

#include <cstddef>  // std::size_t

// swipe needs a 64-bit long (LP64: Linux, macOS, BSD, Cygwin): 63-bit
// scores, packed sequence entries (seqno << 3)
static_assert(sizeof(long) == 8, "swipe needs a 64-bit long (LP64)");

// the size of the line buffers: a line of a score matrix, and the
// first allocation (then the growth step) of a query sequence
constexpr std::size_t line_buffer_size = 2048;

// Should be 32bits integer
using UINT32 = unsigned int;
using WORD = unsigned short;
using BYTE = unsigned char;

// the tables indexed by a byte (an unsigned char)
constexpr std::size_t byte_values = 256;

// the base of the numbers read by strtol() and its siblings
constexpr int decimal_base = 10;

#endif  // SWIPE_BASICS_H
