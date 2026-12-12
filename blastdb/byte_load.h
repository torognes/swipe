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

// the numbers of the BLAST database files (big-endian, except the
// residue count of the index), loaded from any address

#ifndef SWIPE_BLASTDB_BYTE_LOAD_H
#define SWIPE_BLASTDB_BYTE_LOAD_H

#include "swipe.h"  // UINT32
#include "os_byteswap.h"  // bswap_32, bswap_64
#include <cstdint>  // std::uint64_t
#include <cstring>  // std::memcpy

// numbers stored in the database files, read at any alignment: a cast
// to an integer pointer is undefined behaviour when the address is not
// aligned (reported by UBSan), memcpy is not
inline auto load_uint32_be(char const * const address) -> UINT32
{
  UINT32 value = 0;
  std::memcpy(&value, address, sizeof(value));
  return bswap_32(value);
}

inline auto load_uint64_be(char const * const address) -> std::uint64_t
{
  std::uint64_t value = 0;
  std::memcpy(&value, address, sizeof(value));
  return bswap_64(value);
}

// the residue count of the index file is not byte-swapped (read in the
// byte order of the host, as before)
inline auto load_uint64_host(char const * const address) -> std::uint64_t
{
  std::uint64_t value = 0;
  std::memcpy(&value, address, sizeof(value));
  return value;
}

#endif  // SWIPE_BLASTDB_BYTE_LOAD_H
