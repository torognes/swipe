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

#ifndef SWIPE_KERNEL_SIZES_H
#define SWIPE_KERNEL_SIZES_H

#include <cstddef>  // std::size_t

// the channels (database sequences searched at once) of the kernels:
// 16 bytes in the 7-bit kernel, 8 words in the 16-bit kernels; c, the
// channel of blastdb::getsequence(), is below max_channels
constexpr std::size_t channels_7 = 16;
constexpr std::size_t channels_7_avx2 = 32;
constexpr std::size_t channels_16 = 8;
constexpr std::size_t channels_16_avx2 = 16;
constexpr std::size_t max_channels = channels_7_avx2;
static_assert(channels_7 <= max_channels, "a buffer per channel");
static_assert(channels_16 <= max_channels, "a buffer per channel");
static_assert(channels_16_avx2 <= max_channels, "a buffer per channel");

// the SIMD vectors of the kernels (SSE, __m128i) are 16 bytes, and
// the buffers they load from and store to are aligned on them
constexpr std::size_t vector_bytes = 16;

// the AVX2 vectors (__m256i) are 32 bytes: the buffers allocated by
// xmalloc() are aligned on the widest vector
constexpr std::size_t vector_bytes_avx2 = 32;

// the H/E array of the kernels: per query position, H and E, one
// vector each
constexpr auto hearray_row_bytes_of(std::size_t const bytes) -> std::size_t
{
  return 2 * bytes;
}
constexpr std::size_t hearray_row_bytes = hearray_row_bytes_of(vector_bytes);
constexpr std::size_t hearray_row_bytes_avx2 = hearray_row_bytes_of(vector_bytes_avx2);

#endif  // SWIPE_KERNEL_SIZES_H
