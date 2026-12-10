/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2014 Torbjorn Rognes, University of Oslo,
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

// The vector operations of the 128-bit kernels with NEON (aarch64,
// GitHub #36): the same names and the same results as
// arch/x86_64/intrinsics_to_functions.h (the SSE2 operations), lane by
// lane. NEON has the saturated arithmetic (sqadd, sqsub) and the
// maxima (umax, smax) of SSE2; the interleaves are zip1 and zip2, and
// the byte masks of pmovmskb are rebuilt from the comparison masks.
// SSSE3's table lookup (pshufb) has no equivalent here: NEON's tbl
// gives zero for every index from 16 (pshufb reads the low 4 bits of
// indices 16 to 31), so the 7-bit score profile of aarch64 uses a
// lookup of its own, in a 32-byte table (arch/aarch64/search7_neon.cc).
//
// Lanes are numbered in memory order, as on x86 (aarch64 Linux and
// macOS are little-endian): lane i of 8 bits is byte i, lane i of 16
// bits is bytes 2i and 2i + 1.

#ifndef SWIPE_ARCH_AARCH64_INTRINSICS_TO_FUNCTIONS_H
#define SWIPE_ARCH_AARCH64_INTRINSICS_TO_FUNCTIONS_H

#include <arm_neon.h>
#include <array>
#include <cstdint>  // std::uint8_t, std::uint16_t


// 16 bytes: 16 lanes of 8 bits, or 8 lanes of 16 bits. The kernels
// cast their byte buffers to v128_t pointers and dereference them, as
// they do with __m128i: may_alias, as __m128i has, tells the compiler
// that a v128_t can be read and written over other types
using v128_t [[gnu::may_alias]] = uint8x16_t;

static_assert(sizeof(v128_t) == 16, "16 bytes");


// 16 lanes of 8 bits

// signed saturated addition (paddsb)
inline auto v_adds_i8(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_s8(vqaddq_s8(vreinterpretq_s8_u8(lhs), vreinterpretq_s8_u8(rhs)));
}

// signed saturated subtraction (psubsb)
inline auto v_subs_i8(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_s8(vqsubq_s8(vreinterpretq_s8_u8(lhs), vreinterpretq_s8_u8(rhs)));
}

// unsigned maximum (pmaxub)
inline auto v_max_u8(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vmaxq_u8(lhs, rhs);
}


// 8 lanes of 16 bits

// signed saturated addition (paddsw)
inline auto v_adds_i16(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_s16(vqaddq_s16(vreinterpretq_s16_u8(lhs), vreinterpretq_s16_u8(rhs)));
}

// signed saturated subtraction (psubsw)
inline auto v_subs_i16(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_s16(vqsubq_s16(vreinterpretq_s16_u8(lhs), vreinterpretq_s16_u8(rhs)));
}

// signed maximum (pmaxsw)
inline auto v_max_i16(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_s16(vmaxq_s16(vreinterpretq_s16_u8(lhs), vreinterpretq_s16_u8(rhs)));
}


// whole vectors

// aligned load of 16 bytes (the kernels pass aligned pointers, NEON
// does not require it)
inline auto v_load(v128_t const * const ptr) -> v128_t
{
  return vld1q_u8(reinterpret_cast<std::uint8_t const *>(ptr));
}

// aligned store of 16 bytes
inline auto v_store(v128_t * const ptr, v128_t const vector) -> void
{
  vst1q_u8(reinterpret_cast<std::uint8_t *>(ptr), vector);
}

// load of 8 bytes into the low half, the high half set to zero (movq;
// ptr needs no alignment)
inline auto v_load_64(void const * const ptr) -> v128_t
{
  return vcombine_u8(vld1_u8(static_cast<std::uint8_t const *>(ptr)), vdup_n_u8(0));
}


// interleaving of the low (merge_lo, zip1) or high (merge_hi, zip2)
// halves of two vectors, by lanes of 8, 16, 32 or 64 bits (punpckl*,
// punpckh*): the transpositions of the score profile builders

inline auto v_merge_lo_8(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vzip1q_u8(lhs, rhs);
}

inline auto v_merge_lo_16(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u16(vzip1q_u16(vreinterpretq_u16_u8(lhs), vreinterpretq_u16_u8(rhs)));
}

inline auto v_merge_hi_16(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u16(vzip2q_u16(vreinterpretq_u16_u8(lhs), vreinterpretq_u16_u8(rhs)));
}

inline auto v_merge_lo_32(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u32(vzip1q_u32(vreinterpretq_u32_u8(lhs), vreinterpretq_u32_u8(rhs)));
}

inline auto v_merge_hi_32(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u32(vzip2q_u32(vreinterpretq_u32_u8(lhs), vreinterpretq_u32_u8(rhs)));
}

inline auto v_merge_lo_64(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u64(vzip1q_u64(vreinterpretq_u64_u8(lhs), vreinterpretq_u64_u8(rhs)));
}

inline auto v_merge_hi_64(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vreinterpretq_u8_u64(vzip2q_u64(vreinterpretq_u64_u8(lhs), vreinterpretq_u64_u8(rhs)));
}


// bitwise operations (whole vectors)

inline auto v_and(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vandq_u8(lhs, rhs);
}

inline auto v_or(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return vorrq_u8(lhs, rhs);
}

inline auto v_xor(v128_t const lhs, v128_t const rhs) -> v128_t
{
  return veorq_u8(lhs, rhs);
}


// all 16 lanes of 8 bits set to value
inline auto v_dup_i8(char const value) -> v128_t
{
  return vdupq_n_u8(static_cast<std::uint8_t>(value));
}

// each lane of 16 bits shifted left by 'count' bits (psllw); the count
// is a template parameter, as the instruction takes an immediate
template <int count>
inline auto v_shift_left_i16(v128_t const vector) -> v128_t
{
  static_assert(count >= 0 and count < 16, "a shift within the lane");
  return vreinterpretq_u8_u16(vshlq_n_u16(vreinterpretq_u16_u8(vector), count));
}


// all 8 lanes of 16 bits set to value
inline auto v_dup_i16(short const value) -> v128_t
{
  return vreinterpretq_u8_s16(vdupq_n_s16(value));
}


namespace neon_lanes {

// a comparison mask of 16-bit lanes (all bits set where it holds),
// packed as pmovmskb does: two bits per lane, bits 2i and 2i + 1 for
// lane i. Each lane keeps its own two bits, then the horizontal sum
// (addv) collects them: the bits do not overlap, so the sum is their
// union
inline auto byte_mask(uint16x8_t const comparison) -> unsigned int
{
  static constexpr std::array<std::uint16_t, 8> lane_bits {{
    0x0003, 0x000c, 0x0030, 0x00c0, 0x0300, 0x0c00, 0x3000, 0xc000}};
  return vaddvq_u16(vandq_u16(comparison, vld1q_u16(lane_bits.data())));
}

}  // namespace neon_lanes

// lanewise comparisons of 16-bit signed lanes, packed into a byte mask
// (as pcmpgtw or pcmpeqw, then pmovmskb): two bits per lane, bits 2i
// and 2i + 1 for lane i
inline auto v_mask_gt_i16(v128_t const lhs, v128_t const rhs) -> unsigned int
{
  return neon_lanes::byte_mask(vcgtq_s16(vreinterpretq_s16_u8(lhs), vreinterpretq_s16_u8(rhs)));
}

inline auto v_mask_eq_i16(v128_t const lhs, v128_t const rhs) -> unsigned int
{
  return neon_lanes::byte_mask(vceqq_s16(vreinterpretq_s16_u8(lhs), vreinterpretq_s16_u8(rhs)));
}

#endif  // SWIPE_ARCH_AARCH64_INTRINSICS_TO_FUNCTIONS_H
