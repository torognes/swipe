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

// The 7-bit search kernel with AVX2 (32 database sequences at once,
// __m256i), compiled with -mavx2 and selected at run time
// (cpu_features.avx2): the same algorithm as search7_ssse3(), twice
// as many channels.

#include "search_kernels.h"  // the prototype of the kernel
#include "arch/x86_64/intrinsics_to_functions.h"  // v256_t, v256_load, v256_store, v256_shuffle_8, ...
#include "align_cells.h"  // Ops_7_avx2, align_cells(), No_mask, Mask
#include "view.h"  // View
#include "basics.h"  // BYTE
#include "blastdb/database.h"  // blastdb::SequenceReader, blastdb::getsequence
#include "kernel_sizes.h"  // channels_7_avx2, hearray_row_bytes_avx2
#include "matrices.h"  // score_matrix_width
#include "strands.h"  // entry_seqno, entry_where
#include <array>
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstring>  // std::memset
#include <iterator>  // std::next

#ifndef __AVX2__
#error "search7_avx2.cc must be compiled with -mavx2"
#endif

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

constexpr std::size_t CHANNELS = channels_7_avx2;
constexpr std::size_t CDEPTH = 4;

static_assert(CHANNELS == sizeof(v256_t), "one byte lane per channel");

// the byte 0x80 (-128 has the same bits)
constexpr char byte_0x80 = static_cast<char>(-128);

// the zero score of a 7-bit lane (the scores are stored with a bias of
// 0x80), which is also the lane value that resets a score to zero
// (Ops_7::mask(), align_cells.h)
constexpr BYTE zero_score = 0x80;

// the shuffle indices of the database symbols of one position:
// symbols 0 to 15 select the low table (bit 7 set for 16 to 31: zero),
// symbols 16 to 31 the high table
struct ShuffleIndices
{
  v256_t low;
  v256_t high;
};

inline auto shuffle_indices(v256_t const symbols) -> ShuffleIndices
{
  auto const bit_4 = v256_dup_i8(0x10);
  auto const bit_7 = v256_dup_i8(byte_0x80);
  // bit 4 of the symbol moved to bit 7: set for symbols 16 to 31
  auto const high = v256_shift_left_i16<3>(v256_and(symbols, bit_4));
  return {v256_or(symbols, high), v256_or(symbols, v256_xor(high, bit_7))};
}

inline auto profile_vector(v256_t const low_table,
                           v256_t const high_table,
                           ShuffleIndices const & indices) -> v256_t
{
  return v256_or(v256_shuffle_8(low_table, indices.low),
                 v256_shuffle_8(high_table, indices.high));
}

// The score profile of a block of CDEPTH x CHANNELS database residues:
// for each of the 32 query symbols, CDEPTH vectors (one per database
// position), each holding the score of that query symbol against the
// residue of every channel. A row of the transposed score matrix (32
// bytes: the scores of one query symbol against the 32 database
// symbols) is two 16-entry tables; vpshufb looks up within each
// 128-bit half, so each table is broadcast to both halves. The index
// vectors select the low table for symbols 0 to 15 (bit 7 set
// otherwise: zero) and the high one for symbols 16 to 31.
inline auto dprofile_shuffle7(BYTE * dprofile,
                              BYTE const * score_matrix,
                              BYTE const * dseq_byte) -> void
{
  static_assert(CDEPTH == 4, "four database positions per block");
  auto const * const dseq = reinterpret_cast<v256_t const *>(dseq_byte);
  auto const position_0 = shuffle_indices(v256_load(dseq));
  auto const position_1 = shuffle_indices(v256_load(std::next(dseq, 1)));
  auto const position_2 = shuffle_indices(v256_load(std::next(dseq, 2)));
  auto const position_3 = shuffle_indices(v256_load(std::next(dseq, 3)));

  // the rows are addressed in bytes: std::next() over both __m128i
  // and __m256i pointers in one file does not build with GCC 4.8 and
  // 4.9 (the two vector types had the same mangled name before
  // -fabi-version=6)
  constexpr auto half_row = static_cast<std::ptrdiff_t>(sizeof(v128_t));
  auto * const profile = reinterpret_cast<v256_t *>(dprofile);
  for (std::ptrdiff_t row = 0; row < static_cast<std::ptrdiff_t>(score_matrix_width); ++row)
  {
    auto const * const matrix_row = std::next(score_matrix, 2 * half_row * row);
    auto const low_table = v256_broadcast_128(reinterpret_cast<v128_t const *>(matrix_row));
    auto const high_table = v256_broadcast_128(reinterpret_cast<v128_t const *>(std::next(matrix_row, half_row)));
    auto * const line = std::next(profile, static_cast<std::ptrdiff_t>(CDEPTH) * row);
    v256_store(line, profile_vector(low_table, high_table, position_0));
    v256_store(std::next(line, 1), profile_vector(low_table, high_table, position_1));
    v256_store(std::next(line, 2), profile_vector(low_table, high_table, position_2));
    v256_store(std::next(line, 3), profile_vector(low_table, high_table, position_3));
  }
}

}  // anonymous namespace


auto search7_avx2(KernelQuery<BYTE> const & query,
                  BYTE const * score_matrix,
                  KernelBuffers<BYTE> const & buffers,
                  blastdb::SequenceReader & dbt,
                  KernelBatch const & batch) -> void
{
  // the parameters, one by one
  BYTE * * const q_start = query.profile;
  BYTE const gap_open_penalty = query.gap_open;
  BYTE const gap_extend_penalty = query.gap_extend;
  BYTE * const dprofile = buffers.dprofile;
  BYTE * const hearray = buffers.hearray;
  long const sequences = static_cast<long>(batch.seqnos.size());
  long const * const seqnos = batch.seqnos.data();
  long * const scores = batch.scores.data();
  long const qlen = query.length;

  auto * const hep = reinterpret_cast<v256_t*>(hearray);
  auto const * const * const qp = reinterpret_cast<v256_t const * const *>(q_start);
  std::array<BYTE const *, CHANNELS> d_begin {{}};
  std::array<BYTE const *, CHANNELS> d_end {{}};

  // the database residues of the channels, aligned for the loads
  alignas(v256_t) std::array<BYTE, CDEPTH * CHANNELS> dseq {{}};
  // the lanes of the channels that start a new sequence (0x80), and
  // the scores, read lane by lane
  alignas(v256_t) std::array<BYTE, CHANNELS> restart {{}};
  alignas(v256_t) std::array<BYTE, CHANNELS> lane_scores {{}};
  BYTE const zero = 0;

  std::array<long, CHANNELS> seq_id {{}};
  long next_id = 0;
  long done = 0;

  std::memset(hearray, zero_score, static_cast<std::size_t>(qlen) * hearray_row_bytes_avx2);

  auto const Z = v256_dup_i8(byte_0x80);
  auto const Q = v256_dup_i8(static_cast<char>(gap_open_penalty));
  auto const R = v256_dup_i8(static_cast<char>(gap_extend_penalty));

  auto S = Z;

  for (std::size_t c = 0; c < CHANNELS; c++)
  {
    d_begin[c] = &zero;
    d_end[c] = d_begin[c];
    seq_id[c] = -1;
  }

  // the next CDEPTH residues of channel c (zeros after its end);
  // false when the channel reached the end of its sequence
  auto const fill_channel = [&](std::size_t const c) -> bool
  {
    for (std::size_t j = 0; j < CDEPTH; j++)
    {
      if (d_begin[c] < d_end[c])
      {
        dseq[(CHANNELS * j) + c] = *d_begin[c];
        d_begin[c] = std::next(d_begin[c]);
      }
      else
      {
        dseq[(CHANNELS * j) + c] = 0;
      }
    }
    return d_begin[c] != d_end[c];
  };

  bool easy = false;

  while (true)
  {
    if (easy)
    {
      // fill all channels
      for (std::size_t c = 0; c < CHANNELS; c++)
      {
        if (not fill_channel(c))
        {
          easy = false;
        }
      }

      dprofile_shuffle7(dprofile, score_matrix, dseq.data());
      align_cells<Ops_7_avx2>(S, hep, qp, {Q, R}, qlen, Z, No_mask{});
      continue;
    }

    // One or more sequences ended in the previous block: switch over
    // to new sequences
    easy = true;
    restart.fill(0);
    v256_store(reinterpret_cast<v256_t *>(lane_scores.data()), S);

    for (std::size_t c = 0; c < CHANNELS; c++)
    {
      if (d_begin[c] < d_end[c])
      {
        // this channel has more sequence
        if (not fill_channel(c))
        {
          easy = false;
        }
        continue;
      }

      // sequence in channel c ended: change of sequence
      restart[c] = zero_score;

      long const cand_id = seq_id[c];
      if (cand_id >= 0)
      {
        // save score
        scores[cand_id] = lane_scores[c] - zero_score;
        done++;
      }

      if (next_id < sequences)
      {
        // get next sequence
        seq_id[c] = next_id;
        long const seqnosf = seqnos[next_id];
        View<char> const sequence =
          blastdb::getsequence(dbt, entry_seqno(seqnosf), entry_where(seqnosf), c);
        d_begin[c] = reinterpret_cast<BYTE const *>(sequence.begin());
        d_end[c] = reinterpret_cast<BYTE const *>(sequence.end());
        next_id++;
        if (not fill_channel(c))
        {
          easy = false;
        }
      }
      else
      {
        // no more sequences, empty channel
        seq_id[c] = -1;
        d_begin[c] = &zero;
        d_end[c] = d_begin[c];
        static_cast<void>(fill_channel(c));
      }
    }

    if (done == sequences)
    {
      break;
    }

    dprofile_shuffle7(dprofile, score_matrix, dseq.data());
    auto const mask = v256_load(reinterpret_cast<v256_t const *>(restart.data()));
    align_cells<Ops_7_avx2>(S, hep, qp, {Q, R}, qlen, Z, Mask<Ops_7_avx2>{mask});
  }
}
