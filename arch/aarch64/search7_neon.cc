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

// The 7-bit kernel with NEON: the score profile built by table
// lookups (tbl) in the transposed score matrix, as the SSSE3 kernel
// (arch/x86_64/SSSE3/search7_ssse3.cc) does with pshufb. A row of the
// matrix (32 bytes) fits in the two registers of one tbl, which reads
// the 32 scores of the database symbols 0 to 31 at once (pshufb reads
// 16: SSSE3 needs two lookups and a merge per vector). The search loop
// is shared with the SSE2 version (search7_shared.h).

#include "swipe.h"
#include "search_kernels.h"  // the prototype of the kernel
#include "arch/intrinsics_to_functions.h"  // v128_t, v_load, v_store, as_v128
#include "search7_shared.h"  // search7_blocks(), depth_7
#include <arm_neon.h>
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <iterator>  // std::next

constexpr std::size_t CDEPTH = depth_7;

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// profile_row(row) strides, in 16-byte vectors: a row of the 32 x 32 score
// matrix is two vectors, a row of the profile one vector per CDEPTH
constexpr std::ptrdiff_t matrix_row_vectors = 2;
constexpr auto profile_row_vectors = static_cast<std::ptrdiff_t>(CDEPTH);

static_assert(score_matrix_width == matrix_row_vectors * sizeof(v128_t),
              "a row of the score matrix fills the two registers of a lookup");

// the scores of a row of the matrix for the 16 database symbols of one
// position (symbols 0 to 31, as the rows of the matrix: tbl would give
// zero from 32, where the SSE2 kernel would read past the row)
inline auto profile_vector(uint8x16x2_t const & table, v128_t const symbols) -> v128_t
{
  return vqtbl2q_u8(table, symbols);
}

inline auto dprofile_lookup7(BYTE * dprofile,
                             BYTE const * score_matrix,
                             BYTE const * dseq_byte) -> void
{
  static_assert(CDEPTH == 4, "four database positions per block");
  auto const * const dseq = as_v128(dseq_byte);

  // the database symbols of the four positions (16 channels each)
  auto const position_0 = v_load(dseq);
  auto const position_1 = v_load(std::next(dseq, 1));
  auto const position_2 = v_load(std::next(dseq, 2));
  auto const position_3 = v_load(std::next(dseq, 3));

  // one row of the score matrix, looked up into the four vectors of a
  // row of the profile
  auto const * const matrix = as_v128(score_matrix);
  auto * const profile = as_v128(dprofile);
  auto const profile_row = [&](std::ptrdiff_t const row) -> void
  {
    auto const * const matrix_row = std::next(matrix, matrix_row_vectors * row);
    auto * const profile_line = std::next(profile, profile_row_vectors * row);
    uint8x16x2_t const table {{v_load(matrix_row), v_load(std::next(matrix_row))}};
    v_store(profile_line, profile_vector(table, position_0));
    v_store(std::next(profile_line, 1), profile_vector(table, position_1));
    v_store(std::next(profile_line, 2), profile_vector(table, position_2));
    v_store(std::next(profile_line, 3), profile_vector(table, position_3));
  };

  // four rows per iteration, as the SSSE3 builder
  static_assert(score_matrix_width % 4 == 0, "rows in groups of four");
  for (std::ptrdiff_t row = 0; row < static_cast<std::ptrdiff_t>(score_matrix_width); row += 4)
  {
    profile_row(row);
    profile_row(row + 1);
    profile_row(row + 2);
    profile_row(row + 3);
  }
}

}  // anonymous namespace

auto search7_neon(KernelQuery<BYTE> const & query,
                  BYTE const * const score_matrix,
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

  auto const build_profile = [](BYTE * const profile,
                                BYTE const * const matrix,
                                BYTE const * const dseq) -> void
  {
    dprofile_lookup7(profile, matrix, dseq);
  };
  search7_blocks(build_profile, q_start, gap_open_penalty, gap_extend_penalty,
                 score_matrix, dprofile, hearray, dbt, sequences, seqnos,
                 scores, qlen);
}
