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

#include "arch/search_dispatch.h"
#include "arch/x86_64/cpu_features.h"  // cpu_features
#include "search_kernels.h"  // search7, search7_ssse3, search7_avx2, ...
#include "swipe.h"  // BYTE, WORD, ScoreMatrices, vector_bytes, vector_bytes_avx2
#include <cassert>
#include <cstddef>  // std::size_t


// The x86-64 kernels: AVX2 when the processor has it (32-byte
// vectors), else SSSE3 for the 7-bit profile (pshufb, which reads the
// transposed score matrix), else SSE2 (16-byte vectors)

namespace {

// the 16-bit score matrix, as the 16-bit kernels read it
auto matrix_16(ScoreMatrices const & matrices) noexcept -> WORD const *
{
  return reinterpret_cast<WORD const *>(matrices.score_16.data());
}

}  // anonymous namespace


// whatever the query and the threads
auto kernel_vector_bytes(long /* longest_query */, long /* threads */) noexcept -> std::size_t
{
  return cpu_features.avx2 ? vector_bytes_avx2 : vector_bytes;
}


auto search7_dispatch(KernelQuery<BYTE> const & query,
                      ScoreMatrices const & matrices,
                      KernelBuffers<BYTE> const & buffers,
                      blastdb::SequenceReader & dbt,
                      KernelBatch const & batch,
                      std::size_t const kernel_bytes) -> void
{
  if (kernel_bytes == vector_bytes_avx2)
  {
    assert(cpu_features.avx2);
    search7_avx2(query, reinterpret_cast<BYTE const *>(matrices.score_7t.data()),
                 buffers, dbt, batch);
    return;
  }
  if (cpu_features.ssse3)
  {
    search7_ssse3(query, reinterpret_cast<BYTE const *>(matrices.score_7t.data()),
                  buffers, dbt, batch);
    return;
  }
  search7(query, reinterpret_cast<BYTE const *>(matrices.score_7.data()), buffers, dbt, batch);
}


auto search16_dispatch(KernelQuery<WORD> const & query,
                       ScoreMatrices const & matrices,
                       KernelBuffers<WORD> const & buffers,
                       blastdb::SequenceReader & dbt,
                       KernelBatch const & batch,
                       std::size_t const kernel_bytes) -> void
{
  if (kernel_bytes == vector_bytes_avx2)
  {
    assert(cpu_features.avx2);
    search16_avx2(query, matrix_16(matrices), buffers, dbt, batch);
    return;
  }
  search16(query, matrix_16(matrices), buffers, dbt, batch);
}


auto search16s_dispatch(KernelQuery<WORD> const & query,
                        ScoreMatrices const & matrices,
                        KernelBuffers<WORD> const & buffers,
                        blastdb::SequenceReaderPtr const * const dbta,
                        KernelBatch const & batch,
                        std::size_t const kernel_bytes) -> void
{
  if (kernel_bytes == vector_bytes_avx2)
  {
    assert(cpu_features.avx2);
    search16s_avx2(query, matrix_16(matrices), buffers, dbta, batch);
    return;
  }
  search16s(query, matrix_16(matrices), buffers, dbta, batch);
}
