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

// The SIMD search kernels (search7.cc, search16.cc, search16s.cc, and
// their variants: x86-64 search7_ssse3 (arch/x86_64/SSSE3/, compiled
// with -mssse3) and the AVX2 kernels (arch/x86_64/AVX2/), aarch64
// search7_neon (arch/aarch64/), riscv64 search7_rvv, search7_rvv256 and
// search16(s)_rvv256 (arch/riscv64/)). Each takes the query, its work
// buffers and the batch of database entries as three groups
// (KernelQuery, KernelBuffers, KernelBatch below). Only the kernel
// dispatch (arch/*/search_dispatch.cc) calls them: the other files
// call the dispatch functions of arch/search_dispatch.h.
// [moved from swipe.h]

#ifndef SWIPE_SEARCH_KERNELS_H
#define SWIPE_SEARCH_KERNELS_H

#include "basics.h"  // BYTE, WORD
#include "blastdb/database.h"  // blastdb::SequenceReader, blastdb::SequenceReaderPtr
#include "span.h"  // Span
#include "view.h"  // View

// the parameters of a kernel call, in three groups (cells: BYTE for the
// 7-bit kernels, WORD for the 16-bit kernels)

// the query side, the same for every database sequence of the call
template <typename Cell>
struct KernelQuery
{
  Cell * * profile;  // a row of the query score profile per query position (q_start)
  long length;       // the query positions (qlen)
  Cell gap_open;     // the penalty of the first position of a gap (open + extend)
  Cell gap_extend;   // the penalty of each next position
};

// the work arrays of the calling thread
template <typename Cell>
struct KernelBuffers
{
  Cell * dprofile;  // the score profile of a block of database residues
  Cell * hearray;   // the H and E scores of the query positions
};

// the database entries of the call, and their results (one per entry)
struct KernelBatch
{
  View<long> seqnos;   // packed entries (sequence number, strand, frame)
  Span<long> scores;
  Span<long> bestpos;  // 16-bit kernels: the database end of the best cell (7-bit: empty)
  Span<long> bestq;    // search16s: the query end of the best cell (otherwise: empty)
};


auto search7(KernelQuery<BYTE> const & query,
             BYTE const * score_matrix,
             KernelBuffers<BYTE> const & buffers,
             blastdb::SequenceReader & dbt,
             KernelBatch const & batch) -> void;

auto search7_ssse3(KernelQuery<BYTE> const & query,
                   BYTE const * score_matrix,
                   KernelBuffers<BYTE> const & buffers,
                   blastdb::SequenceReader & dbt,
                   KernelBatch const & batch) -> void;

auto search7_avx2(KernelQuery<BYTE> const & query,
                  BYTE const * score_matrix,
                  KernelBuffers<BYTE> const & buffers,
                  blastdb::SequenceReader & dbt,
                  KernelBatch const & batch) -> void;

// riscv64 with the V extension (arch/riscv64/search7_rvv.cc): the
// score profile built from the transposed score matrix
auto search7_rvv(KernelQuery<BYTE> const & query,
                 BYTE const * score_matrix,
                 KernelBuffers<BYTE> const & buffers,
                 blastdb::SequenceReader & dbt,
                 KernelBatch const & batch) -> void;

// riscv64, VLEN >= 256 (arch/riscv64/search7_rvv.cc and
// search16_rvv256.cc): 32-byte vectors, as the AVX2 kernels
auto search7_rvv256(KernelQuery<BYTE> const & query,
                    BYTE const * score_matrix,
                    KernelBuffers<BYTE> const & buffers,
                    blastdb::SequenceReader & dbt,
                    KernelBatch const & batch) -> void;

// aarch64 (arch/aarch64/search7_neon.cc): the score profile built by
// NEON table lookups in the transposed score matrix
auto search7_neon(KernelQuery<BYTE> const & query,
                  BYTE const * score_matrix,
                  KernelBuffers<BYTE> const & buffers,
                  blastdb::SequenceReader & dbt,
                  KernelBatch const & batch) -> void;

auto search16_rvv256(KernelQuery<WORD> const & query,
                     WORD const * score_matrix,
                     KernelBuffers<WORD> const & buffers,
                     blastdb::SequenceReader & dbt,
                     KernelBatch const & batch) -> void;

auto search16s_rvv256(KernelQuery<WORD> const & query,
                      WORD const * score_matrix,
                      KernelBuffers<WORD> const & buffers,
                      blastdb::SequenceReaderPtr const * dbta,
                      KernelBatch const & batch) -> void;

auto search16(KernelQuery<WORD> const & query,
              WORD const * score_matrix,
              KernelBuffers<WORD> const & buffers,
              blastdb::SequenceReader & dbt,
              KernelBatch const & batch) -> void;

auto search16s(KernelQuery<WORD> const & query,
               WORD const * score_matrix,
               KernelBuffers<WORD> const & buffers,
               blastdb::SequenceReaderPtr const * dbta,
               KernelBatch const & batch) -> void;

auto search16_avx2(KernelQuery<WORD> const & query,
                   WORD const * score_matrix,
                   KernelBuffers<WORD> const & buffers,
                   blastdb::SequenceReader & dbt,
                   KernelBatch const & batch) -> void;

auto search16s_avx2(KernelQuery<WORD> const & query,
                    WORD const * score_matrix,
                    KernelBuffers<WORD> const & buffers,
                    blastdb::SequenceReaderPtr const * dbta,
                    KernelBatch const & batch) -> void;

#endif  // SWIPE_SEARCH_KERNELS_H
