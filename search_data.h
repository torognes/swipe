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

// the data of a search or alignment thread, and the functions shared
// by the search threads (search_threads.cc) and the alignment threads
// (align_threads.cc)

#ifndef SWIPE_SEARCH_DATA_H
#define SWIPE_SEARCH_DATA_H

#include "swipe.h"
#include "fatal_allocator.h"  // Buffer
#include <algorithm>  // std::find_if
#include <array>
#include <cassert>
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstdint>  // std::uintptr_t
#include <iterator>  // std::distance, std::next

// the score profile of the SIMD kernels: 32 symbols x 64 bytes (4
// database residues x 16 bytes of lanes)
constexpr std::size_t profile_bytes = std::size_t{32} * 64;

// a byte buffer of the kernels (profile, H/E array) as an array of
// Element (WORD for the 16-bit kernels, long for search63()): a cast
// through void *, the buffers being aligned by xmalloc(), as a direct
// cast from a byte pointer warns on the targets that require aligned
// accesses (-Wcast-align: mips64, and riscv64 by default)
template <typename Element>
inline auto buffer_as(Buffer<BYTE> & buffer) -> Element *
{
  assert(reinterpret_cast<std::uintptr_t>(buffer.data()) % alignof(Element) == 0);
  return static_cast<Element *>(static_cast<void *>(buffer.data()));
}

// a chunk of work handed out to a thread under the mutex: the
// database sequences first to last (search_getwork()), or the hits
// first to last of the list (align_getwork())
struct WorkChunk
{
  long first;
  long last;
};

// strands first_strand to last_strand, and frames first_frame to
// last_frame of each (bounds included)
struct FrameRange
{
  long first_strand;
  long last_strand;
  long first_frame;
  long last_frame;
};

// the strands and frames searched, of the query (blastn: its strands;
// blastx and tblastx: its frames) and of the database sequences
// (tblastn and tblastx: their frames)
struct SearchedFrames
{
  FrameRange query;
  FrameRange database;
};

auto searched_frames(Parameters const & parameters) noexcept -> SearchedFrames;

struct search_data
{
  blastdb::Reader dbt;
  std::array<blastdb::SequenceReaderPtr, channels_16_avx2> dbta;  // one per channel of search16s

  Buffer<BYTE> dprofile;  // profile_bytes
  Buffer<BYTE> hearray;
  std::array<Buffer<BYTE *>, frame_count> qtable;  // empty: tables not allocated

  Buffer<long> scores;
  Buffer<long> bestpos;
  Buffer<long> bestq;
  Buffer<long> start_list;
  Buffer<long> in_list;
  Buffer<long> out_list;

  std::array<long, frame_count> qlen;

  std::size_t start_count;
  std::size_t in_count;
  std::size_t out_count;

  Buffer<long> start_hits;

  WorkChunk seqs;  // the database sequences of search_chunk()

  SearchedFrames frames;
};

// the first bin (volume, or bin of hits) from 'first' on with chunks
// left, or chunks.size() when none is left; first is at most
// chunks.size()
inline auto next_bin_with_chunks(View<long> const chunks, std::size_t const first) -> std::size_t
{
  assert(first <= chunks.size());
  auto const found = std::find_if(std::next(chunks.begin(), static_cast<std::ptrdiff_t>(first)),
                                  chunks.end(),
                                  [](long const count) -> bool { return count != 0; });
  return static_cast<std::size_t>(std::distance(chunks.begin(), found));
}

// the threads that share the work, and the channels of their kernel
struct Chunking
{
  long threads;
  long channels;
};

// the chunks of each volume (or bin) of volume_sequences, written to
// volume_chunks (as many entries); returns the size of the largest one
auto calc_chunks(View<long> volume_sequences,
		 long * volume_chunks,
		 Chunking chunking) -> long;

// the query tables (qtables: data.qtable) and
// lengths (data.qlen) of the strands or frames searched, for a profile
// with rows of row_bytes; returns the longest query length
auto query_tables_init(Parameters const & parameters,
		       Query const & query,
		       search_data & data,
		       std::ptrdiff_t row_bytes,
		       std::array<Buffer<BYTE *>, frame_count> & qtables) -> long;

// the length of the longest query strand or frame searched (the
// longest query length of query_tables_init())
auto longest_query_frame(Parameters const & parameters, Query const & query) -> long;

// the distribution of the database sequences among the search threads:
// chunks of each volume, handed out by search_getwork() under the mutex
// (search_threads.cc: SearchWork)
struct SearchPlan
{
  long maxchunksize = 0;  // the largest chunk: the size of the lists
  std::size_t kernel_bytes = 0;  // the vectors of the query's kernels
  std::size_t volnext = 0;  // the next volume with chunks left
  long seqnext = 0;  // the first sequence of the next chunk
  Buffer<long> volchunks;  // the chunks left in each volume
  Buffer<long> volseqs;  // the sequences left in each volume
};

// search_threads.cc: the search of a query by parameters.threads threads
auto prepare_search(Parameters const & parameters, DatabaseSummary const & summary,
                    Query const & query) -> SearchPlan;
auto run_threads(Parameters const & parameters, ScoreMatrices const & matrices,
                 Database const & database, Query const & query, SearchPlan plan,
                 QueryResults & results, SearchRun & run) -> void;

// align_threads.cc: the alignment of the hits of a query
auto align_threads(Parameters const & parameters, ScoreMatrices const & matrices,
                   Database const & database, Query const & query,
                   QueryResults & results) -> void;

#endif  // SWIPE_SEARCH_DATA_H
