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

#include "search_data.h"
#include "arch/search_dispatch.h"  // kernel_vector_bytes, search16s_dispatch
#include <algorithm>  // std::generate, std::min
#include <array>
#include <cassert>
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <functional>  // std::cref, std::ref
#include <iterator>  // std::begin, std::end, std::next
#include <mutex>  // std::mutex, std::lock_guard
#include <thread>
#include <vector>

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the alignment work is distributed in 7 bins: one per query strand
// and frame (3 x 2), and one for the hits that are not aligned
constexpr std::size_t unaligned_bin = frame_count;
constexpr std::size_t align_bins = frame_count + 1;

// the distribution of the hits among the alignment threads: chunks of
// each bin, handed out by align_getwork() under the mutex (local to
// align_threads()), and the results of the query, whose hits are aligned
struct AlignWork
{
  AlignWork(Database const & searched, Query const & searched_query,
            QueryResults & query_results) :
    database(searched), query(searched_query), results(query_results) {}
  Database const & database;  // read by the threads
  Query const & query;  // whose hits are aligned
  QueryResults & results;
  std::mutex mutex;
  long maxchunksize = 0;  // the largest chunk: the size of the lists
  std::size_t kernel_bytes = 0;  // the vectors of the query's kernels
  long alignedhits = 0;  // the first hit of the next chunk
  Buffer<long> hits_sorted;  // the hits, in alignment order
  std::size_t volnext = 0;  // the next bin with chunks left
  std::array<long, align_bins> volseqs {{}};  // the hits left in each bin
  std::array<long, align_bins> volchunks {{}};  // the chunks left in each bin
};

auto align_init(Parameters const & parameters, AlignWork const & work,
                search_data & data) -> void
{
  data.dbt = blastdb::make_reader(work.database);

  std::generate(std::begin(data.dbta), std::end(data.dbta),
                [&work]() -> blastdb::SequenceReaderPtr { return blastdb::make_sequence_reader(work.database); });

  data.dprofile.resize(profile_bytes);
  // a symbol's row in the score profile of search16s(): 1 database
  // residue x 16 bytes of lanes (32 bytes with AVX2)
  auto const kernel_bytes = work.kernel_bytes;
  long const hearraylen = query_tables_init(parameters, work.query, data,
                                            static_cast<std::ptrdiff_t>(kernel_bytes),
                                            data.qtable);
  assert(hearraylen == longest_query_frame(parameters, work.query));

  //  fprintf(out, "hearray length = %ld\n", hearraylen);

  data.hearray.resize(static_cast<std::size_t>(hearraylen) *
                      hearray_row_bytes_of(kernel_bytes));

  auto const listsize = static_cast<std::size_t>(work.maxchunksize);
  //  if ((symtype == 3) || (symtype == 4))
  //    listsize *= 6;

  data.start_list.resize(listsize);
  data.start_hits.resize(listsize);
  data.in_list.resize(listsize);
  data.out_list.resize(listsize);
  data.scores.resize(listsize);
  data.bestpos.resize(listsize);
  data.bestq.resize(listsize);

  if (parameters.symtype == SymbolType::blastn)
  {
    data.qstrand1 = parameters.querystrands == QueryStrands::minus ? 1 : 0;
    data.qframe1 = 0;
    data.qstrand2 = parameters.querystrands == QueryStrands::plus ? 0 : 1;
    data.qframe2 = 0;

    data.dstrand1 = 0;
    data.dframe1 = 0;
    data.dstrand2 = 0;
    data.dframe2 = 0;
  }
  else if (parameters.symtype == SymbolType::blastx)
  {
    data.qstrand1 = parameters.querystrands == QueryStrands::minus ? 1 : 0;
    data.qframe1 = 0;
    data.qstrand2 = parameters.querystrands == QueryStrands::plus ? 0 : 1;
    data.qframe2 = 2;

    data.dstrand1 = 0;
    data.dframe1 = 0;
    data.dstrand2 = 0;
    data.dframe2 = 0;
  }
  else if (parameters.symtype == SymbolType::tblastn)
  {
    data.qstrand1 = 0;
    data.qframe1 = 0;
    data.qstrand2 = 0;
    data.qframe2 = 0;

    data.dstrand1 = 0;
    data.dframe1 = 0;
    data.dstrand2 = 1;
    data.dframe2 = 2;
  }
  else if (parameters.symtype == SymbolType::tblastx)
  {
    data.qstrand1 = parameters.querystrands == QueryStrands::minus ? 1 : 0;
    data.qframe1 = 0;
    data.qstrand2 = parameters.querystrands == QueryStrands::plus ? 0 : 1;
    data.qframe2 = 2;

    data.dstrand1 = 0;
    data.dframe1 = 0;
    data.dstrand2 = 1;
    data.dframe2 = 2;
  }
  else
  {
    data.qstrand1 = 0;
    data.qframe1 = 0;
    data.qstrand2 = 0;
    data.qframe2 = 0;

    data.dstrand1 = 0;
    data.dframe1 = 0;
    data.dstrand2 = 0;
    data.dframe2 = 0;
  }
}

// the hits hitfirst to hitlast of the list, for align_chunk()
struct HitChunk
{
  long first;
  long last;
};

auto align_chunk(Parameters const & parameters, ScoreMatrices const & matrices,
                 AlignWork const & work, search_data & data, HitChunk const chunk) -> void
{
  long const hitfirst = chunk.first;
  long const hitlast = chunk.last;
  auto const chunk_hits = make_view(work.hits_sorted)
    .subspan(static_cast<std::size_t>(hitfirst), static_cast<std::size_t>(hitlast - hitfirst + 1));
  if (hitlast < parameters.alignments)
  {

    for (long qstrand = data.qstrand1; qstrand <= data.qstrand2; qstrand++)
    {
      for(long qframe = data.qframe1; qframe <= data.qframe2; qframe++)
      {
	data.start_count = 0;

	for (auto const hs : chunk_hits)
	{
	  auto const hit = hits_gethit(work.results, hs);

	  if ((qstrand == hit.strands.qstrand) && (qframe == hit.strands.qframe))
	  {
	    data.start_hits[data.start_count] = hs;
	    data.start_list[data.start_count] =
	      pack_entry({hit.seqno, {hit.strands.dstrand, hit.strands.dframe}});
	    data.start_count++;
	  }
	}

	if (data.start_count != 0)
	{
	  //	  printf("Aligning %ld sequences.\n", data.start_count);


	  BYTE ** qtable = data.qtable[frame_index(qstrand, qframe)].data();
	  long const qlen = data.qlen[frame_index(qstrand, qframe)];
      
	  /* 16-bit search, 8x1 db symbols, with alignment end */
	  
	  // the 16-bit penalties are only used when they fit (KI-13:
	  // otherwise no 16-bit result is accepted)
	  search16s_dispatch(reinterpret_cast<WORD**>(qtable),
			     static_cast<WORD>(parameters.gapopenextend),
			     static_cast<WORD>(parameters.gapextend),
			     matrices,
			     buffer_as<WORD>(data.dprofile),
			     buffer_as<WORD>(data.hearray),
			     data.dbta.data(),
			     static_cast<long>(data.start_count),
			     data.start_list.data(),
			     data.scores.data(),
			     data.bestpos.data(),
			     data.bestq.data(),
			     static_cast<int>(qlen),
			     work.kernel_bytes);
	
	  for (std::size_t i = 0; i < data.start_count; i++)
	  {
	    long const pos = data.bestpos[i];
	    long const bestq = data.bestq[i];
	  
	    //	  fprintf(out, "seqno=%ld score=%ld bestpos=%ld\n", seqno, score, pos);
	  
	    long const hitno = data.start_hits[i];

	    if (data.scores[i] < matrices.limit_16)
	    {
	      hits_enter_align_hint(work.results, hitno, bestq, pos);
	    }
	  }
	}
      }
    }
  }

  for (auto const hitno : chunk_hits)
  {
    hits_align(parameters, matrices.score_63, work.results, data.dbt, hitno);
  }
}

auto align_done(search_data & data) -> void
{

  for (auto & db_thread : data.dbta)
  {
    db_thread.reset();
  }

  data.dbt = blastdb::Reader();
}



auto align_threads_init(Parameters const & parameters, AlignWork & work) -> void
{
  auto const hits = hits_getcount(work.results);

  work.hits_sorted = hits_sort(work.results);
  work.kernel_bytes = kernel_vector_bytes(longest_query_frame(parameters, work.query), parameters.threads);

  work.volseqs.fill(0);

  // the first hits (up to the number of alignments) are binned per
  // query strand and frame, the others in the unaligned bin
  auto const aligned = std::min(hits, parameters.alignments);
  for (long i = 0; i < aligned; i++)
  {
    auto const strands = hits_gethit(work.results, i).strands;
    work.volseqs[frame_index(strands.qstrand, strands.qframe)]++;
  }
  work.volseqs[unaligned_bin] += hits - aligned;

  work.maxchunksize = calc_chunks(make_view(work.volseqs),
                                  work.volchunks.data(),
                                  {parameters.threads, static_cast<long>(work.kernel_bytes / sizeof(WORD))});

  work.alignedhits = 0;
  work.volnext = 0;

  work.volnext = next_bin_with_chunks(make_view(work.volchunks), work.volnext);
}

auto align_getwork(AlignWork & work, long * first, long * last) -> int
{
  int status = 0;

  std::lock_guard<std::mutex> const lock(work.mutex);
  if (work.volnext < align_bins)
  {
    long const seqcount = work.volseqs[work.volnext];
    long const chunks = work.volchunks[work.volnext];
    long const chunksize = ((seqcount+chunks-1) / chunks);

    * first = work.alignedhits;
    * last = work.alignedhits + chunksize - 1;

    work.alignedhits += chunksize;
    status = 1;

    work.volseqs[work.volnext] -= chunksize;
    work.volchunks[work.volnext]--;

    work.volnext = next_bin_with_chunks(make_view(work.volchunks), work.volnext);
  }
  return status;
}

auto align_worker(Parameters const & parameters, ScoreMatrices const & matrices,
                  AlignWork & work) -> void
{
  search_data sd;
  align_init(parameters, work, sd);

  long i = 0;
  long j = 0;
  while (align_getwork(work, &i, &j) != 0)
  {
    align_chunk(parameters, matrices, work, sd, {i, j});
  }

  align_done(sd);
}

}  // anonymous namespace

auto align_threads(Parameters const & parameters, ScoreMatrices const & matrices,
                   Database const & database, Query const & query,
                   QueryResults & results) -> void
{
  AlignWork work(database, query, results);
  align_threads_init(parameters, work);

  std::vector<std::thread> workers;
  workers.reserve(static_cast<std::size_t>(parameters.threads));
  for (long t = 0; t < parameters.threads; t++)
  {
    workers.emplace_back(align_worker, std::cref(parameters), std::cref(matrices), std::ref(work));
  }
  for (auto & worker_thread : workers)
  {
    worker_thread.join();
  }
}
