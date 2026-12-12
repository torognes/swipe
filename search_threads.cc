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
#include "arch/search_dispatch.h"  // kernel_vector_bytes, search7_dispatch, search16_dispatch
#include <algorithm>  // std::copy_n, std::max, std::max_element, std::min, std::transform
#include <cassert>
#include <cmath>  // std::floor, std::sqrt
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <functional>  // std::cref, std::ref
#include <iterator>  // std::distance, std::next
#include <limits>
#include <mutex>  // std::mutex, std::lock_guard
#include <thread>
#include <utility>  // std::move, std::swap
#include <vector>

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the state shared by the search threads of a query, local to
// run_threads(): the distribution of the database sequences (the plan
// of prepare_search()), the results where the hits are entered, the
// run where the 7-bit searches are counted, and the mutexes
struct SearchWork : SearchPlan
{
  SearchWork(SearchPlan plan, Database const & searched, Query const & searched_query,
             QueryResults & query_results, SearchRun & search_run) :
    SearchPlan(std::move(plan)), database(searched), query(searched_query),
    results(query_results), run(search_run) {}
  Database const & database;  // read by the threads
  Query const & query;  // searched by the threads
  QueryResults & results;
  SearchRun & run;
  std::mutex mutex;
  std::mutex count_mutex;  // for run.compute7 (swipe.cc)
};

// the database residues of a block of search7() and search16(): a
// symbol's row in their score profile is one vector per residue
constexpr std::size_t search_block_residues = 4;

auto search_init(Parameters const & parameters, SearchWork const & work,
                 search_data & data) -> void
{
  data.dbt = blastdb::make_reader(work.database);
  // the 7-bit and the 16-bit kernels share the profile buffer and the
  // query tables: 4 database residues x 16 bytes of lanes per row (32
  // bytes with AVX2)
  auto const kernel_bytes = work.kernel_bytes;
  auto const profile_row_bytes = search_block_residues * kernel_bytes;
  data.dprofile.resize(score_matrix_width * profile_row_bytes);
  long const hearraylen = query_tables_init(parameters, work.query, data,
                                            static_cast<std::ptrdiff_t>(profile_row_bytes),
                                            data.qtable);
  assert(hearraylen == longest_query_frame(parameters, work.query));

  //  fprintf(out, "hearray length = %ld\n", hearraylen);

  // at least one row: the kernels memset() the array, and an empty
  // Buffer has no storage (a null data(), for an empty query)
  data.hearray.resize(static_cast<std::size_t>(std::max(hearraylen, 1L)) *
                      hearray_row_bytes_of(kernel_bytes));

  auto listsize = static_cast<std::size_t>(work.maxchunksize);
  if ((parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::tblastx))
  {
    listsize *= frame_count;  // the database frames
  }

  data.start_list.resize(listsize);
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

auto search_done(search_data & data) -> void
{
  data.dbt = blastdb::Reader();
}

auto search_getwork(SearchWork & work, WorkChunk & chunk) -> bool
{
  bool status = false;
  auto const volcount = work.volseqs.size();
  
  std::lock_guard<std::mutex> const lock(work.mutex);
  if (work.volnext < volcount)
  {
    long const seqcount = work.volseqs[work.volnext];
    long const chunks = work.volchunks[work.volnext];
    long const chunksize = ((seqcount+chunks-1) / chunks);

    chunk.first = work.seqnext;
    chunk.last = work.seqnext + chunksize - 1;
    work.seqnext += chunksize;
    status = true;

    //    fprintf(out, "Processing sequences %d to %d (%d sequences) in volume %ld.\n", chunk.first, chunk.last, chunk.last - chunk.first + 1, volnext);

    work.volseqs[work.volnext] -= chunksize;
    work.volchunks[work.volnext]--;

    work.volnext = next_bin_with_chunks(make_view(work.volchunks).first(volcount), work.volnext);
  }
  return status;
}


// blastn: a hit of the reverse complement of the query is entered as
// a hit of the query on the reverse strand of the database sequence
auto reported_strands(SymbolType const symbol_type, HitStrands const & strands) -> HitStrands
{
  if ((symbol_type == SymbolType::blastn) && (strands.qstrand != 0))
  {
    return {0, 0, 1, 0};
  }
  return strands;
}

// the entries of the chunk to search: the sequences that pass the
// taxid and mask filters, with each strand and frame searched for
// tblastn and tblastx
auto list_entries(Parameters const & parameters, search_data & data) -> void
{
  data.start_count = 0;
  for(long seqno = data.seqs.first; seqno <= data.seqs.last; seqno++)
  {
    if (blastdb::check_inclusion(*data.dbt.headers, seqno))
    {
      if ((parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::tblastx))
      {
	for (long dstrand = data.dstrand1; dstrand <= data.dstrand2; dstrand++)
	{
	  for(long dframe = data.dframe1; dframe <= data.dframe2; dframe++)
	  {
	    data.start_list[data.start_count++] = pack_entry({seqno, {dstrand, dframe}});
	  }
	}
      }
      else
      {
	data.start_list[data.start_count++] = pack_entry({seqno, {0, 0}});
      }
    }
  }
}

// after a 7-bit or 16-bit search of in_list: the scores below the
// limit are hits, the others (that may have saturated) go to
// out_list, for the next stage
auto enter_or_pass(Parameters const & parameters, long const limit,
                   StrandFrame const query_where, SearchWork & work,
                   search_data & data) -> void
{
  long const qstrand = query_where.strand;
  long const qframe = query_where.frame;

  data.out_count = 0;

  for (std::size_t i = 0; i < data.in_count; i++)
  {
    long const seqnosf = data.in_list[i];
    long const score = data.scores[i];

    if (score < limit)
    {
      auto const entry = unpack_entry(seqnosf);

      hits_enter(work.results, entry.seqno, score,
                 reported_strands(parameters.symtype,
                                  {qstrand, qframe, entry.where.strand, entry.where.frame}));
    }
    else
    {
      data.out_list[data.out_count++] = seqnosf;
    }
  }
}

// the 63-bit search of in_list (exact scores), one sequence at a time
auto search_63(Parameters const & parameters, ScoreMatrices const & matrices,
               StrandFrame const query_where, long const qlen,
               SearchWork & work, search_data & data) -> void
{
  long const qstrand = query_where.strand;
  long const qframe = query_where.frame;

  for (auto const seqnosf : make_view(data.in_list).first(data.in_count))
  {
    auto const entry = unpack_entry(seqnosf);

    auto const sequence = blastdb::getsequence(*data.dbt.sequences, entry.seqno, entry.where, 0);
    auto const * dbegin = sequence.begin();
    auto const * dend = sequence.end();

    char const * q = nullptr;
    if (parameters.symtype == SymbolType::blastn)
    {
      q = work.query.nt[strand_index(qstrand)].seq;
    }
    else
    {
      q = work.query.aa[frame_index(qstrand, qframe)].seq;
    }

    long const score = fullsw(dbegin,
                        dend,
                        q, 
                        std::next(q, qlen),
                        buffer_as<long>(data.hearray),
                        matrices.score_63.data(),
                        parameters.gapopenextend,
                        parameters.gapextend);

    hits_enter(work.results, entry.seqno, score,
               reported_strands(parameters.symtype,
                                {qstrand, qframe, entry.where.strand, entry.where.frame}));
  }
}

auto search_chunk(Parameters const & parameters, ScoreMatrices const & matrices,
                  SearchWork & work, search_data & data) -> void
{
  // the 7-bit engine uses signed bytes: gap penalties are clamped to
  // 127 (KI-11). This is exact: 7-bit scores are in [0, 127], so a
  // penalty of 127 already takes any score down to zero. The 16-bit
  // and 63-bit engines, and the alignments, use the real penalties
  long const max_7 = std::numeric_limits<signed char>::max();
  auto const gapopenextend_7 = static_cast<BYTE>(std::min(parameters.gapopenextend, max_7));
  auto const gapextend_7 = static_cast<BYTE>(std::min(parameters.gapextend, max_7));

  //  fprintf(out, "Searching seqnos %ld to %ld\n", data.seqs.first, data.seqs.last);

  if (parameters.taxidfilename != nullptr)
  {
    blastdb::mapheaders(*data.dbt.headers, data.seqs.first, data.seqs.last);
  }

  list_entries(parameters, data);

  if (data.start_count == 0)
  {
    return;
  }

  long const s1 = entry_seqno(data.start_list[0]);
  long const s2 = entry_seqno(data.start_list[data.start_count-1]);
  
  // fprintf(out, "Mapping seqnos %ld to %ld\n", s1, s2);

  blastdb::mapsequences(*data.dbt.sequences, s1, s2);

  for (long qstrand = data.qstrand1; qstrand <= data.qstrand2; qstrand++)
  {
    for(long qframe = data.qframe1; qframe <= data.qframe2; qframe++)
    {
      data.out_count = data.start_count;
      std::copy_n(data.start_list.begin(), data.start_count, data.out_list.begin());
      
      BYTE ** qtable = data.qtable[frame_index(qstrand, qframe)].data();
      long const qlen = data.qlen[frame_index(qstrand, qframe)];
      
      /* 7-bit search */
	  
      std::swap(data.in_list, data.out_list);
      data.in_count = data.out_count;
	  
      if (data.in_count > 0)
      {
	{
	  std::lock_guard<std::mutex> const lock(work.count_mutex);
	  work.run.compute7 += static_cast<long>(data.in_count);
	}
	    
	// fprintf(out, "Searching seqnos %ld to %ld\n", data.in_list[0], data.in_list[data.in_count-1]);

	search7_dispatch({qtable, qlen, gapopenextend_7, gapextend_7},
			 matrices,
			 {data.dprofile.data(), data.hearray.data()},
			 *data.dbt.sequences,
			 {make_view(data.in_list).first(data.in_count),
			  make_span(data.scores).first(data.in_count), {}, {}},
			 work.kernel_bytes);

	enter_or_pass(parameters, matrices.limit_7, {qstrand, qframe}, work, data);
      }

      /* 16-bit search */
	  
      std::swap(data.in_list, data.out_list);
      data.in_count = data.out_count;
  
      if (data.in_count > 0)
      {
	  
	// the 16-bit penalties are only used when they fit (KI-13:
	// otherwise no 16-bit result is accepted)
	search16_dispatch({reinterpret_cast<WORD**>(qtable), qlen,
			   static_cast<WORD>(parameters.gapopenextend),
			   static_cast<WORD>(parameters.gapextend)},
			  matrices,
			  {buffer_as<WORD>(data.dprofile), buffer_as<WORD>(data.hearray)},
			  *data.dbt.sequences,
			  {make_view(data.in_list).first(data.in_count),
			   make_span(data.scores).first(data.in_count),
			   make_span(data.bestpos).first(data.in_count), {}},
			  work.kernel_bytes);
    
	enter_or_pass(parameters, matrices.limit_16, {qstrand, qframe}, work, data);
      }
      
      /* 63-bit search */

      std::swap(data.in_list, data.out_list);
      data.in_count = data.out_count;
  
      if (data.in_count > 0)
      {
    
	search_63(parameters, matrices, {qstrand, qframe}, qlen, work, data);
      }
  
    }
  }
}


auto worker(Parameters const & parameters, ScoreMatrices const & matrices,
            SearchWork & work) -> void
{
  struct search_data sd;
  search_init(parameters, work, sd);

  while (search_getwork(work, sd.seqs))
  {
    search_chunk(parameters, matrices, work, sd);
  }

  search_done(sd);
}

}  // anonymous namespace

auto calc_chunks(View<long> const volume_sequences,
		 long * volume_chunks,
		 Chunking const chunking) -> long
{
  long const par = chunking.threads;
  long const channels = chunking.channels;

  long volsused = 0;
  auto const volumes = volume_sequences.size();
  std::vector<long> chunksizes(volumes);
  long totalseqs = 0;
  long biggest_chunk_size = 0;
  std::size_t vv = 0;
  for(std::size_t v = 0; v < volumes; v++)
  {
    if (volume_sequences[v] != 0)
    {
      totalseqs += volume_sequences[v];
      volsused++;
      volume_chunks[v] = 1;
      chunksizes[v] = volume_sequences[v];
      if (chunksizes[v] > biggest_chunk_size)
      {
	biggest_chunk_size = chunksizes[v];
	vv = v;
      }
    }
    else
    {
      chunksizes[v] = 0;
      volume_chunks[v] = 0;
    }
  }

  long upper = channels;
  if (totalseqs >= 4 * channels * par)
  {
    upper *= static_cast<long>(floor(sqrt((1.0 * static_cast<double>(totalseqs)) / static_cast<double>(channels * par))));
  }

  long chunks = volsused;
  long const minchunks = totalseqs < par ? totalseqs : par;

  while((biggest_chunk_size > upper) || (chunks < minchunks))
  {
    // at least one volume here (biggest_chunk_size > 0, or chunks <
    // minchunks <= totalseqs)
    assert(vv < chunksizes.size());
    volume_chunks[vv]++;
    chunks++;
    chunksizes[vv] = (volume_sequences[vv] + volume_chunks[vv] - 1) / volume_chunks[vv];

    // the first of the largest chunks (sizes are never negative: when
    // they are all zero, the first volume)
    auto const biggest = std::max_element(chunksizes.begin(), chunksizes.end());
    vv = static_cast<std::size_t>(std::distance(chunksizes.begin(), biggest));
    biggest_chunk_size = *biggest;
  }
  
  return biggest_chunk_size;
}

auto longest_query_frame(Parameters const & parameters, Query const & query) -> long
{
  long longest = 0;
  if (parameters.symtype == SymbolType::blastn)
  {
    for (long s = 0; s < 2; s++)
    {
      if (searches_strand(parameters.querystrands, s))
      {
        longest = std::max(longest, query.nt[strand_index(s)].len);
      }
    }
  }
  else if ((parameters.symtype == SymbolType::blastp) || (parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::sound))
  {
    longest = query.aa[0].len;
  }
  else if ((parameters.symtype == SymbolType::blastx) || (parameters.symtype == SymbolType::tblastx))
  {
    for (long s = 0; s < 2; s++)
    {
      if (searches_strand(parameters.querystrands, s))
      {
        for (long f = 0; f < 3; f++)
        {
          longest = std::max(longest, query.aa[frame_index(s, f)].len);
        }
      }
    }
  }
  return longest;
}

// the query tables of the strands or frames searched: for each query
// residue, the row of the score profile (row_bytes apart) that
// the kernels read; also the query lengths (data.qlen). Returns the
// longest query length. Shared by search_init() and align_init(),
// whose profiles have rows of 64 and 16 bytes (128 and 32 with AVX2).
auto query_tables_init(Parameters const & parameters,
		       Query const & query,
		       search_data & data,
		       std::ptrdiff_t const row_bytes,
		       std::array<Buffer<BYTE *>, frame_count> & qtables) -> long
{
  auto * const dprofile = data.dprofile.data();
  auto const fill_table = [dprofile, row_bytes](Buffer<BYTE *> & qtable,
						 View<char> const residues) -> void
  {
    qtable.resize(residues.size());
    std::transform(residues.begin(), residues.end(), qtable.begin(),
		   [dprofile, row_bytes](char const residue) -> BYTE *
		   {
		     return std::next(dprofile, row_bytes * residue);
		   });
  };

  long hearraylen = 0;

  if (parameters.symtype == SymbolType::blastn)
  {
    for (long s = 0; s < 2; s++)
    {
      if (searches_strand(parameters.querystrands, s))
      {
	long const qlen = query.nt[strand_index(s)].len;
	data.qlen[frame_index(s, 0)] = qlen;
	fill_table(qtables[frame_index(s, 0)], query.nt[strand_index(s)].view());
	hearraylen = std::max(hearraylen, qlen);
      }
    }
  }
  else if ((parameters.symtype == SymbolType::blastp) || (parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::sound))
  {
    long const qlen = query.aa[0].len;
    data.qlen[0] = qlen;
    fill_table(qtables[0], query.aa[0].view());
    hearraylen = std::max(hearraylen, qlen);
  }
  else if ((parameters.symtype == SymbolType::blastx) || (parameters.symtype == SymbolType::tblastx))
  {
    for (long s = 0; s < 2; s++)
    {
      if (searches_strand(parameters.querystrands, s))
      {
	for(long f=0; f<3; f++)
	{
	  long const qlen = query.aa[frame_index(s, f)].len;
	  data.qlen[frame_index(s, f)] = qlen;
	  fill_table(qtables[frame_index(s, f)], query.aa[frame_index(s, f)].view());
	  hearraylen = std::max(hearraylen, qlen);
	}
      }
    }
  }
  

  return hearraylen;
}

auto prepare_search(Parameters const & parameters, DatabaseSummary const & summary,
                    Query const & query) -> SearchPlan
{
  SearchPlan plan;
  plan.kernel_bytes = kernel_vector_bytes(longest_query_frame(parameters, query), parameters.threads);
  plan.volnext = 0;
  plan.seqnext = 0;

  auto const volcount = summary.volume_seqcounts.size();
  plan.volseqs.resize(volcount);
  plan.volchunks.resize(volcount);
  for (std::size_t v = 0; v < volcount; v++)
  {
    plan.volseqs[v] = summary.volume_seqcounts[v];
  }

  plan.maxchunksize = calc_chunks(make_view(plan.volseqs),
                                  plan.volchunks.data(),
                                  {parameters.threads, static_cast<long>(plan.kernel_bytes / sizeof(BYTE))});

  plan.volnext = next_bin_with_chunks(make_view(plan.volchunks).first(volcount), plan.volnext);

  return plan;
}

auto run_threads(Parameters const & parameters, ScoreMatrices const & matrices,
                 Database const & database, Query const & query, SearchPlan plan,
                 QueryResults & results, SearchRun & run) -> void
{
  SearchWork work(std::move(plan), database, query, results, run);
  std::vector<std::thread> workers;
  workers.reserve(static_cast<std::size_t>(parameters.threads));
  for (long t = 0; t < parameters.threads; t++)
  {
    workers.emplace_back(worker, std::cref(parameters), std::cref(matrices), std::ref(work));
  }
  for (auto & worker_thread : workers)
  {
    worker_thread.join();
  }
}
