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

#include "swipe.h"  // time_info, swipe_name_and_version, gcups, SearchRun
#include "arch/cpu_features.h"  // cpu_features_check
#include "search_data.h"  // prepare_search, run_threads, align_threads
#include "print_view.h"  // as_c_string, fprint
#include "symbol_type.h"  // SymbolType
#include "blastdb/database.h"  // blastdb::summary, blastdb::make_reader, blastdb::open, blastdb::show_fasta, ...
#include "fatal.h"  // fatal
#include "hits.h"  // hits_init, hits_keep_best, hits_show, hits_show_begin, ...
#include "kernel_sizes.h"  // vector_bytes_avx2
#include "matrices.h"  // score_matrix_init, ScoreMatrices
#include "parameters.h"  // OutputFormat, Parameters, QueryStrands, args_init, ...
#include "query.h"  // Query, query_init, query_read
#include <cassert>
#include <chrono>  // std::chrono::steady_clock
#include <cstddef>  // size_t
#include <cstdio>  // std::FILE, std::fclose, std::ferror, std::fflush, fopen
#include <cstdlib>  // exit, posix_memalign
#include <ctime>  // std::gmtime, strftime, time
#include <string>  // std::string (fatal)
#include <utility>  // std::move


// the version number is read from the file VERSION by the Makefile
#ifndef SWIPE_VERSION
#error "SWIPE_VERSION is not defined: build swipe with make"
#endif

extern char const * const swipe_name_and_version = "SWIPE " SWIPE_VERSION;

/* Other variables */

[[noreturn]] auto fatal(char const * message) noexcept -> void
{
  if (message != nullptr)
  {
    fprintf(stderr, "%s\n", message);
  }
  exit(1);
}

[[noreturn]] auto fatal(std::string const & message) noexcept -> void
{
  fatal(message.c_str());
}

auto xmalloc(size_t size) -> void *
{
  size_t const alignment = vector_bytes_avx2;  // the SIMD buffers are Buffers
  void * t = nullptr;
  if (posix_memalign(&t, alignment, size) != 0)
  {
    t = nullptr;
  }

  if (t == nullptr)
  {
    fatal("Unable to allocate enough memory.");
  }

  return t;
}


namespace {

auto clock_start(time_info & timing) -> void
{
  static_cast<void>(time(& timing.t1));  /* time(2)   */
  timing.clock1 = std::chrono::steady_clock::now();
}

auto clock_stop(std::FILE * const out, Parameters const & parameters,
                DatabaseSummary const & summary, Query const & query,
                time_info & timing) -> void
{
  constexpr char const * timeformat = "%a, %e %b %Y %T UTC";

  timing.clock2 = std::chrono::steady_clock::now();
  static_cast<void>(time(& timing.t2));

  // std::gmtime() (C++11) replaces gmtime_r() (POSIX): its result is
  // a static object, overwritten by the next call, so each date is
  // formatted before the next call; called by the main thread only
  // C++20 refactoring: replace with std::chrono::year_month_day and
  // std::chrono::hh_mm_ss (no static object)

  // strftime() returns 0 when the buffer is too small (its contents
  // are then undefined): the buffers hold the longest date
  auto const * const start_tm = std::gmtime(&timing.t1);
  assert(start_tm != nullptr);
  auto const start_length = strftime(timing.starttime.data(), timing.starttime.size(), timeformat, start_tm);
  assert(start_length != 0);
  static_cast<void>(start_length);
  
  auto const * const end_tm = std::gmtime(&timing.t2);
  assert(end_tm != nullptr);
  auto const end_length = strftime(timing.endtime.data(), timing.endtime.size(), timeformat, end_tm);
  assert(end_length != 0);
  static_cast<void>(end_length);

  timing.elapsed = std::chrono::duration<double>(timing.clock2 - timing.clock1).count();
  
  double speed = (static_cast<double>(summary.masked_symcount));

  if ((parameters.symtype == SymbolType::blastn) || (parameters.symtype == SymbolType::blastx))
  {
    speed *= static_cast<double>(query.nt[0].len);
    if (parameters.querystrands == QueryStrands::both)
    {
      speed *= 2;
    }
  }
  else if ((parameters.symtype == SymbolType::blastp) || (parameters.symtype == SymbolType::sound))
  {
    /* sound queries are stored as amino acid queries (KI-33) */
    speed *= static_cast<double>(query.aa[0].len);
  }
  else if (parameters.symtype == SymbolType::tblastn)
  {
    speed *= 2;
    speed *= static_cast<double>(query.aa[0].len);
  }
  else if (parameters.symtype == SymbolType::tblastx)
  {
    speed *= 2;
    speed *= static_cast<double>(query.nt[0].len);
    if (parameters.querystrands == QueryStrands::both)
    {
      speed *= 2;
    }
  }
  /* the speed is unknown when no time elapsed (KI-33) */
  timing.speed = (timing.elapsed > 0.0) ? speed / timing.elapsed : 0.0;
  
  if (parameters.view == OutputFormat::plain)
  {
    fprint(out, "Search started:    ");
    fprint(out, as_c_string(timing.starttime.data()));
    fprint(out, '\n');
    fprint(out, "Search completed:  ");
    fprint(out, as_c_string(timing.endtime.data()));
    fprint(out, '\n');
    fprintf(out, "Elapsed:           %.2fs\n", timing.elapsed);
    if (timing.elapsed > 0.0)
    {
      fprintf(out, "Speed:             %.3f GCUPS\n", gcups(timing.speed));
    }
    else
    {
      fprint(out, "Speed:             n/a\n");
    }
    fprint(out, '\n');
  }
}



auto work(std::FILE * const out, Parameters const & parameters,
          ScoreMatrices const & matrices, Database const & database,
          Query const & query, long const queryno) -> void
{
  auto const & summary = blastdb::summary(database);
  args_show(out, parameters, summary, query);
  auto const results = hits_init(out, parameters, summary, query);

  // value-initialized (as the former global): time_info has no
  // default member initializers
  auto run = SearchRun();
  run.queryno = queryno;

  // totalhits (-m 99 <totalCount>) starts from zero in the new hit
  // list of each query (hits_init(), KI-47)

  auto search_plan = prepare_search(parameters, summary, query);

  if (parameters.view==OutputFormat::plain)
  {
    fprint(out, "Searching...");
    static_cast<void>(fflush(out));  // a write error is reported at the end (main())
  }

  clock_start(run.ti);
  
  run_threads(parameters, matrices, database, query, std::move(search_plan), *results, run);
 
  if (parameters.view == OutputFormat::plain)
  {
    fprint(out, "...............................................done\n\n");
  }
 
  clock_stop(out, parameters, summary, query, run.ti);

  hits_keep_best(parameters, *results);

  //  if (view == 0)
  //    clock_start(&ti);

  align_threads(parameters, matrices, database, query, *results);
  
  //  if (view == 0)
  //    clock_stop(&ti);

  hits_show(out, parameters, matrices.score_63, database, *results, run);
}

// the output of swipe: stdout, or the file of -o (opened by the
// constructor); the printers take its stream as a parameter, and
// close() reports the write errors
class OutputFile
{
public:
  explicit OutputFile(char const * const filename)
  {
    if (filename != nullptr)
    {
      auto * f = fopen(filename, "w");
      if (f == nullptr)
      {
        fatal("Unable to open output file for writing.");
      }
      stream_ = f;
      is_file_ = true;
    }
  }
  OutputFile(OutputFile const &) = delete;
  OutputFile(OutputFile &&) = delete;
  auto operator=(OutputFile const &) -> OutputFile & = delete;
  auto operator=(OutputFile &&) -> OutputFile & = delete;
  // a file not closed by close() (a return before it) is closed here,
  // without its errors
  ~OutputFile()
  {
    if (is_file_)
    {
      static_cast<void>(std::fclose(stream_));
    }
  }

  auto stream() const noexcept -> std::FILE *
  {
    return stream_;
  }

  auto close() -> void
  {
    /* A write error (full disk, quota, broken pipe) is often deferred by
       stdio until the buffer is flushed, so check fflush and the error
       flag before closing; fclose also flushes and can report the same
       error (as vsearch's CheckedCloseOutputHandle) */
    if ((std::fflush(stream_) != 0) or (std::ferror(stream_) != 0))
    {
      fatal("Unable to write to output file (disk full, quota exceeded, or broken pipe?)");
    }
    if (is_file_)
    {
      is_file_ = false;
      if (std::fclose(stream_) != 0)
      {
        fatal("Unable to close output file (disk full or quota exceeded?)");
      }
    }
  }

private:
  std::FILE * stream_ = stdout;  // default output: stdout (--out FILE)
  bool is_file_ = false;
};

}  // anonymous namespace

auto main(int argc, char**argv) -> int
{

  cpu_features_check();

  auto const parameters = args_init(argc, argv);

  /* the output file is opened (and truncated) only once all the
     options are checked (KI-8) */
  OutputFile output(parameters.outfile);
  auto * const out = output.stream();

  // the database of the search (one per run)
  auto const database = blastdb::open(parameters);
  

  if(parameters.dump != DumpMode::none)
  {
    auto t = blastdb::make_reader(*database);
    long const seqcount = blastdb::summary(*database).seqcount;
    for (long i = 0; i < seqcount; i++)
    {
      blastdb::show_fasta(out, t, i, {0, 0}, parameters.dump);
    }
  }
  else
  {
    auto const matrices = score_matrix_init(parameters);

    long queryno = 0;  // the number of the query, from 0
    
    auto const reader = query_init(parameters.queryname, parameters.symtype,
                                   parameters.querystrands, parameters.query_gencode);
    
    {
      hits_show_begin(out, parameters.view);
    }
    
    // value-initialized: no sequence, null pointers, zero lengths
    auto query = Query();

    while (query_read(*reader, query))
    {
      
      work(out, parameters, matrices, *database, query, queryno);
      
      queryno++;
    }
    
    {
      hits_show_end(out, parameters, queryno);
    }
  }

  output.close();
}
