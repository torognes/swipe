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

#ifndef SWIPE_QUERY_H
#define SWIPE_QUERY_H

#include "fatal_allocator.h"  // Buffer
#include "parameters.h"  // QueryStrands
#include "strands.h"  // frame_count, strand_count
#include "symbol_type.h"  // SymbolType
#include "view.h"  // View
#include <array>
#include <cassert>
#include <cstdio>  // std::FILE
#include <memory>  // std::unique_ptr
#include <string>

struct sequence
{
  char * seq;  // storage.data(), or nullptr
  long len;
  Buffer<char> storage;  // owns seq

  // the residues, as a read-only view
  auto view() const -> View<char>
  {
    assert(len >= 0);
    return View<char>(seq, static_cast<std::size_t>(len));
  }
};

// a query: its sequence (nucleotides: 2 strands; amino acids, or
// the 6 frames of a translated query), read by query_read()
struct Query
{
  std::array<struct sequence, strand_count> nt; /* 2 strands */
  std::array<struct sequence, frame_count> aa; /* 6 frames */
  std::string description;
  SymbolType symtype;
  char const * sym;
};

//extern char * qseq;
//extern long qlen;

// the query file and the settings of its queries (query.cc), owned
// by a QueryReaderPtr from query_init(); the deleter closes the file
struct QueryReader;

struct QueryReaderDelete
{
  auto operator()(QueryReader * reader) const noexcept -> void;
};

using QueryReaderPtr = std::unique_ptr<QueryReader, QueryReaderDelete>;

auto query_init(char const * query_filename, SymbolType symbol_type, QueryStrands strands,
                long query_gencode) -> QueryReaderPtr;
auto query_read(QueryReader & reader, Query & query) -> bool;
auto query_show(std::FILE * out, Query const & query) -> void;

#endif  // SWIPE_QUERY_H
