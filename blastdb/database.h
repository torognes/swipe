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

#ifndef SWIPE_BLASTDB_DATABASE_H
#define SWIPE_BLASTDB_DATABASE_H

#include "asnparse.h"  // HeaderLayout
#include "parameters.h"  // DumpMode, GiNumbers, Parameters
#include "strands.h"  // StrandFrame
#include "symbol_type.h"  // SymbolType
#include "view.h"  // View
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t
#include <cstdio>  // std::FILE
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>

// the description and the totals of the database, filled once by
// blastdb::open(), read-only afterwards (blastdb::summary())
struct DatabaseSummary
{
  std::string title;
  std::string time;
  long version = 0;
  std::int64_t seqcount = 0;  // all the sequences of the volumes
  std::int64_t symcount = 0;  // their residues
  // with an alias mask (MEMB_BIT): the sequences and residues of the
  // members; otherwise, seqcount and symcount
  std::int64_t masked_seqcount = 0;
  std::int64_t masked_symcount = 0;
  bool masked = false;  // an alias file selects members (MEMB_BIT)
  long longest = 0;  // the longest sequence (all the volumes)
  std::vector<long> volume_seqcounts;  // the sequences of each volume
};

namespace blastdb {

// what a thread needs to read the sequences of the database
// (blastdb/database.cc: its window over the sequence file, and the buffers of
// the sequences it decodes, one per channel of the kernels), owned by
// a SequenceReaderPtr
struct SequenceReader;

struct SequenceReaderDelete
{
  auto operator()(SequenceReader * reader) const noexcept -> void;
};

using SequenceReaderPtr = std::unique_ptr<SequenceReader, SequenceReaderDelete>;

// what a thread needs to read the headers of the database
// (blastdb/database.cc: its window over the header file, and its header
// parser), owned by a HeaderReaderPtr
struct HeaderReader;

struct HeaderReaderDelete
{
  auto operator()(HeaderReader * reader) const noexcept -> void;
};

using HeaderReaderPtr = std::unique_ptr<HeaderReader, HeaderReaderDelete>;

// a thread reading both
struct Reader
{
  SequenceReaderPtr sequences;
  HeaderReaderPtr headers;
};

}  // namespace blastdb

// the database (blastdb/database.cc: its volumes, files and filters), owned
// by a DatabasePtr from blastdb::open(); its files are closed by the
// deleter
struct Database;

struct DatabaseDelete
{
  auto operator()(Database * database) const noexcept -> void;
};

using DatabasePtr = std::unique_ptr<Database, DatabaseDelete>;

namespace blastdb {

auto open(Parameters const & parameters) -> DatabasePtr;
auto summary(Database const & database) -> DatabaseSummary const &;

auto make_sequence_reader(Database const & database) -> SequenceReaderPtr;
auto make_header_reader(Database const & database) -> HeaderReaderPtr;
auto make_reader(Database const & database) -> Reader;

auto parse_header(HeaderReader & t, View<char> header,
                  GiNumbers show_gis) -> std::vector<std::string>;

auto showheader(std::FILE * out, HeaderReader & t, View<char> header,
                HeaderLayout const & layout) -> void;

auto show_fasta(std::FILE * out, Reader & t, long seqno,
                StrandFrame where, DumpMode mode) -> void;

auto check_inclusion(HeaderReader & t, long seqno) -> bool;

auto mapsequences(SequenceReader & t, long firstseqno, long lastseqno) -> void;
auto mapheaders(HeaderReader & t, long firstseqno, long lastseqno) -> void;

}  // namespace blastdb

// frame value asking blastdb::getsequence() for the nucleotide
// sequence of a translated database (symtypes 3 and 4), without
// translation
constexpr long untranslated_frame = -1;

namespace blastdb {

// the residues of a sequence (GitHub #27: without the separator that
// follows it)
// precondition: the sequence is in the window of the reader (mapped by
// blastdb::mapsequences()); the view is valid until the next map of
// the reader, or until the next call for the same channel c
auto getsequence(SequenceReader & t, long seqno, StrandFrame where,
                 std::size_t c) -> View<char>;
// the length in nucleotides of a sequence of a nucleotide database
// (blastn, tblastn, tblastx), mapped by blastdb::mapsequences()
auto getsequence_ntlength(SequenceReader const & t, long seqno) -> long;
// the symbol type of the search the database was opened for (-p)
auto symtype_of(SequenceReader const & t) -> SymbolType;
// the header of a sequence, as stored: binary ASN.1 (a Blast-def-line-set)
// precondition: the header is in the window of the reader (mapped by
// blastdb::mapheaders()); the view is valid until the next map
auto getheader(HeaderReader const & t, long seqno) -> View<char>;

}  // namespace blastdb

#endif  // SWIPE_BLASTDB_DATABASE_H
