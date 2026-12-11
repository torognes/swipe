/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2013 Torbjorn Rognes, University of Oslo,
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

#include "swipe.h"
#include "print_view.h"  // as_c_string, fprint
#include "os_byteswap.h"  // bswap_32, bswap_64
#include <algorithm>  // std::all_of, std::fill, std::find, std::max, std::min
#include <array>
#include <cassert>
#include <cctype>  // std::isdigit, std::isspace
#include <cerrno>  // errno, ERANGE
#include <climits>  // CHAR_BIT
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstdint>  // std::int64_t, std::uint64_t
#include <cstdlib>  // std::strtoll, std::strtoul
#include <cstring>  // std::memcpy, std::strspn
#include <iterator>  // std::distance, std::next
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>
#include <fcntl.h>  // open, O_RDONLY (POSIX)
#include <sys/mman.h>  // mmap, munmap, MAP_FAILED, MAP_SHARED, PROT_READ (POSIX)
#include <unistd.h>  // close, getpagesize, lseek (POSIX)

/* http://selab.janelia.org/people/farrarm/blastdbfmtv4/blastdbfmt.html */

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the four nucleotides of a packed byte (2 bits each, first in the high
// bits), as four 4-bit codes in the bytes of an unsigned int
auto make_decompress_nt() -> std::array<unsigned int, byte_values>
{
  std::array<unsigned int, byte_values> table {{}};
  for(std::size_t b=0; b<table.size(); b++)
  {
    unsigned int unpacked = 0;
    for (long i = 0; i < 4; i++)
    {
      (reinterpret_cast<unsigned char *>(&unpacked))[i] = static_cast<unsigned char>(1 << ((b >> ((3 - (i & 3)) << 1)) & 3));
    }
    table[b] = unpacked;
  }
  return table;
}

std::array<unsigned int, byte_values> const decompress_nt = make_decompress_nt();

struct al_info
{
  std::string title;
  std::vector<std::string> dblist;
  std::vector<std::string> oidlist;
  long memb_bit = 0;
  std::int64_t length = 0;  // residues (LENGTH)
  long maxoid = 0;
  long nseq = 0;
};
using al_info_t = al_info;

namespace {

// a read-only memory mapping of (a region of) a file, unmapped by
// reset() or by the destructor
class MemoryMap
{
public:
  MemoryMap() = default;
  MemoryMap(MemoryMap const &) = delete;
  MemoryMap(MemoryMap &&) = delete;
  auto operator=(MemoryMap const &) -> MemoryMap & = delete;
  auto operator=(MemoryMap &&) -> MemoryMap & = delete;
  ~MemoryMap()
  {
    reset();
  }

  // maps length bytes of the file fd from offset (a multiple of the
  // page size); false when mmap() fails (the previous map is released)
  auto map(int const fd, long const offset, long const length) -> bool
  {
    reset();
    void * const address = mmap(nullptr, static_cast<std::size_t>(length),
                                PROT_READ, MAP_SHARED, fd, offset);
    if (address == MAP_FAILED)
    {
      return false;
    }
    address_ = static_cast<char *>(address);
    length_ = length;
    return true;
  }

  auto reset() noexcept -> void
  {
    if (address_ != nullptr)
    {
      munmap(address_, static_cast<std::size_t>(length_));
      address_ = nullptr;
      length_ = 0;
    }
  }

  auto data() const noexcept -> char *
  {
    return address_;
  }

  auto size() const noexcept -> long
  {
    return length_;
  }

private:
  char * address_ = nullptr;
  long length_ = 0;
};

// a file opened read-only, closed by reset() or by the destructor
class ReadOnlyFile
{
public:
  ReadOnlyFile() = default;
  ReadOnlyFile(ReadOnlyFile const &) = delete;
  ReadOnlyFile(ReadOnlyFile &&) = delete;
  auto operator=(ReadOnlyFile const &) -> ReadOnlyFile & = delete;
  auto operator=(ReadOnlyFile &&) -> ReadOnlyFile & = delete;
  ~ReadOnlyFile()
  {
    reset();
  }

  // false when open() fails (the previous file is closed)
  auto open(std::string const & name) -> bool
  {
    reset();
    descriptor_ = ::open(name.c_str(), O_RDONLY);
    return descriptor_ >= 0;
  }

  auto reset() noexcept -> void
  {
    if (descriptor_ >= 0)
    {
      static_cast<void>(::close(descriptor_));  // a file read only
      descriptor_ = -1;
    }
  }

  auto descriptor() const noexcept -> int
  {
    return descriptor_;
  }

  // the length of the file, in bytes
  auto size() const -> long
  {
    return lseek(descriptor_, 0, SEEK_END);
  }

private:
  int descriptor_ = -1;
};

}  // anonymous namespace

// the two files of a volume that a thread maps windows of
enum struct MappedFile : unsigned char { sequences, headers };

// a volume of the database: its index, sequence and header files, and
// the membership mask of a masked (alias) database
class Volume
{
public:
  // the files of the volume basename (index mapped, checked: KI-23)
  auto open(SymbolType symbol_type, char const * basename) -> void;
  // the mask of an alias database: its file (with its path) and numbers
  auto set_mask(al_info_t const & alias, std::string const & mskfile) -> void;
  auto open_mask() -> void;
  // is the sequence s of the volume in the mask?
  auto is_member(long s) const -> bool;
  auto reset() -> void;
  auto close() -> void;
  // the offset in its file of the entry of sequence s (s = seqcount:
  // the end of the last entry)
  auto entry_start(MappedFile file, long s) const -> long
  {
    return offset_entry((file == MappedFile::sequences) ? offset_xsq : offset_xhr, s);
  }
  // the offset in the sequence file of the ambiguity table of sequence
  // s (nucleotides: the end of its packed nucleotides)
  auto ambiguity_start(long const s) const -> long
  {
    return offset_entry(offset_amb, s);
  }
  // the sequence or header file, open
  auto descriptor(MappedFile const file) const -> int
  {
    return (file == MappedFile::sequences) ? fd_xsq.descriptor() : fd_xhr.descriptor();
  }
  // the name of the sequence file (error messages)
  auto sequence_file_name() const -> std::string const &
  {
    return name_xsq;
  }

  // the index header: the format version, title and date of the
  // volume, its sequences and residues, its longest sequence
  auto version() const -> long { return version_; }
  auto title() const -> std::string const & { return title_; }
  auto time() const -> std::string const & { return time_; }
  auto seqcount() const -> long { return seqcount_; }
  auto symcount() const -> std::int64_t { return symcount_; }
  auto longest() const -> long { return longest_; }
  // the members of the mask (alias database): sequences, residues
  auto masked_nseq() const -> long { return masked_nseq_; }
  auto masked_length() const -> std::int64_t { return masked_length_; }

private:
  // the underlying unmasked volume

  long version_ = 0;
  std::string title_;
  std::string time_;

  long seqcount_ = 0;
  long longest_ = 0;
  std::int64_t symcount_ = 0;

  // the masked volume - for masked files (swissprot, pdbaa, pdbnt)
  std::int64_t masked_length_ = 0;
  long masked_nseq_ = 0;

  // an entry of an offset table of the index file (at byte table of the
  // file: seqcount + 1 big-endian 32-bit offsets)
  auto offset_entry(long table, long index) const -> long;
  // open() in steps: the three files (the index mapped), the index
  // header, the offset tables (checked: KI-23)
  auto open_files(SymbolType symbol_type, char const * basename) -> void;
  auto read_index_header() -> void;
  auto check_offset_tables(SymbolType symbol_type) const -> void;
  // fatal error unless the index file holds size bytes from position
  auto check_index_room(char const * position, long size) const -> void;

  long masked_maxoid = 0;
  long masked_memb_bit = 0;
  std::string masked_mskfile;

  //

  long offset_xhr = 0;
  long offset_xsq = 0;
  long offset_amb = 0;

  ReadOnlyFile fd_xin; // entire mapped
  ReadOnlyFile fd_xsq; // partially mapped
  ReadOnlyFile fd_xhr; // open for normal read
  ReadOnlyFile fd_msk; // mapped

  long len_xsq = 0;
  long len_xhr = 0;
  std::string name_xsq;  // for the error messages of blastdb::getsequence()
  std::string name_xin;  // for the error messages of open()
  std::string name_xhr;

  MemoryMap xin_map; // mapped address of xin file
  MemoryMap msk_map;

};

constexpr long MAXVOLUMES = 256;

// the volumes of the database, in the order of their sequences
class VolumeTable
{
public:
  // a new volume, reset; fatal beyond MAXVOLUMES volumes
  auto add() -> Volume &
  {
    if (count_ >= MAXVOLUMES)
    {
      fatal("Too many database volumes.");
    }
    auto & volume = at(count_);
    volume.reset();
    ++count_;
    return volume;
  }

  auto at(long const vol) -> Volume &
  {
    assert((vol >= 0) and (vol < MAXVOLUMES));
    return volumes_[static_cast<std::size_t>(vol)];
  }

  auto size() const noexcept -> long
  {
    return count_;
  }

  // the volumes added (count_ of them), for range-for loops
  auto begin() -> Volume *
  {
    return volumes_.data();
  }

  auto end() -> Volume *
  {
    return std::next(volumes_.data(), count_);
  }

  auto begin() const -> Volume const *
  {
    return volumes_.data();
  }

  auto end() const -> Volume const *
  {
    return std::next(volumes_.data(), count_);
  }

  // the volume of the database sequence seqno (a linear search), and s,
  // the number of the sequence in the volume
  auto find(long const seqno, long & s) const -> Volume const &
  {
    s = seqno;
    for (auto const & volume : *this)
    {
      if (s < volume.seqcount())
      {
        return volume;
      }
      s -= volume.seqcount();
    }
    s = 0;
    fatal("Cant find database volume.");
  }

  auto close() -> void
  {
    for (auto & volume : *this)
    {
      volume.close();
    }
    count_ = 0;
  }

private:
  std::array<Volume, MAXVOLUMES> volumes_;
  long count_ = 0;
};

}  // anonymous namespace


// the database: its volumes and their totals, the taxid filter
struct Database
{
  VolumeTable volumes;

  std::string path;  // directory of the database, with its final /

  SymbolType symtype = static_cast<SymbolType>(-1);  // not set yet: blastdb::open() sets it

  DatabaseSummary summary;  // filled by blastdb::open()

  long memb_bit = 0;

  TaxidFilter taxids;  // -x

  TaxidInfo show_taxid = TaxidInfo::hidden;  // -H: taxids and memberships in the deflines

  // the codon translation table of the genetic code of the database
  // (-D), for tblastn and tblastx
  std::array<char, translation_table_size> translation {{}};
};

namespace {

// a window over a sequence or header file of a volume: the entries of
// the database sequences first to last, mapped by map()
class FileWindow
{
public:
  // map the window of a sequence or header file that holds the
  // sequences firstseqno to lastseqno (in one volume)
  auto map(Database const & database, MappedFile file,
           long firstseqno, long lastseqno) -> void;

  // true when the window holds the entry of the database sequence
  auto holds(long const seqno) const -> bool
  {
    return (seqno >= first_) and (seqno <= last_);
  }

  // the bytes begin to end (offsets in the file) of the window
  auto bytes(long const begin, long const end) const -> View<char>
  {
    assert(begin >= offset_);
    assert(begin <= end);
    assert(end <= offset_ + region_.size());
    return View<char>{std::next(region_.data(), begin - offset_),
                      static_cast<std::size_t>(end - begin)};
  }

private:
  MemoryMap region_; // address in mem of mapped region (multiple of pagesize)
  long offset_ = 0;  // offset in file of the mapped region
  // the database sequences whose entries the region holds (none
  // before the first map: last < first)
  long first_ = 0;
  long last_ = -1;
};

}  // anonymous namespace

struct blastdb::SequenceReader
{
  explicit SequenceReader(Database const & owner) : database(owner) {}

  Database const & database;  // the database read by the thread
  // the window over the sequence file: a cache, remapped by
  // blastdb::mapsequences()
  FileWindow map_seq;
  // per channel (c) of blastdb::getsequence(): the decompressed
  // nucleotide sequence, and its reverse complement or translation
  std::array<Buffer<char>, max_channels> ntbuffer;
  std::array<Buffer<char>, max_channels> xxbuffer;
};

struct blastdb::HeaderReader
{
  explicit HeaderReader(Database const & owner) : database(owner) {}

  Database const & database;  // the database read by the thread
  // the window over the header file: a cache, remapped by
  // blastdb::mapheaders()
  FileWindow map_hdr;
  Parser parser;
};

namespace {

auto db_print_seq_map(View<char> const sequence, char const * map) -> void
{
  constexpr std::size_t linelength = 80;
  auto remaining = sequence;
  while (not remaining.empty())
  {
    auto const line = remaining.first(std::min(linelength, remaining.size()));
    for (auto const symbol : line)
    {
      fprint(out, map[static_cast<int>(symbol)]);
    }
    fprint(out, '\n');
    remaining = remaining.drop(line.size());
  }
}

}  // anonymous namespace

auto blastdb::make_sequence_reader(Database const & database) -> SequenceReaderPtr
{
  return SequenceReaderPtr(new SequenceReader(database));
}

auto blastdb::make_header_reader(Database const & database) -> HeaderReaderPtr
{
  HeaderReaderPtr reader(new HeaderReader(database));
  reader->parser = parser_create(database.show_taxid);
  return reader;
}

auto blastdb::make_reader(Database const & database) -> Reader
{
  return Reader {make_sequence_reader(database), make_header_reader(database)};
}

auto blastdb::SequenceReaderDelete::operator()(SequenceReader * const reader) const noexcept -> void
{
  delete reader;
}

auto blastdb::HeaderReaderDelete::operator()(HeaderReader * const reader) const noexcept -> void
{
  delete reader;  // and its parser
}

namespace {

auto Volume::reset() -> void
{
  version_ = 0;
  title_.clear();
  time_.clear();

  seqcount_ = 0;
  longest_ = 0;
  symcount_ = 0;
  
  masked_length_ = 0;
  masked_nseq_ = 0;
  masked_maxoid = 0;
  masked_memb_bit = 0;
  masked_mskfile.clear();

  offset_xhr = 0;
  offset_xsq = 0;
  offset_amb = 0;

  fd_xin.reset();
  fd_xsq.reset();
  fd_xhr.reset();
  fd_msk.reset();

  len_xsq = 0;
  len_xhr = 0;
  name_xsq.clear();
  name_xin.clear();
  name_xhr.clear();
  
  xin_map.reset();
  msk_map.reset();
}


// the names of a DBLIST or OIDLIST line: words separated by white
// space or double quotes
auto getnames(char const * line) -> std::vector<std::string>
{
  char const * const ws = " \t\r\n\"";
  std::vector<std::string> names;

  char const * p = line;
  while (true)
  {
    auto const wslen = strspn(p, ws);
    auto const namelen = strcspn(std::next(p, static_cast<std::ptrdiff_t>(wslen)), ws);
    if (namelen == 0)
    {
      break;
    }
    names.emplace_back(std::next(p, static_cast<std::ptrdiff_t>(wslen)), namelen);
    p = std::next(p, static_cast<std::ptrdiff_t>(wslen + namelen));
  }

  return names;
}






// true when the alias file line starts with the keyword (a string
// literal, its length known at compile time); rest is then the text
// after it
template <std::size_t Size>
auto keyword(char const * line, char const (&word)[Size], char const * & rest) -> bool
{
  constexpr std::size_t length = Size - 1;  // without the terminating NUL
  if (std::strncmp(line, word, length) != 0)
  {
    return false;
  }
  rest = std::next(line, static_cast<std::ptrdiff_t>(length));
  return true;
}

// the value of a numeric line of an alias file (LENGTH, NSEQ, MAXOID,
// MEMB_BIT): a non-negative number, then only white space (KI-43)
auto alias_number(char const * text, char const * key) -> std::int64_t
{
  errno = 0;
  char * end = nullptr;
  long long const value = std::strtoll(text, & end, decimal_base);
  if ((end == text) or (errno == ERANGE) or (value < 0) or
      (end[std::strspn(end, " \t\r\n")] != '\0'))
  {
    fatal(std::string("Illegal ") + key + " value in database alias file.");
  }
  return value;
}

auto db_read_alias(SymbolType symbol_type, char const * basename) -> std::unique_ptr<al_info_t>
{
  // open an alias file and read contents

  auto const filename = std::string(basename) + (((symbol_type==SymbolType::blastp)||(symbol_type==SymbolType::blastx)||(symbol_type==SymbolType::sound)) ? ".pal" : ".nal");
  
  auto * db_file_xal = fopen(filename.c_str(), "r");

  if (db_file_xal == nullptr)
  {
    return nullptr; // no alias file
  }

  // al file exists

  std::unique_ptr<al_info_t> al_info(new al_info_t());
  auto title_found = false;

  constexpr int line_size = 10000;  // longer lines: read in pieces
  std::array<char, line_size> buffer {{}};
  auto * const line = buffer.data();
  while (fgets(line, line_size, db_file_xal) != nullptr)
  {
    char const * rest = nullptr;
    if (keyword(line, "TITLE ", rest))
    {
      auto const * const title = std::next(rest, static_cast<std::ptrdiff_t>(strspn(rest, " \t")));
      al_info->title.assign(title, strcspn(title, "\r\n"));
      title_found = true;
    }
    else if (keyword(line, "DBLIST", rest))
    {
      al_info->dblist = getnames(rest);
    }
    else if (keyword(line, "OIDLIST", rest))
    {
      al_info->oidlist = getnames(rest);
    }
    else if (keyword(line, "GILIST", rest))
    {
      // not implemented
      fatal("GILIST in database alias files not implemented.");
    }
    else if (keyword(line, "TAXIDLIST", rest))
    {
      // written by blastdb_aliastool -taxidlist: not implemented, and
      // ignoring it would search the whole database (KI-39)
      fatal("TAXIDLIST in database alias files not implemented.");
    }
    else if (keyword(line, "SEQIDLIST", rest))
    {
      // written by blastdb_aliastool -seqidlist: not implemented (KI-39)
      fatal("SEQIDLIST in database alias files not implemented.");
    }
    else if (keyword(line, "LENGTH ", rest))
    {
      al_info->length = alias_number(rest, "LENGTH");
    }
    else if (keyword(line, "NSEQ ", rest))
    {
      al_info->nseq = alias_number(rest, "NSEQ");
    }
    else if (keyword(line, "MAXOID ", rest))
    {
      al_info->maxoid = alias_number(rest, "MAXOID");
    }
    else if (keyword(line, "MEMB_BIT ", rest))
    {
      al_info->memb_bit = alias_number(rest, "MEMB_BIT");
    }
  }

  if (not title_found)
  {
    al_info->title = basename;
  }

  static_cast<void>(fclose(db_file_xal));  // an input file


  return al_info;
}


// the fields of an index file: big-endian 32-bit numbers, a 64-bit
// residue count, padding to 4 bytes after the date
constexpr long uint32_bytes = sizeof(std::uint32_t);
constexpr long uint64_bytes = sizeof(std::uint64_t);
constexpr long field_alignment = 4;

// the padding bytes that follow a field ending at offset, up to the
// next multiple of alignment
constexpr auto padding_after(long const offset, long const alignment) -> long
{
  return (alignment - (offset % alignment)) % alignment;
}
static_assert(padding_after(field_alignment, field_alignment) == 0, "aligned already");
static_assert(padding_after(field_alignment + 1, field_alignment) == field_alignment - 1,
              "up to the next multiple");

// the BLAST database versions read by swipe
constexpr long db_version_4 = 4;
constexpr long db_version_5 = 5;

// numbers stored in the database files, read at any alignment: a cast
// to an integer pointer is undefined behaviour when the address is not
// aligned (reported by UBSan), memcpy is not
auto load_uint32_be(char const * const address) -> UINT32
{
  UINT32 value = 0;
  std::memcpy(&value, address, sizeof(value));
  return bswap_32(value);
}

auto load_uint64_be(char const * const address) -> std::uint64_t
{
  std::uint64_t value = 0;
  std::memcpy(&value, address, sizeof(value));
  return bswap_64(value);
}

// the residue count of the index file is not byte-swapped (read in the
// byte order of the host, as before)
auto load_uint64_host(char const * const address) -> std::uint64_t
{
  std::uint64_t value = 0;
  std::memcpy(&value, address, sizeof(value));
  return value;
}

// a decoded nucleotide buffer larger than this (in bytes) is released
// after use
constexpr std::size_t large_buffer_size = 1000000;

}  // anonymous namespace

auto Volume::offset_entry(long const table, long const index) const -> long
{
  return load_uint32_be(std::next(xin_map.data(), table + (uint32_bytes * index)));
}


auto Volume::open(SymbolType symbol_type, char const * basename) -> void
{
  reset();
  open_files(symbol_type, basename);
  read_index_header();
  check_offset_tables(symbol_type);
}

auto Volume::open_files(SymbolType const symbol_type, char const * const basename) -> void
{
  std::string name_pin(basename);
  std::string name_phr(basename);
  std::string name_psq(basename);

  if ((symbol_type==SymbolType::blastp)||(symbol_type==SymbolType::blastx)||(symbol_type==SymbolType::sound))
    {
      name_pin += ".pin";
      name_phr += ".phr";
      name_psq += ".psq";
    }
  else
    {
      name_pin += ".nin";
      name_phr += ".nhr";
      name_psq += ".nsq";
    }

  if (not fd_xin.open(name_pin))
  {
    fatal(std::string("Unable to open file ") + name_pin + ".");
  }

  long const len_xin = fd_xin.size();

  if (not xin_map.map(fd_xin.descriptor(), 0, len_xin))
  {
    fatal(std::string("Unable to map file ") + name_pin + " in memory. It may be empty or too large.");
  }

  if (not fd_xhr.open(name_phr))
  {
    fatal(std::string("Unable to open file ") + name_phr + ".");
  }

  len_xhr = fd_xhr.size();


  if (not fd_xsq.open(name_psq))
  {
    fatal(std::string("Unable to open file ") + name_psq + ".");
  }

  len_xsq = fd_xsq.size();
  name_xsq = name_psq;
  name_xin = name_pin;
  name_xhr = name_phr;
}

/* the index file must hold its header and its offset tables, and
   the offsets must stay within the header and sequence files: a
   truncated or corrupted file was read beyond its end (KI-23) */
auto Volume::check_index_room(char const * const position, long const size) const -> void
{
  auto const * const xin_end = std::next(xin_map.data(), xin_map.size());
  if ((size < 0) or (std::distance(position, xin_end) < size))
  {
    fatal(std::string("Database index file ") + name_xin + " is truncated or corrupted.");
  }
}

auto Volume::read_index_header() -> void
{
  auto const * const xin_begin = xin_map.data();
  auto const * p = xin_begin;
  // the next 32-bit field, the cursor moved past it
  auto const next_uint32 = [&p]() -> UINT32
  {
    auto const value = load_uint32_be(p);
    p = std::next(p, uint32_bytes);
    return value;
  };

  check_index_room(p, 3 * uint32_bytes);  // version, symbol type, title length
  version_ = next_uint32();
  
  // BLAST database versions 4 and 5 have the same files, except for
  // two fields of the index header of version 5: a volume number
  // after the symbol type, and the name of an LMDB file (accession
  // lookup, not needed by swipe) after the title
  if ((version_ != db_version_4) and (version_ != db_version_5))
  {
    fatal("Illegal database version (must be 4 or 5).");
  }

  static_cast<void>(next_uint32());  // sequence type (0: nucleotide, 1: protein)
  if (version_ == db_version_5)
  {
    check_index_room(p, 2 * uint32_bytes);  // volume number, title length
    static_cast<void>(next_uint32());  // volume number
  }
  long const titlelen = next_uint32();
  check_index_room(p, titlelen + uint32_bytes);
  // up to the first NUL, as strncpy() did
  title_.assign(p, std::find(p, std::next(p, titlelen), '\0'));
  p = std::next(p, titlelen);
  if (version_ == db_version_5)
  {
    long const lmdb_name_length = next_uint32();
    check_index_room(p, lmdb_name_length + uint32_bytes);
    p = std::next(p, lmdb_name_length);  // LMDB file name
  }
  unsigned const datelen = next_uint32();
  check_index_room(p, datelen);
  time_.assign(p, std::find(p, std::next(p, datelen), '\0'));
  p = std::next(p, datelen);
  p = std::next(p, padding_after(std::distance(xin_begin, p), field_alignment));
  // sequence count, residue count, longest sequence
  check_index_room(p, uint32_bytes + uint64_bytes + uint32_bytes);
  seqcount_ = next_uint32();
  symcount_ = static_cast<std::int64_t>(load_uint64_host(p));
  p = std::next(p, uint64_bytes);
  longest_ = next_uint32();
  offset_xhr = p - xin_map.data();
  offset_xsq = offset_xhr + (uint32_bytes * (seqcount_ + 1));
  offset_amb = offset_xsq + (uint32_bytes * (seqcount_ + 1));
}

auto Volume::check_offset_tables(SymbolType const symbol_type) const -> void
{
  /* offset tables: seqcount + 1 header and sequence offsets, and, for
     nucleotides, seqcount + 1 ambiguity offsets */
  bool const is_nucleotide = (symbol_type != SymbolType::blastp) and (symbol_type != SymbolType::blastx) and (symbol_type != SymbolType::sound);
  long const tables_end = (is_nucleotide ? offset_amb : offset_xsq) +
    (uint32_bytes * (seqcount_ + 1));
  check_index_room(xin_map.data(), tables_end);

  auto const offset_at = [this](long const table, long const seqno) -> long
    {
      return offset_entry(table, seqno);
    };

  for (long seqno = 0; seqno < seqcount_; ++seqno)
  {
    if (offset_at(offset_xhr, seqno) > offset_at(offset_xhr, seqno + 1))
    {
      fatal(std::string("Database index file ") + name_xin + " is truncated or corrupted.");
    }
    auto const seq_start = offset_at(offset_xsq, seqno);
    auto const seq_end = offset_at(offset_xsq, seqno + 1);
    if (seq_start > seq_end)
    {
      fatal(std::string("Database index file ") + name_xin + " is truncated or corrupted.");
    }
    if (not is_nucleotide)
    {
      continue;
    }
    /* the packed nucleotides use at least one byte, before the
       ambiguity table of the sequence */
    auto const amb_start = offset_at(offset_amb, seqno);
    if ((amb_start <= seq_start) or (amb_start > seq_end))
    {
      fatal(std::string("Database index file ") + name_xin + " is truncated or corrupted.");
    }
  }

  if (offset_at(offset_xhr, seqcount_) > len_xhr)
  {
    fatal(std::string("Database header file ") + name_xhr + " is truncated or corrupted.");
  }
  if (offset_at(offset_xsq, seqcount_) > len_xsq)
  {
    fatal(std::string("Database sequence file ") + name_xsq + " is truncated or corrupted.");
  }
}

namespace {

// the directory part of basename, up to and including its last '/'
// (empty without a '/')
auto get_path(char const * basename) -> std::string
{
  std::string const name(basename);
  auto const last_slash = name.rfind('/');
  if (last_slash == std::string::npos)
  {
    return std::string();
  }
  return name.substr(0, last_slash + 1);
}

auto addpath(std::string const & path, std::string const & base) -> std::string
{
  return path + base;
}


}  // anonymous namespace

auto Volume::open_mask() -> void
{
  //  fprintf(stderr, "Opening msk file: %s\n", masked_mskfile);
  //  fprintf(stderr, "Maxoid: %ld\n", masked_maxoid);

  if (not fd_msk.open(masked_mskfile))
  {
    fatal(std::string("Unable to open msk file ") + masked_mskfile + ".");
  }

  long const len_msk = fd_msk.size();

  if (not msk_map.map(fd_msk.descriptor(), 0, len_msk))
  {
    fatal(std::string("Unable to mmap msk file ") + masked_mskfile + ".");
  }
}

auto Volume::is_member(long const s) const -> bool
{
  if (s > masked_maxoid)
  {
    return false;
  }
  long const byteno = s >> 3;
  long const bitno = s & (CHAR_BIT - 1);
  // the membership bits follow a 32-bit field, most significant
  // bit first
  long const byte = static_cast<unsigned char>(*std::next(msk_map.data(), uint32_bytes + byteno));
  return ((byte >> (CHAR_BIT - 1 - bitno)) & 1) != 0;
}

namespace {

auto db_check_msk(Database const & database, long seqno) -> bool
{
  if (database.memb_bit == 0)
  {
    return true;
  }
  // find() sets s: it must be called before s is read (the order of a
  // call and of its arguments is unspecified in C++11)
  long s = 0;
  auto const & volume = database.volumes.find(seqno, s);
  return volume.is_member(s);
}

}  // anonymous namespace

auto Volume::set_mask(al_info_t const & alias, std::string const & mskfile) -> void
{
  masked_mskfile  = mskfile;
  masked_length_   = alias.length;
  masked_nseq_     = alias.nseq;
  masked_maxoid   = alias.maxoid;
  masked_memb_bit = alias.memb_bit;
}


auto TaxidFilter::check(long taxid) const -> bool
{

  if (not bitmap_.empty())
  {
    long const byteno = taxid / CHAR_BIT;
    long const bitno = taxid & (CHAR_BIT - 1);

    if ((byteno >= 0) and (static_cast<std::size_t>(byteno) < bitmap_.size()))
    {
      return ((bitmap_[static_cast<std::size_t>(byteno)] >> bitno) & 1) != 0;
    }
    return false;
  }
  return true;
}

auto TaxidFilter::is_active() const -> bool
{
  return not bitmap_.empty();
}

// NCBI taxids are below 2^31; values above would also make the taxid
// bitmap huge (KI-25)
constexpr unsigned long max_taxid = (1UL << 31) - 1;
constexpr std::size_t max_taxid_digits = 10;

namespace {

auto is_digit(char const symbol) -> bool
{
  return std::isdigit(static_cast<unsigned char>(symbol)) != 0;
}

// a taxid is a string of decimal digits, no larger than max_taxid;
// anything else stops swipe with the line number (KI-25)
auto parse_taxid(std::string const & token,
                 char const * const filename,
                 long const line_number) -> unsigned long
{
  auto const is_valid = (not token.empty()) and
    (token.size() <= max_taxid_digits) and
    std::all_of(token.cbegin(), token.cend(), is_digit) and
    (std::strtoul(token.c_str(), nullptr, decimal_base) <= max_taxid);
  if (not is_valid)
  {
    std::string const message = "Illegal taxid on line " +
      std::to_string(line_number) + " of taxid file " + filename + ".";
    fatal(message);
  }
  return std::strtoul(token.c_str(), nullptr, decimal_base);
}

}  // anonymous namespace

auto TaxidFilter::add(unsigned long const taxid) -> void
{
  //    fprintf(stderr, "read taxid: %lu\n", taxid);

  std::size_t const index = taxid / CHAR_BIT;
  auto const bitno = static_cast<unsigned int>(taxid & (CHAR_BIT - 1));
    
  if (index >= bitmap_.size())
  {
    bitmap_.resize(index + 1, 0);  // new bytes zero-filled
  }
    
  unsigned char const v = bitmap_[index];
  bitmap_[index] = static_cast<unsigned char>(v | (1U << bitno));
}

auto TaxidFilter::read(char const * filename) -> void
{
  auto * const taxid_file = fopen(filename, "r");
  if (taxid_file == nullptr)
  {
    fatal(std::string("Unable to open taxid file ") + filename + ".");
  }

  // room for the taxids below 524,288 (grown for larger ones)
  constexpr std::size_t initial_bitmap_bytes = std::size_t{64} * 1024;
  bitmap_.assign(initial_bitmap_bytes, 0);

  /* taxids are separated by whitespace (usually one per line) */
  long lines = 0;
  long line_number = 1;
  std::string token;
  int symbol = 0;
  while ((symbol = getc(taxid_file)) != EOF)
  {
    if (std::isspace(symbol) == 0)
    {
      token.push_back(static_cast<char>(symbol));
      continue;
    }
    if (not token.empty())
    {
      add(parse_taxid(token, filename, line_number));
      lines++;
      token.clear();
    }
    if (symbol == '\n')
    {
      ++line_number;
    }
  }
  if (not token.empty())
  {
    add(parse_taxid(token, filename, line_number));
    lines++;
  }

  //  fprintf(out, "Read %ld taxid's.\n", lines);
  static_cast<void>(lines);  // only read by the trace above
  static_cast<void>(fclose(taxid_file));  // an input file
}


namespace {

// the totals of a volume added to the totals of the database
auto add_volume_totals(DatabaseSummary & summary, Volume const & volume) -> void
{
  summary.seqcount += volume.seqcount();
  summary.symcount += volume.symcount();
  summary.masked_seqcount += volume.masked_nseq();
  summary.masked_symcount += volume.masked_length();

  summary.longest = std::max(volume.longest(), summary.longest);
}

}  // anonymous namespace

auto blastdb::open(Parameters const & parameters) -> DatabasePtr
{
  DatabasePtr database(new Database());

  SymbolType const symbol_type = parameters.symtype;
  char const * const basename = parameters.databasename;
  char const * const taxidfilename = parameters.taxidfilename;
  std::unique_ptr<al_info_t> ai;

  database->show_taxid = parameters.show_taxid;

  database->symtype  = symbol_type;
  database->translation = translation_table(parameters.db_gencode);
  
  database->path = get_path(basename);


  ai = db_read_alias(symbol_type, basename);
  if (ai != nullptr)
  {
    database->summary.title = ai->title;
    database->memb_bit = ai->memb_bit;

    for (std::size_t i = 0; i < ai->dblist.size(); i++)
    {
      auto const basename2 = addpath(database->path, ai->dblist[i]);
      
      auto const ai2 = db_read_alias(symbol_type, basename2.c_str());
      if (ai2 != nullptr)
      {
	if ((ai->memb_bit != 0) && ((ai2->oidlist.size() != 1) || (ai2->dblist.size() != 1)))
	{
	  fatal("Illegal alias file (2).");
	}

	for (std::size_t j = 0; j < ai2->dblist.size(); j++)
	{
	  auto const basename3 = addpath(database->path, ai2->dblist[j]);
	  
	  auto * const v = & database->volumes.add();
	  v->open(symbol_type, basename3.c_str());
	  
	  if (ai->memb_bit != 0)
	  {
	    v->set_mask(*ai2, addpath(database->path, ai2->oidlist[j]));
	    v->open_mask();
	  }


	  add_volume_totals(database->summary, *v);
	}
      }
      else
      {
        if (ai->oidlist.empty())
          {
            ai->memb_bit = 0;
            database->memb_bit = 0;
          }

	  if ((ai->memb_bit != 0) && ((ai->oidlist.size() != 1) || (ai->dblist.size() != 1)))
	  {
	    fatal("Illegal alias file (1).");
	  }

	auto * const v = & database->volumes.add();
	v->open(symbol_type, basename2.c_str());
	
	if (ai->memb_bit != 0)
	{
	  v->set_mask(*ai, addpath(database->path, ai->oidlist[i]));
	  v->open_mask();
	}


	add_volume_totals(database->summary, *v);
      }
      
    }
  }
  else
  {
    auto * const v = & database->volumes.add();
    v->open(symbol_type, basename);
    


    database->memb_bit = 0;
    database->summary.title    = database->volumes.at(0).title();
    add_volume_totals(database->summary, *v);

  }
  
  database->summary.version  = database->volumes.at(0).version();
  database->summary.time     = database->volumes.at(0).time();
  
  if(database->memb_bit == 0)
  {
    database->summary.masked_seqcount = database->summary.seqcount;
    database->summary.masked_symcount = database->summary.symcount;
  }

  database->summary.masked = database->memb_bit > 0;
  for (auto const & volume : database->volumes)
  {
    database->summary.volume_seqcounts.push_back(volume.seqcount());
  }

  
  if (taxidfilename != nullptr)
  {
    database->taxids.read(taxidfilename);
  }

  return database;
}

auto Volume::close() -> void
{
  title_.clear();
  time_.clear();
  masked_mskfile.clear();

  xin_map.reset();
  msk_map.reset();

  fd_msk.reset();
  fd_xin.reset();
  fd_xhr.reset();
  fd_xsq.reset();
}


auto DatabaseDelete::operator()(Database * const database) const noexcept -> void
{
  database->volumes.close();
  delete database;  // and its taxid filter
}

auto blastdb::summary(Database const & database) -> DatabaseSummary const &
{
  return database.summary;
}

namespace {

auto FileWindow::map(Database const & database, MappedFile const file,
                     long const firstseqno, long const lastseqno) -> void
{
  // unmap if some map exist
  
  region_.reset();

  long s1 = 0;
  long s2 = 0;
  auto const * const v1 = & database.volumes.find(firstseqno, s1);
  auto const * const v2 = & database.volumes.find(lastseqno, s2);
  
  //  printf("first seqno: %ld -> vol %p, seq %ld\n", firstseqno, v1, s1);
  //  printf("last seqno: %ld -> vol %p, seq %ld\n", lastseqno, v2, s2);

  if (v1 != v2)
  {
    fatal("Cannot map across database volumes.");
  }

  // find new map area
  
  long const offset1 = v1->entry_start(file, s1);
  long const offset2 = v1->entry_start(file, s2 + 1);
  long const pagesize = getpagesize();
  long const offset = offset1 - (offset1 % pagesize);
  long const length = offset2 - offset;
  
  // map it
  
  auto const mapped = region_.map(v1->descriptor(file), offset, length);
  
  //  fprintf(stderr, "offset: %ld, length: %ld\n", offset, length);

  if (not mapped)
  {
    fatal((file == MappedFile::sequences) ? "Unable to memory map sequence file."
                                          : "Unable to memory map header file.");
  }

  // update
  
  offset_ = offset;
  first_ = firstseqno;
  last_ = lastseqno;
}

}  // anonymous namespace

auto blastdb::mapsequences(SequenceReader & t, long firstseqno, long lastseqno) -> void
{
  //  printf("db_mapsequence called with seqnos %ld-%ld.\n", firstseqno, lastseqno);

  t.map_seq.map(t.database, MappedFile::sequences, firstseqno, lastseqno);
}

auto blastdb::mapheaders(HeaderReader & t, long firstseqno, long lastseqno) -> void
{
  t.map_hdr.map(t.database, MappedFile::headers, firstseqno, lastseqno);
}

namespace {

// the length in nucleotides of a packed nucleotide sequence (four
// nucleotides per byte): the last of its aoff bytes holds the count
// of nucleotides in that byte, in its two low bits
auto packed_nt_length(char const * const address, long const aoff) -> long
{
  unsigned char const last = (reinterpret_cast<unsigned char const *>(address))[aoff-1];
  return (4 * (aoff - 1)) + (last & 3);
}

}  // anonymous namespace

auto blastdb::getsequence_ntlength(SequenceReader const & t, long const seqno) -> long
{
  assert(t.map_seq.holds(seqno));  // mapped by blastdb::mapsequences()
  long s = 0;
  auto const & v = t.database.volumes.find(seqno, s);

  long const offset1 = v.entry_start(MappedFile::sequences, s);
  long const offset3 = v.ambiguity_start(s);
  auto const packed = t.map_seq.bytes(offset1, offset3);
  return packed_nt_length(packed.data(), static_cast<long>(packed.size()));
}

namespace {

// the nt_length nucleotides of a packed sequence (four per byte),
// one per byte into nt, then a NUL (nt holds nt_length + 1 bytes)
auto unpack_nucleotides(View<char> const packed, long const nt_length,
                        char * const nt) -> void
{
  for(long j=0; j < nt_length/4; j++)
  {
    auto const b = static_cast<unsigned char>(packed[static_cast<std::size_t>(j)]);
    std::memcpy(std::next(nt, 4 * j), &decompress_nt[b], sizeof(unsigned int));
  }
  
  for(long i=4*(nt_length/4); i<nt_length; i++)
  {
    auto const b = static_cast<unsigned char>(packed[static_cast<std::size_t>(i/4)]);
    nt[i] = static_cast<char>(1 << ((b >> ((3-(i&3))<<1)) & 3));
  }
  nt[nt_length] = 0;
}

// the ambiguity table: a 32-bit entry count, then entries that
// must stay within the sequence (KI-46: a corrupted entry wrote
// past the buffer)
auto apply_ambiguities(View<char> const ambiguities, Span<char> const nucleotides,
                       std::string const & file_name) -> void
{
  long const amb_bytes = static_cast<long>(ambiguities.size());
  auto const nt_length = static_cast<long>(nucleotides.size());

  auto const corrupted = [&file_name]() -> void
    {
      fatal(std::string("Database sequence file ") + file_name + " is truncated or corrupted.");
    };

  if (amb_bytes > 0)
  {
    //    printf("#number of ambiguity fixup bytes: %ld\n", amb_bytes);
    if (amb_bytes < uint32_bytes)
    {
      corrupted();
    }
  
    unsigned long const amb_entries = load_uint32_be(ambiguities.first(sizeof(UINT32)).data());
    auto const table = ambiguities.drop(sizeof(UINT32));
    unsigned long const big_table = (amb_entries >> 31);
  
    if (big_table != 0U)
    {
	auto const entries = static_cast<unsigned long>((amb_bytes - 4) / 8);
	for(unsigned long i=0; i < entries; i++)
	{
	  auto const e = load_uint64_be(table.subspan(i * sizeof(std::uint64_t), sizeof(std::uint64_t)).data());
	  auto const n = e >> 60;
	  auto const r = ((e >> 48) & 0xfff) + 1;
	  auto const o = e & 0x0000fffffffffff;
	  if (o + r > static_cast<unsigned long>(nt_length))
	  {
	    corrupted();
	  }

	  auto const run = nucleotides.subspan(static_cast<std::size_t>(o), static_cast<std::size_t>(r));
	  std::fill(run.begin(), run.end(), static_cast<char>(n));
	}
    }
    else
    {
	auto const entries = static_cast<unsigned long>((amb_bytes - 4) / 4);

	for(unsigned long i=0; i < entries; i++)
	{
	  auto const e = load_uint32_be(table.subspan(i * sizeof(UINT32), sizeof(UINT32)).data());
	  auto const n = e >> 28;
	  auto const r = ((e >> 24) & 0xf) + 1;
	  auto const o = e & 0x00ffffff;
	  if (o + r > static_cast<unsigned long>(nt_length))
	  {
	    corrupted();
	  }

	  auto const run = nucleotides.subspan(static_cast<std::size_t>(o), static_cast<std::size_t>(r));
	  std::fill(run.begin(), run.end(), static_cast<char>(n));
	}
    }
  }
}

}  // anonymous namespace

auto blastdb::getsequence(SequenceReader & t, long seqno, StrandFrame const where,
		    std::size_t c) -> View<char>
{
  long const strand = where.strand;
  long const frame = where.frame;
  //  printf("blastdb::getsequence called with seqno %ld.\n", seqno);
  assert(t.map_seq.holds(seqno));  // mapped by blastdb::mapsequences()

  long s = 0;
  auto * const v = & t.database.volumes.find(seqno, s);

  long const offset1 = v->entry_start(MappedFile::sequences, s);
  long const offset2 = v->entry_start(MappedFile::sequences, s + 1);
  long const length = offset2 - offset1;
  auto const entry = t.map_seq.bytes(offset1, offset2);

  if ((t.database.symtype==SymbolType::blastn)||(t.database.symtype==SymbolType::tblastn)||(t.database.symtype==SymbolType::tblastx))
  {
    /* decompress nucleotide sequence */

    long const offset3 = v->ambiguity_start(s);
    long const aoff = offset3 - offset1;
    assert(aoff >= 1);  // checked when the volume is opened (KI-23)

    // the packed nucleotides, then the ambiguity table
    auto const packed = entry.first(static_cast<std::size_t>(aoff));
    long const nt_length = packed_nt_length(packed.data(), aoff);
  
    auto & ntbuffer = t.ntbuffer[static_cast<std::size_t>(c)];
    auto & xxbuffer = t.xxbuffer[static_cast<std::size_t>(c)];
    if (ntbuffer.size() < static_cast<std::size_t>(nt_length + 1))
    {
      ntbuffer.resize(static_cast<std::size_t>(nt_length + 1));
      //      printf("Reallocating large buffer (%ld) for channel %d\n", 
      //	     t.ntbuffersize[c], c);
    }
    auto * const nt = ntbuffer.data();

    unpack_nucleotides(packed, nt_length, nt);

    apply_ambiguities(entry.drop(static_cast<std::size_t>(aoff)),
                      Span<char>(nt, static_cast<std::size_t>(nt_length)),
                      v->sequence_file_name());

    if (t.database.symtype == SymbolType::blastn)
    {
      if (strand != 0)
      {
	/* reverse-complement */

	if (xxbuffer.size() < static_cast<std::size_t>(nt_length + 1))
	{
	  xxbuffer.resize(static_cast<std::size_t>(nt_length + 1));
	}
	auto * const xx = xxbuffer.data();

	reverse_complement(View<char>(nt, static_cast<std::size_t>(nt_length)), make_span(xxbuffer));

	/* deallocate ntbuffer if big */
	if (ntbuffer.size() > large_buffer_size)
	{
	  //	printf("Deallocating large buffer (%ld) for channel %d\n", 
	  //	       t.ntbuffersize[c], c);
	  ntbuffer = Buffer<char>();
	}

	return View<char>{xx, static_cast<std::size_t>(nt_length)};
      }
      else
      {
	return View<char>{nt, static_cast<std::size_t>(nt_length)};
      }
    }
    else if (((t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx)) and
             (frame != untranslated_frame))
    {
      /* translation */

      long const plen = (nt_length - frame) / 3;
      
      if (xxbuffer.size() < static_cast<std::size_t>(plen + 1))
      {
	xxbuffer.resize(static_cast<std::size_t>(plen + 1));
      }
      auto * const xx = xxbuffer.data();
      
      translate_codons(View<char>(nt, static_cast<std::size_t>(nt_length)), {strand, frame},
                       t.database.translation, make_span(xxbuffer));

      /* deallocate ntbuffer if big */
      
      if (ntbuffer.size() > large_buffer_size)
      {
	//	printf("Deallocating large buffer (%ld) for channel %d\n", 
	//	       t.ntbuffersize[c], c);
	ntbuffer = Buffer<char>();
      }
      
      return View<char>{xx, static_cast<std::size_t>(plen)};
    }
    else
    {
      return View<char>{nt, static_cast<std::size_t>(nt_length)};
    }

  }
  else
  {
    // the length counts the separator (a NUL) that follows the sequence
    return entry.first(static_cast<std::size_t>(length - 1));
  }
}

auto blastdb::getheader(HeaderReader const & t, long seqno) -> View<char>
{
  assert(t.map_hdr.holds(seqno));  // mapped by blastdb::mapheaders()
  long s = 0;
  auto const * const v = & t.database.volumes.find(seqno, s);

  long const offset1 = v->entry_start(MappedFile::headers, s);
  long const offset2 = v->entry_start(MappedFile::headers, s + 1);
  assert(offset2 >= offset1);
  return t.map_hdr.bytes(offset1, offset2);
}

auto blastdb::parse_header(HeaderReader & t, View<char> const header,
		     GiNumbers const show_gis) -> std::vector<std::string>
{
  return parse_getdeflines(*t.parser, header,
			   t.database.memb_bit, t.database.taxids, show_gis);
}

auto blastdb::showheader(HeaderReader & t, View<char> const header,
		   HeaderLayout const & layout) -> void
{
  ::parse_header(*t.parser, header,
	       t.database.memb_bit, t.database.taxids, layout);
}

namespace {

auto db_print_seq(blastdb::SequenceReader & t, long seqno, StrandFrame const where) -> void
{
  long const strand = where.strand;
  long frame = where.frame;

  // databases of translated searches are dumped as nucleotides,
  // not translated (KI-24)
  if ((t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx))
  {
    frame = untranslated_frame;
  }

  auto const sequence = blastdb::getsequence(t, seqno, {strand, frame}, 0);

  if ((t.database.symtype == SymbolType::blastp) || (t.database.symtype == SymbolType::blastx))
  {
    db_print_seq_map(sequence, sym_ncbi_aa);
  }
  else if ((t.database.symtype == SymbolType::blastn) || (t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx))
  {
    db_print_seq_map(sequence, sym_ncbi_nt16u);
  }
  else
  {
    db_print_seq_map(sequence, sym_sound);
  }
}

auto db_check_taxid_seqno(blastdb::HeaderReader & t, long seqno) -> long
{
  return parse_getdeflinecount(*t.parser, blastdb::getheader(t, seqno), t.database.memb_bit, t.database.taxids);
}

}  // anonymous namespace

auto blastdb::check_inclusion(HeaderReader & t, long seqno) -> bool
{
  if ((t.database.memb_bit != 0) and (not db_check_msk(t.database, seqno)))
  {
    return false;
  }
  
  if (t.database.taxids.is_active())
  {
    auto const ok = db_check_taxid_seqno(t, seqno);
    return ok != 0;
  }
  return true;
}

auto blastdb::show_fasta(Reader & t, long seqno, StrandFrame const where, DumpMode const mode) -> void
{
  long const strand = where.strand;
  long const frame = where.frame;

  /* 
     Some fastacmd -D 1 peculiarities not implemented here:

     - Adds "TPA: " to the beginning of title of TPA records
     - Remove ~~ from end of line (in 113 nt entries, e.g. gi 71912122)
     - Remove dot (and space) from end of line (in PDB entries)
  */
  
  blastdb::mapheaders(*t.headers, seqno, seqno);

  auto const header = blastdb::getheader(*t.headers, seqno);

  auto const deflinetable = blastdb::parse_header(*t.headers, header, GiNumbers::shown);
  auto const deflines = static_cast<long>(deflinetable.size());
  
  if (deflines != 0)
  {
    blastdb::mapsequences(*t.sequences, seqno, seqno);

    for(long i=0; i<deflines; i++)
    {
      if (mode == DumpMode::split)
      {
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	fprint(out, '\n');
	db_print_seq(*t.sequences, seqno, {strand, frame});
      }
      else
      {
	if (i != 0)
	{
	  fprint(out, ' ');
	}
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	if (i==deflines-1)
	{
	  fprint(out, '\n');
	  db_print_seq(*t.sequences, seqno, {strand, frame});
	}
      }
    }
    
  }

}

