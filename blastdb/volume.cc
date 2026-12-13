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

#include "blastdb/volume.h"
#include "blastdb/alias.h"  // blastdb::al_info_t
#include "blastdb/byte_load.h"  // load_uint32_be, load_uint64_host
#include "blastdb/file.h"  // blastdb::file_size
#include "symbol_type.h"  // database_is_nucleotide, SymbolType
#include "basics.h"  // UINT32
#include "fatal.h"  // fatal
#include <algorithm>  // std::find
#include <cstdint>  // std::int64_t
#include <iterator>  // std::distance, std::next
#include <string>

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

using blastdb::uint32_bytes;
using blastdb::uint64_bytes;
using blastdb::field_alignment;

// the padding bytes that follow a field ending at offset, up to the
// next multiple of alignment
constexpr auto padding_after(std::int64_t const offset, long const alignment) -> std::int64_t
{
  return (alignment - (offset % alignment)) % alignment;
}
static_assert(padding_after(field_alignment, field_alignment) == 0, "aligned already");
static_assert(padding_after(field_alignment + 1, field_alignment) == field_alignment - 1,
              "up to the next multiple");

// the BLAST database versions read by swipe
constexpr long db_version_4 = 4;
constexpr long db_version_5 = 5;

}  // anonymous namespace

auto blastdb::Volume::reset() -> void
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

  len_xsq = 0;
  len_xhr = 0;
  name_xsq.clear();
  name_xin.clear();
  name_xhr.clear();
  
  xin_region.reset();
  msk_region.reset();
}

auto blastdb::Volume::open(SymbolType symbol_type, char const * basename) -> void
{
  reset();
  open_files(symbol_type, basename);
  read_index_header();
  check_offset_tables(symbol_type);
}

auto blastdb::Volume::open_files(SymbolType const symbol_type, char const * const basename) -> void
{
  std::string name_pin(basename);
  std::string name_phr(basename);
  std::string name_psq(basename);

  if (not database_is_nucleotide(symbol_type))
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

  auto const len_xin = file_size(name_pin);
  if (len_xin < 0)
  {
    fatal(std::string("Unable to open file ") + name_pin + ".");
  }

  // an empty index file is reported as before (mmap() refused it)
  if ((len_xin == 0) or (not xin_region.read(name_pin, 0, len_xin)))
  {
    fatal(std::string("Unable to map file ") + name_pin + " in memory. It may be empty or too large.");
  }
  xin_region.close();

  len_xhr = file_size(name_phr);
  if (len_xhr < 0)
  {
    fatal(std::string("Unable to open file ") + name_phr + ".");
  }

  len_xsq = file_size(name_psq);
  if (len_xsq < 0)
  {
    fatal(std::string("Unable to open file ") + name_psq + ".");
  }
  name_xsq = name_psq;
  name_xin = name_pin;
  name_xhr = name_phr;
}

/* the index file must hold its header and its offset tables, and
   the offsets must stay within the header and sequence files: a
   truncated or corrupted file was read beyond its end (KI-23) */
auto blastdb::Volume::check_index_room(char const * const position, std::int64_t const size) const -> void
{
  auto const * const xin_end = std::next(xin_region.data(), xin_region.size());
  if ((size < 0) or (std::distance(position, xin_end) < size))
  {
    fatal(std::string("Database index file ") + name_xin + " is truncated or corrupted.");
  }
}

auto blastdb::Volume::read_index_header() -> void
{
  auto const * const xin_begin = xin_region.data();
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
  std::int64_t const titlelen = next_uint32();
  check_index_room(p, titlelen + uint32_bytes);
  // up to the first NUL, as strncpy() did
  title_.assign(p, std::find(p, std::next(p, titlelen), '\0'));
  p = std::next(p, titlelen);
  if (version_ == db_version_5)
  {
    std::int64_t const lmdb_name_length = next_uint32();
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
  offset_xhr = p - xin_region.data();
  offset_xsq = offset_xhr + (std::int64_t{uint32_bytes} * (seqcount_ + 1));
  offset_amb = offset_xsq + (std::int64_t{uint32_bytes} * (seqcount_ + 1));
}

auto blastdb::Volume::check_offset_tables(SymbolType const symbol_type) const -> void
{
  /* offset tables: seqcount + 1 header and sequence offsets, and, for
     nucleotides, seqcount + 1 ambiguity offsets */
  bool const is_nucleotide = database_is_nucleotide(symbol_type);
  auto const tables_end = (is_nucleotide ? offset_amb : offset_xsq) +
    (std::int64_t{uint32_bytes} * (seqcount_ + 1));
  check_index_room(xin_region.data(), tables_end);

  auto const offset_at = [this](std::int64_t const table, long const seqno) -> std::int64_t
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


auto blastdb::Volume::open_mask() -> void
{
  //  fprintf(stderr, "Opening msk file: %s\n", masked_mskfile);
  //  fprintf(stderr, "Maxoid: %ld\n", masked_maxoid);

  auto const len_msk = file_size(masked_mskfile);
  if (len_msk < 0)
  {
    fatal(std::string("Unable to open msk file ") + masked_mskfile + ".");
  }

  // an empty mask file is reported as before (mmap() refused it)
  if ((len_msk == 0) or (not msk_region.read(masked_mskfile, 0, len_msk)))
  {
    fatal(std::string("Unable to mmap msk file ") + masked_mskfile + ".");
  }
  msk_region.close();
}

auto blastdb::Volume::set_mask(al_info_t const & alias, std::string const & mskfile) -> void
{
  masked_mskfile  = mskfile;
  masked_length_   = alias.length;
  masked_nseq_     = alias.nseq;
  masked_maxoid   = alias.maxoid;
  masked_memb_bit = alias.memb_bit;
}

auto blastdb::Volume::close() -> void
{
  title_.clear();
  time_.clear();
  masked_mskfile.clear();

  xin_region.reset();
  msk_region.reset();
}
