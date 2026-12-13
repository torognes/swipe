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

#ifndef SWIPE_BLASTDB_VOLUME_H
#define SWIPE_BLASTDB_VOLUME_H

#include "blastdb/alias.h"  // al_info_t
#include "blastdb/byte_load.h"  // load_uint32_be
#include "blastdb/file.h"  // FileRegion
#include "fatal.h"  // fatal
#include "symbol_type.h"  // SymbolType
#include <array>
#include <cassert>
#include <climits>  // CHAR_BIT
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t, std::uint32_t, std::uint64_t
#include <iterator>  // std::next
#include <string>

namespace blastdb {

// the fields of an index file: big-endian 32-bit numbers, a 64-bit
// residue count, padding to 4 bytes after the date
constexpr long uint32_bytes = sizeof(std::uint32_t);
constexpr long uint64_bytes = sizeof(std::uint64_t);
constexpr long field_alignment = 4;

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
  auto entry_start(MappedFile file, long s) const -> std::int64_t
  {
    return offset_entry((file == MappedFile::sequences) ? offset_xsq : offset_xhr, s);
  }
  // the offset in the sequence file of the ambiguity table of sequence
  // s (nucleotides: the end of its packed nucleotides)
  auto ambiguity_start(long const s) const -> std::int64_t
  {
    return offset_entry(offset_amb, s);
  }
  // the name of the sequence or header file
  auto file_name(MappedFile const file) const -> std::string const &
  {
    return (file == MappedFile::sequences) ? name_xsq : name_xhr;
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
  auto offset_entry(std::int64_t table, long index) const -> std::int64_t;
  // open() in steps: the three files (the index mapped), the index
  // header, the offset tables (checked: KI-23)
  auto open_files(SymbolType symbol_type, char const * basename) -> void;
  auto read_index_header() -> void;
  auto check_offset_tables(SymbolType symbol_type) const -> void;
  // fatal error unless the index file holds size bytes from position
  auto check_index_room(char const * position, std::int64_t size) const -> void;

  long masked_maxoid = 0;
  long masked_memb_bit = 0;
  std::string masked_mskfile;

  //

  std::int64_t offset_xhr = 0;
  std::int64_t offset_xsq = 0;
  std::int64_t offset_amb = 0;

  std::int64_t len_xsq = 0;
  std::int64_t len_xhr = 0;
  std::string name_xsq;  // for the error messages of blastdb::getsequence()
  std::string name_xin;  // for the error messages of open()
  std::string name_xhr;

  // the index and mask files, read whole (the sequence and header
  // files are read by windows: FileWindow, blastdb/database.cc)
  FileRegion xin_region;
  FileRegion msk_region;

};

constexpr long MAXVOLUMES = 256;

// a database sequence located in its volume: the volume, and the
// number of the sequence in that volume (from 0)
struct VolumeEntry
{
  Volume const & volume;
  long index;
};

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

  // the volume of the database sequence seqno (a linear search), and
  // the number of the sequence in that volume
  auto find(long const seqno) const -> VolumeEntry
  {
    auto index = seqno;
    for (auto const & volume : *this)
    {
      if (index < volume.seqcount())
      {
        return {volume, index};
      }
      index -= volume.seqcount();
    }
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

// inline: called for every database sequence (entry_start(), and the
// mask of check_inclusion())
inline auto Volume::offset_entry(std::int64_t const table, long const index) const -> std::int64_t
{
  return load_uint32_be(std::next(xin_region.data(), table + (std::int64_t{uint32_bytes} * index)));
}

inline auto Volume::is_member(long const s) const -> bool
{
  if (s > masked_maxoid)
  {
    return false;
  }
  long const byteno = s >> 3;
  long const bitno = s & (CHAR_BIT - 1);
  // the membership bits follow a 32-bit field, most significant
  // bit first
  long const byte = static_cast<unsigned char>(*std::next(msk_region.data(), uint32_bytes + byteno));
  return ((byte >> (CHAR_BIT - 1 - bitno)) & 1) != 0;
}

}  // namespace blastdb

#endif  // SWIPE_BLASTDB_VOLUME_H
