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

#ifndef SWIPE_BLASTDB_FILE_H
#define SWIPE_BLASTDB_FILE_H

#include <string>

namespace blastdb {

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
  auto map(int fd, long offset, long length) -> bool;

  auto reset() noexcept -> void;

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
  auto open(std::string const & name) -> bool;

  auto reset() noexcept -> void;

  auto descriptor() const noexcept -> int
  {
    return descriptor_;
  }

  // the length of the file, in bytes
  auto size() const -> long;

private:
  int descriptor_ = -1;
};

}  // namespace blastdb

#endif  // SWIPE_BLASTDB_FILE_H
