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

#include "fatal_allocator.h"  // Buffer
#include <cstdio>  // std::FILE
#include <string>

namespace blastdb {

// the length of a file in bytes, or -1 when it cannot be opened
// (std::fopen, std::fseek and std::ftell: portable C++11)
auto file_size(std::string const & name) -> long;

// a region of a file, read into memory (portable C++11; it replaces
// mmap() (POSIX), and searches are as fast or faster with it);
// the file stays open between reads in the same file, and the buffer
// is reused (it grows, never shrinks), until reset() or the destructor
class FileRegion
{
public:
  FileRegion() = default;
  FileRegion(FileRegion const &) = delete;
  FileRegion(FileRegion &&) = delete;
  auto operator=(FileRegion const &) -> FileRegion & = delete;
  auto operator=(FileRegion &&) -> FileRegion & = delete;
  ~FileRegion()
  {
    close();
  }

  // read length bytes of the file name from offset; false when the file
  // cannot be opened or read (the previous region is lost)
  auto read(std::string const & name, long offset, long length) -> bool;

  // close the file (the region stays readable)
  auto close() noexcept -> void;

  // close the file and release the region
  auto reset() noexcept -> void;

  auto data() const noexcept -> char const *
  {
    return buffer_.data();
  }

  auto size() const noexcept -> long
  {
    return length_;
  }

private:
  std::FILE * file_ = nullptr;
  std::string name_;  // the file open
  Buffer<char> buffer_;
  long length_ = 0;
};

}  // namespace blastdb

#endif  // SWIPE_BLASTDB_FILE_H
