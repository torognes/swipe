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

#include "blastdb/file.h"
#include <cstddef>  // std::size_t
#include <string>
#include <fcntl.h>  // open, O_RDONLY (POSIX)
#include <sys/mman.h>  // mmap, munmap, MAP_FAILED, MAP_SHARED, PROT_READ (POSIX)
#include <unistd.h>  // close, lseek (POSIX)

auto blastdb::MemoryMap::map(int const fd, long const offset, long const length) -> bool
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

auto blastdb::MemoryMap::reset() noexcept -> void
{
  if (address_ != nullptr)
  {
    munmap(address_, static_cast<std::size_t>(length_));
    address_ = nullptr;
    length_ = 0;
  }
}

auto blastdb::ReadOnlyFile::open(std::string const & name) -> bool
{
  reset();
  descriptor_ = ::open(name.c_str(), O_RDONLY);
  return descriptor_ >= 0;
}

auto blastdb::ReadOnlyFile::reset() noexcept -> void
{
  if (descriptor_ >= 0)
  {
    static_cast<void>(::close(descriptor_));  // a file read only
    descriptor_ = -1;
  }
}

auto blastdb::ReadOnlyFile::size() const -> long
{
  return lseek(descriptor_, 0, SEEK_END);
}
