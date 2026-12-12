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
#include <cassert>
#include <cstddef>  // std::size_t
#include <cstdio>  // std::fclose, std::fopen, std::fread, std::fseek, std::ftell, SEEK_END, SEEK_SET
#include <string>

auto blastdb::file_size(std::string const & name) -> long
{
  auto * const file = std::fopen(name.c_str(), "rb");
  if (file == nullptr)
  {
    return -1;
  }
  long size = -1;
  if (std::fseek(file, 0, SEEK_END) == 0)
  {
    size = std::ftell(file);
  }
  static_cast<void>(std::fclose(file));  // a file read only
  return size;
}

auto blastdb::FileRegion::read(std::string const & name, long const offset,
                               long const length) -> bool
{
  assert(offset >= 0);
  assert(length >= 0);
  length_ = 0;
  if ((file_ == nullptr) or (name != name_))
  {
    close();
    file_ = std::fopen(name.c_str(), "rb");
    if (file_ == nullptr)
    {
      return false;
    }
    name_ = name;
  }
  auto const bytes = static_cast<std::size_t>(length);
  if (buffer_.size() < bytes)
  {
    buffer_.resize(bytes);
  }
  if (std::fseek(file_, offset, SEEK_SET) != 0)
  {
    return false;
  }
  if (std::fread(buffer_.data(), 1, bytes, file_) != bytes)
  {
    return false;
  }
  length_ = length;
  return true;
}

auto blastdb::FileRegion::close() noexcept -> void
{
  if (file_ != nullptr)
  {
    static_cast<void>(std::fclose(file_));  // a file read only
    file_ = nullptr;
    name_.clear();
  }
}

auto blastdb::FileRegion::reset() noexcept -> void
{
  close();
  Buffer<char>().swap(buffer_);
  length_ = 0;
}
