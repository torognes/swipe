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
#include <cstdint>  // std::int64_t
#include <fstream>  // std::ifstream
#include <ios>  // std::ios, std::streamoff, std::streamsize
#include <string>

auto blastdb::file_size(std::string const & name) -> std::int64_t
{
  std::ifstream file(name, std::ios::binary);
  if (not file.is_open())
  {
    return -1;
  }
  if (not file.seekg(0, std::ios::end))
  {
    return -1;
  }
  auto const size = static_cast<std::streamoff>(file.tellg());
  return (size < 0) ? -1 : static_cast<std::int64_t>(size);
}

auto blastdb::FileRegion::read(std::string const & name, std::int64_t const offset,
                               std::int64_t const length) -> bool
{
  assert(offset >= 0);
  assert(length >= 0);
  length_ = 0;
  if ((not file_.is_open()) or (name != name_))
  {
    close();
    file_.open(name, std::ios::binary);
    if (not file_.is_open())
    {
      file_.clear();
      return false;
    }
    name_ = name;
  }
  auto const bytes = static_cast<std::size_t>(length);
  if (buffer_.size() < bytes)
  {
    buffer_.resize(bytes);
  }
  if ((offset != position_) and
      (not file_.seekg(static_cast<std::streamoff>(offset), std::ios::beg)))
  {
    close();  // a failed stream is not reused
    return false;
  }
  if (not file_.read(buffer_.data(), static_cast<std::streamsize>(length)))
  {
    close();
    return false;
  }
  position_ = offset + length;
  length_ = length;
  return true;
}

auto blastdb::FileRegion::close() noexcept -> void
{
  if (file_.is_open())
  {
    file_.close();  // a file read only
  }
  file_.clear();
  name_.clear();
  position_ = -1;
}

auto blastdb::FileRegion::reset() noexcept -> void
{
  close();
  Buffer<char>().swap(buffer_);
  length_ = 0;
}
