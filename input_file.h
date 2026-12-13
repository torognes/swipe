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

#ifndef SWIPE_INPUT_FILE_H
#define SWIPE_INPUT_FILE_H

#include <cstdio>  // std::FILE, std::fclose, std::fopen

// a file opened for reading, closed when the object goes out of
// scope (an input file: the errors of fclose() are ignored); get() is
// nullptr when the file could not be opened
class InputFile
{
public:
  explicit InputFile(char const * const filename) noexcept
    : stream_(std::fopen(filename, "r")) {}
  InputFile(InputFile const &) = delete;
  InputFile(InputFile &&) = delete;
  auto operator=(InputFile const &) -> InputFile & = delete;
  auto operator=(InputFile &&) -> InputFile & = delete;
  ~InputFile()
  {
    if (stream_ != nullptr)
    {
      static_cast<void>(std::fclose(stream_));
    }
  }
  auto get() const noexcept -> std::FILE * { return stream_; }

private:
  std::FILE * stream_;
};

#endif
