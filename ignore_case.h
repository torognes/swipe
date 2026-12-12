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

#ifndef SWIPE_IGNORE_CASE_H
#define SWIPE_IGNORE_CASE_H

#include "view.h"  // View
#include <algorithm>  // std::equal
#include <cctype>  // std::tolower
#include <cstring>  // std::strlen

// true when two texts are equal, ignoring the case of their letters
// (ASCII, as POSIX strcasecmp() in the "C" locale: swipe never calls
// setlocale()); a portable replacement of strcasecmp() == 0
inline auto equal_ignoring_case(View<char> const lhs, View<char> const rhs) -> bool
{
  auto const same_letter = [](char const left, char const right) -> bool
  {
    return std::tolower(static_cast<unsigned char>(left)) ==
      std::tolower(static_cast<unsigned char>(right));
  };
  return (lhs.size() == rhs.size()) and
    std::equal(lhs.begin(), lhs.end(), rhs.begin(), same_letter);
}

// the same, for null-terminated strings
inline auto equal_ignoring_case(char const * const lhs, char const * const rhs) -> bool
{
  return equal_ignoring_case(View<char>{lhs, std::strlen(lhs)},
                             View<char>{rhs, std::strlen(rhs)});
}

#endif  // SWIPE_IGNORE_CASE_H
