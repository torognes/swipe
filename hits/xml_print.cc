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

#include "hits/xml_print.h"
#include "swipe.h"  // xml_putc
#include "print_view.h"  // fprint
#include "view.h"  // View
#include <algorithm>  // std::min
#include <cstddef>  // std::size_t
#include <cstdio>  // std::FILE

auto xml_putc(std::FILE * const out, char const symbol) noexcept -> void
{
  switch (symbol)
    {
    case '&':
      fprint(out, "&amp;");
      break;
    case '<':
      fprint(out, "&lt;");
      break;
    case '>':
      fprint(out, "&gt;");
      break;
    case '"':
      fprint(out, "&quot;");
      break;
    case '\'':
      fprint(out, "&apos;");
      break;
    default:
      fprint(out, symbol);
      break;
    }
}

namespace hits {

auto xml_print(std::FILE * const out, View<char> const text,
               std::size_t const max_length) noexcept -> void
{
  for (auto const symbol : text.first(std::min(max_length, text.size())))
  {
    xml_putc(out, symbol);
  }
}

}  // namespace hits
