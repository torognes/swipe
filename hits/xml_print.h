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

#ifndef SWIPE_HITS_XML_PRINT_H
#define SWIPE_HITS_XML_PRINT_H

#include "view.h"  // View
#include <cstddef>  // std::size_t
#include <cstdio>  // std::FILE
#include <limits>

// print a character to out, escaped as XML (&amp; &lt; &gt; &quot; &apos;)
auto xml_putc(std::FILE * out, char symbol) noexcept -> void;

namespace hits {

// print at most max_length characters of text, escaped as XML (KI-27);
// the text is truncated before it is escaped
auto xml_print(std::FILE * out, View<char> text,
               std::size_t max_length = std::numeric_limits<std::size_t>::max()) noexcept -> void;

}  // namespace hits

#endif  // SWIPE_HITS_XML_PRINT_H
