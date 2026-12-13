/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2021 Torbjorn Rognes, University of Oslo,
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

#ifndef SWIPE_TAXID_FILTER_H
#define SWIPE_TAXID_FILTER_H

#include "fatal_allocator.h"  // Buffer

// the taxids of the database filter (-x, read by blastdb::open()): one bit
// per taxid
struct TaxidFilter
{
  // true when the taxid passes the filter (always, without -x)
  auto check(long taxid) const -> bool;
  // true with -x (inline: called for every database sequence by
  // blastdb::check_inclusion())
  auto is_active() const -> bool
  {
    return not bitmap_.empty();
  }
  // the taxids of the file, separated by white space (fatal error
  // when the file cannot be opened or holds an illegal taxid)
  auto read(char const * filename) -> void;

private:
  auto add(unsigned long taxid) -> void;

  Buffer<unsigned char> bitmap_;  // one bit per taxid (-x); empty: no filter
};

#endif  // SWIPE_TAXID_FILTER_H
