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

#ifndef SWIPE_BLASTDB_ALIAS_H
#define SWIPE_BLASTDB_ALIAS_H

#include "symbol_type.h"  // SymbolType
#include <cstdint>  // std::int64_t
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>

namespace blastdb {

// an alias file (.pal or .nal): the volumes or aliases of the
// database (DBLIST), their masks (OIDLIST) and the totals of the mask
struct al_info
{
  std::string title;
  std::vector<std::string> dblist;
  std::vector<std::string> oidlist;
  long memb_bit = 0;
  std::int64_t length = 0;  // residues (LENGTH)
  long maxoid = 0;
  long nseq = 0;
};
using al_info_t = al_info;

// the alias file of basename (.pal or .nal), read; nullptr without one
auto db_read_alias(SymbolType symbol_type, char const * basename) -> std::unique_ptr<al_info_t>;

// the directory part of basename, up to and including its last '/'
// (empty without a '/')
auto get_path(char const * basename) -> std::string;

// a file name listed by an alias file (DBLIST, OIDLIST): relative to
// path, the directory of that alias file, unless it is absolute (KI-48)
auto addpath(std::string const & path, std::string const & base) -> std::string;

}  // namespace blastdb

#endif  // SWIPE_BLASTDB_ALIAS_H
