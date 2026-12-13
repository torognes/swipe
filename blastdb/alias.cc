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

#include "blastdb/alias.h"
#include "input_file.h"  // InputFile
#include "symbol_type.h"  // database_is_nucleotide, SymbolType
#include "basics.h"  // decimal_base
#include "fatal.h"  // fatal
#include <array>
#include <cerrno>  // errno, ERANGE
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstdint>  // std::int64_t
#include <cstdio>  // fgets
#include <cstdlib>  // std::strtoll
#include <cstring>  // std::strncmp, std::strspn, strcspn
#include <iterator>  // std::next
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the names of a DBLIST or OIDLIST line: words separated by white
// space or double quotes
auto getnames(char const * line) -> std::vector<std::string>
{
  char const * const ws = " \t\r\n\"";
  std::vector<std::string> names;

  char const * p = line;
  while (true)
  {
    auto const wslen = strspn(p, ws);
    auto const namelen = strcspn(std::next(p, static_cast<std::ptrdiff_t>(wslen)), ws);
    if (namelen == 0)
    {
      break;
    }
    names.emplace_back(std::next(p, static_cast<std::ptrdiff_t>(wslen)), namelen);
    p = std::next(p, static_cast<std::ptrdiff_t>(wslen + namelen));
  }

  return names;
}






// true when the alias file line starts with the keyword (a string
// literal, its length known at compile time); rest is then the text
// after it
template <std::size_t Size>
auto keyword(char const * line, char const (&word)[Size], char const * & rest) -> bool
{
  constexpr std::size_t length = Size - 1;  // without the terminating NUL
  if (std::strncmp(line, word, length) != 0)
  {
    return false;
  }
  rest = std::next(line, static_cast<std::ptrdiff_t>(length));
  return true;
}

// the value of a numeric line of an alias file (LENGTH, NSEQ, MAXOID,
// MEMB_BIT): a non-negative number, then only white space (KI-43)
auto alias_number(char const * text, char const * key) -> std::int64_t
{
  errno = 0;
  char * end = nullptr;
  long long const value = std::strtoll(text, & end, decimal_base);
  if ((end == text) or (errno == ERANGE) or (value < 0) or
      (end[std::strspn(end, " \t\r\n")] != '\0'))
  {
    fatal(std::string("Illegal ") + key + " value in database alias file.");
  }
  return value;
}

}  // anonymous namespace

auto blastdb::db_read_alias(SymbolType symbol_type, char const * basename) -> std::unique_ptr<al_info_t>
{
  // open an alias file and read contents

  auto const filename = std::string(basename) + ((not database_is_nucleotide(symbol_type)) ? ".pal" : ".nal");
  
  InputFile const alias_file(filename.c_str());
  auto * const db_file_xal = alias_file.get();

  if (db_file_xal == nullptr)
  {
    return nullptr; // no alias file
  }

  // al file exists

  std::unique_ptr<al_info_t> al_info(new al_info_t());
  auto title_found = false;

  constexpr int line_size = 10000;  // longer lines: read in pieces
  std::array<char, line_size> buffer {{}};
  auto * const line = buffer.data();
  while (fgets(line, line_size, db_file_xal) != nullptr)
  {
    char const * rest = nullptr;
    if (keyword(line, "TITLE ", rest))
    {
      auto const * const title = std::next(rest, static_cast<std::ptrdiff_t>(strspn(rest, " \t")));
      al_info->title.assign(title, strcspn(title, "\r\n"));
      title_found = true;
    }
    else if (keyword(line, "DBLIST", rest))
    {
      al_info->dblist = getnames(rest);
    }
    else if (keyword(line, "OIDLIST", rest))
    {
      al_info->oidlist = getnames(rest);
    }
    else if (keyword(line, "GILIST", rest))
    {
      // not implemented
      fatal("GILIST in database alias files not implemented.");
    }
    else if (keyword(line, "TAXIDLIST", rest))
    {
      // written by blastdb_aliastool -taxidlist: not implemented, and
      // ignoring it would search the whole database (KI-39)
      fatal("TAXIDLIST in database alias files not implemented.");
    }
    else if (keyword(line, "SEQIDLIST", rest))
    {
      // written by blastdb_aliastool -seqidlist: not implemented (KI-39)
      fatal("SEQIDLIST in database alias files not implemented.");
    }
    else if (keyword(line, "LENGTH ", rest))
    {
      al_info->length = alias_number(rest, "LENGTH");
    }
    else if (keyword(line, "NSEQ ", rest))
    {
      al_info->nseq = alias_number(rest, "NSEQ");
    }
    else if (keyword(line, "MAXOID ", rest))
    {
      al_info->maxoid = alias_number(rest, "MAXOID");
    }
    else if (keyword(line, "MEMB_BIT ", rest))
    {
      al_info->memb_bit = alias_number(rest, "MEMB_BIT");
    }
  }

  if (not title_found)
  {
    al_info->title = basename;
  }

  return al_info;
}

// the directory part of basename, up to and including its last '/'
// (empty without a '/')
// C++17 refactoring: replace with std::filesystem::path::parent_path()
auto blastdb::get_path(char const * basename) -> std::string
{
  std::string const name(basename);
  auto const last_slash = name.rfind('/');
  if (last_slash == std::string::npos)
  {
    return std::string();
  }
  return name.substr(0, last_slash + 1);
}

auto blastdb::addpath(std::string const & path, std::string const & base) -> std::string
{
  if ((not base.empty()) and (base.front() == '/'))
  {
    return base;
  }
  return path + base;
}
