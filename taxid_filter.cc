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

#include "swipe.h"  // TaxidFilter, decimal_base, fatal
#include <algorithm>  // std::all_of
#include <cctype>  // std::isdigit, std::isspace
#include <climits>  // CHAR_BIT
#include <cstddef>  // std::size_t
#include <cstdio>  // EOF, fclose, fopen, getc
#include <cstdlib>  // std::strtoul
#include <string>

auto TaxidFilter::check(long taxid) const -> bool
{

  if (not bitmap_.empty())
  {
    long const byteno = taxid / CHAR_BIT;
    long const bitno = taxid & (CHAR_BIT - 1);

    if ((byteno >= 0) and (static_cast<std::size_t>(byteno) < bitmap_.size()))
    {
      return ((bitmap_[static_cast<std::size_t>(byteno)] >> bitno) & 1) != 0;
    }
    return false;
  }
  return true;
}

auto TaxidFilter::is_active() const -> bool
{
  return not bitmap_.empty();
}

// NCBI taxids are below 2^31; values above would also make the taxid
// bitmap huge (KI-25)
constexpr unsigned long max_taxid = (1UL << 31) - 1;
constexpr std::size_t max_taxid_digits = 10;

namespace {

auto is_digit(char const symbol) -> bool
{
  return std::isdigit(static_cast<unsigned char>(symbol)) != 0;
}

// a taxid is a string of decimal digits, no larger than max_taxid;
// anything else stops swipe with the line number (KI-25)
auto parse_taxid(std::string const & token,
                 char const * const filename,
                 long const line_number) -> unsigned long
{
  auto const is_valid = (not token.empty()) and
    (token.size() <= max_taxid_digits) and
    std::all_of(token.cbegin(), token.cend(), is_digit) and
    (std::strtoul(token.c_str(), nullptr, decimal_base) <= max_taxid);
  if (not is_valid)
  {
    std::string const message = "Illegal taxid on line " +
      std::to_string(line_number) + " of taxid file " + filename + ".";
    fatal(message);
  }
  return std::strtoul(token.c_str(), nullptr, decimal_base);
}

}  // anonymous namespace

auto TaxidFilter::add(unsigned long const taxid) -> void
{
  //    fprintf(stderr, "read taxid: %lu\n", taxid);

  std::size_t const index = taxid / CHAR_BIT;
  auto const bitno = static_cast<unsigned int>(taxid & (CHAR_BIT - 1));
    
  if (index >= bitmap_.size())
  {
    bitmap_.resize(index + 1, 0);  // new bytes zero-filled
  }
    
  unsigned char const v = bitmap_[index];
  bitmap_[index] = static_cast<unsigned char>(v | (1U << bitno));
}

auto TaxidFilter::read(char const * filename) -> void
{
  auto * const taxid_file = fopen(filename, "r");
  if (taxid_file == nullptr)
  {
    fatal(std::string("Unable to open taxid file ") + filename + ".");
  }

  // room for the taxids below 524,288 (grown for larger ones)
  constexpr std::size_t initial_bitmap_bytes = std::size_t{64} * 1024;
  bitmap_.assign(initial_bitmap_bytes, 0);

  /* taxids are separated by whitespace (usually one per line) */
  long lines = 0;
  long line_number = 1;
  std::string token;
  int symbol = 0;
  while ((symbol = getc(taxid_file)) != EOF)
  {
    if (std::isspace(symbol) == 0)
    {
      token.push_back(static_cast<char>(symbol));
      continue;
    }
    if (not token.empty())
    {
      add(parse_taxid(token, filename, line_number));
      lines++;
      token.clear();
    }
    if (symbol == '\n')
    {
      ++line_number;
    }
  }
  if (not token.empty())
  {
    add(parse_taxid(token, filename, line_number));
    lines++;
  }

  //  fprintf(out, "Read %ld taxid's.\n", lines);
  static_cast<void>(lines);  // only read by the trace above
  static_cast<void>(fclose(taxid_file));  // an input file
}
