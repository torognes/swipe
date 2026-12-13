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

#ifndef SWIPE_ASNPARSE_H
#define SWIPE_ASNPARSE_H

#include "parameters.h"  // GiNumbers, TaxidInfo
#include "view.h"  // View
#include <climits>  // LONG_MAX
#include <cstdio>  // std::FILE
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>

struct TaxidFilter;  // taxid_filter.h

struct asnparse_info;

// a header parser (asnparse.cc), owned by a Parser
struct ParserDelete
{
  auto operator()(asnparse_info * parser) const noexcept -> void;
};

using Parser = std::unique_ptr<asnparse_info, ParserDelete>;

auto parser_create(TaxidInfo show_taxid) -> Parser;

// XML outputs: the five special characters are escaped (KI-27)
enum struct Escaping : int { none, xml };

// deflines: whole, or only their identifier (up to the first space)
enum struct DeflineText : int { identifier, full };

// how parse_header() and blastdb::showheader() print the deflines of a
// database sequence (the defaults: the first defline, whole, on one
// line, neither truncated nor padded)
struct HeaderLayout
{
  GiNumbers show_gis = GiNumbers::hidden;  // shown: the gi numbers (-I)
  long indent = 0;  // continuation lines, when maxdeflines > 1
  long maxlen = 0;  // truncated after maxlen characters (0: never)
  long linelen = LONG_MAX;  // wrapped and padded to linelen (LONG_MAX: never)
  long maxdeflines = 1;  // more than one: one defline per line
  DeflineText text = DeflineText::full;
  Escaping escaping = Escaping::none;
};

auto parse_header(std::FILE * out, asnparse_info & p, View<char> header, long memb,
		  TaxidFilter const & taxids, HeaderLayout const & layout) -> void;

// the deflines of a header that pass the membership and taxid filters
auto parse_getdeflines(asnparse_info & p, View<char> header, long memb, TaxidFilter const & taxids, GiNumbers show_gis) -> std::vector<std::string>;

auto parse_getdeflinecount(asnparse_info & p, View<char> header,
                           long memb, TaxidFilter const & taxids) -> long;

#endif  // SWIPE_ASNPARSE_H
