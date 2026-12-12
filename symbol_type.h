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

#ifndef SWIPE_SYMBOL_TYPE_H
#define SWIPE_SYMBOL_TYPE_H

// symbol type of the search (option -p, --symtype): the query and
// database sequence types, and their translations
enum struct SymbolType : long
{
  blastn = 0,   // nucleotide query, nucleotide database
  blastp = 1,   // amino acid query, amino acid database
  blastx = 2,   // translated nucleotide query, amino acid database
  tblastn = 3,  // amino acid query, translated nucleotide database
  tblastx = 4,  // translated query, translated database
  sound = 5,     // sound codes
};

// the query is a nucleotide sequence (blastn, blastx, tblastx)
constexpr auto query_is_nucleotide(SymbolType const symbol_type) noexcept -> bool
{
  return (symbol_type == SymbolType::blastn) or
    (symbol_type == SymbolType::blastx) or (symbol_type == SymbolType::tblastx);
}

// the database sequences are nucleotide sequences (blastn, tblastn,
// tblastx)
constexpr auto database_is_nucleotide(SymbolType const symbol_type) noexcept -> bool
{
  return (symbol_type == SymbolType::blastn) or
    (symbol_type == SymbolType::tblastn) or (symbol_type == SymbolType::tblastx);
}

// the query is translated (blastx, tblastx)
constexpr auto query_is_translated(SymbolType const symbol_type) noexcept -> bool
{
  return (symbol_type == SymbolType::blastx) or (symbol_type == SymbolType::tblastx);
}

// the database sequences are translated (tblastn, tblastx)
constexpr auto database_is_translated(SymbolType const symbol_type) noexcept -> bool
{
  return (symbol_type == SymbolType::tblastn) or (symbol_type == SymbolType::tblastx);
}

// the query or the database sequences are translated (blastx,
// tblastn, tblastx)
constexpr auto is_translated_search(SymbolType const symbol_type) noexcept -> bool
{
  return query_is_translated(symbol_type) or database_is_translated(symbol_type);
}

#endif
