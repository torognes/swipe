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

#include "print_view.h"  // as_c_string, fprint, fprint_spaces
#include "fatal_allocator.h"  // Buffer
#include "span.h"  // make_span, Span
#include "symbol_type.h"  // query_is_nucleotide, query_is_translated, SymbolType
#include "view.h"  // View
#include "basics.h"  // byte_values, line_buffer_size
#include "fatal.h"  // fatal
#include "parameters.h"  // QueryStrands, searches_strand
#include "query.h"  // Query, QueryReaderPtr, query_init, query_read, ...
#include "strands.h"  // codon_length, StrandFrame, frame_index, last_reading_frame, ...
#include "symbols.h"  // nucleotide_codes, ntcompl, map_ncbi_aa, map_ncbi_nt16, ...
#include "translation.h"  // translation_table_size, revcompl, reverse_complement, translate_codons, ...
#include <algorithm>  // std::min, std::transform
#include <array>
#include <cassert>
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstdio>  // std::getc, EOF
#include <cstring>  // std::strcmp
#include <iterator>  // std::next
#include <string>
#include <utility>  // std::move

//   @   A   B   C   D   E   F   G   H   I   J   K   L   M   N   O
//   P   Q   R   S   T   U   V   W   X   Y   Z   [   \   ]   ^   |

std::array<signed char, byte_values> const map_sound {{
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15,
    16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, -1, -1, -1, -1, -1,
    -1, 27, 28, 29, 30, 31, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
  }};

std::array<signed char, byte_values> const map_ncbi_aa {{
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 25, -1, -1,  0, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1,  1,  2,  3,  4,  5,  6,  7,  8,  9, 27, 10, 11, 12, 13, 26,
    14, 15, 16, 17, 18, 24, 19, 20, 21, 22, 23, -1, -1, -1, -1, -1,
    -1,  1,  2,  3,  4,  5,  6,  7,  8,  9, 27, 10, 11, 12, 13, 26,
    14, 15, 16, 17, 18, 24, 19, 20, 21, 22, 23, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
  }};

std::array<signed char, byte_values> const map_ncbi_nt16 {{
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1,  1, 14,  2, 13, -1, -1,  4, 11, -1, -1, 12, -1,  3, 15, -1,
    -1, -1,  5,  6,  8,  8,  7,  9, -1, 10, -1, -1, -1, -1, -1, -1,
    -1,  1, 14,  2, 13, -1, -1,  4, 11, -1, -1, 12, -1,  3, 15, -1,
    -1, -1,  5,  6,  8,  8,  7,  9, -1, 10, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
    -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
  }};


std::array<char, nucleotide_codes> const ntcompl {{ 0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15 }};

std::array<char const *, gencode_count> const gencode_names {{
    "Standard Code",
    "Vertebrate Mitochondrial Code",
    "Yeast Mitochondrial Code",
    "Mold, Protozoan, and Coelenterate Mitochondrial Code and Mycoplasma/Spiroplasma Code",
    "Invertebrate Mitochondrial Code",
    "Ciliate, Dasycladacean and Hexamita Nuclear Code",
    nullptr,
    nullptr,
    "Echinoderm and Flatworm Mitochondrial Code",
    "Euplotid Nuclear Code",
    "Bacterial, Archaeal and Plant Plastid Code",
    "Alternative Yeast Nuclear Code",
    "Ascidian Mitochondrial Code",
    "Alternative Flatworm Mitochondrial Code",
    "Blepharisma Nuclear Code",
    "Chlorophycean Mitochondrial Code",
    nullptr,
    nullptr,
    nullptr,
    nullptr,
    "Trematode Mitochondrial Code",
    "Scenedesmus obliquus Mitochondrial Code",
    "Thraustochytrium Mitochondrial Code",
  }};

namespace {

std::array<char const *, 23> const code {{
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    nullptr,
    nullptr,
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
    "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    nullptr,
    nullptr,
    nullptr,
    nullptr,
    "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
  }};
  
std::array<char, 4> const remap {{ 2, 1, 3, 0 }};

}  // anonymous namespace
  
//                                   00000000001111111111222222222233
//                                   01234567890123456789012345678901
char const * const sym_ncbi_nt16  = "-acmgrsvtwyhkdbn################";
char const * const sym_ncbi_nt16u = "-ACMGRSVTWYHKDBN################";
char const * const sym_ncbi_aa    = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ####";
char const * const sym_sound      = "-ABCDEFGHIJKLMNOPQRSTUVWXYZabcde";

struct QueryReader
{
  SymbolType symtype {};
  char const * sym = nullptr;  // the symbols of the residues
  QueryStrands strands {};
  // the codon translation table of the genetic code of the query (-Q)
  std::array<char, translation_table_size> translation {{}};

  FILE * input = nullptr;  // the query file (stdin with "-")
  // next line of the query file, with its end-of-line character (an
  // empty string means the end of the file)
  std::string line;
};

namespace {

// read the next line of fp into line, whatever its length (KI-16,
// KI-17), including its end-of-line character; line is empty at the
// end of the file (or after a read error)
auto read_line(std::FILE * const fp, std::string & line) -> void
{
  line.clear();
  auto symbol = 0;
  while ((symbol = std::getc(fp)) != EOF)
    {
      line.push_back(static_cast<char>(symbol));
      if (symbol == '\n')
      {
	break;
      }
    }
}

// a line of white space only (spaces, tabs, line ending), not the end
// of the file (an empty line)
auto is_blank_line(std::string const & line) -> bool
{
  return (not line.empty()) and
    (line.find_first_not_of(" \t\r\n") == std::string::npos);
}

// a comment line, ignored wherever it is: it starts with ';' (the
// comment lines of the original FASTA format) or '#' (GitHub #21)
auto is_comment_line(std::string const & line) -> bool
{
  return (not line.empty()) and
    ((line.front() == ';') or (line.front() == '#'));
}

// the same for the query (-Q), into a buffer resized to fit
auto translate(View<char> const sequence, StrandFrame const where,
	       std::array<char, translation_table_size> const & table,
	       Buffer<char> & protein) -> long
{
  long const plen = (static_cast<long>(sequence.size()) - where.frame) / codon_length;
  assert(plen >= 0);
  protein.resize(1 + static_cast<std::size_t>(plen));
  return translate_codons(sequence, where, table, make_span(protein));
}

}  // anonymous namespace

auto query_init(char const * query_filename, SymbolType symbol_type, QueryStrands strands,
                long const query_gencode) -> QueryReaderPtr
{
  QueryReaderPtr reader(new QueryReader());

  if (strcmp(query_filename, "-") == 0)
  {
    reader->input = stdin;
  }
  else
  {
    reader->input = fopen(query_filename, "r");
  }

  if (reader->input == nullptr)
  {
    fatal("Cannot open query file.");
  }

  reader->symtype = symbol_type;
  reader->strands = strands;
  reader->translation = translation_table(query_gencode);

  if (reader->symtype == SymbolType::sound)
  {
    reader->sym = sym_sound;
  }
  else if ((reader->symtype == SymbolType::blastp) || (reader->symtype == SymbolType::tblastn))
  {
    reader->sym = sym_ncbi_aa;
  }
  else
  {
    reader->sym = sym_ncbi_nt16;
  }

  read_line(reader->input, reader->line);

  // skip empty lines at the beginning of the file (KI-18): an empty
  // first line was read as an empty query, and the rest of the file
  // was ignored
  // lines of white space are blank lines too, and comment lines are
  // skipped as well (KI-49)
  while (is_blank_line(reader->line) or is_comment_line(reader->line))
  {
    read_line(reader->input, reader->line);
  }

  // a query file is in FASTA format: its first line that is not blank
  // is a header line (KI-49). A FASTQ file (GitHub #18) or any other
  // file was read as a query without description, the characters
  // that are not sequence symbols being ignored
  if ((not reader->line.empty()) and (reader->line.front() != '>'))
  {
    fatal("Invalid query file: the first line must be a FASTA header (starting with '>').");
  }

  return reader;
}

namespace {

auto query_free(Query & query) -> void
{
  query.description.clear();

  // no sequence: no storage, null pointers, zero lengths
  query.nt.fill(sequence {nullptr, 0, Buffer<char>()});
  query.aa.fill(sequence {nullptr, 0, Buffer<char>()});
}

}  // anonymous namespace

auto QueryReaderDelete::operator()(QueryReader * const reader) const noexcept -> void
{
  if (reader->input != stdin)
  {
    static_cast<void>(fclose(reader->input));  // an input file
  }
  delete reader;
}

auto query_read(QueryReader & reader, Query & query) -> bool
{
  if (reader.line.empty())
  {
    return false;
  }

  query_free(query);
  query.symtype = reader.symtype;
  query.sym = reader.sym;

  // read description

  // the line up to its first null byte, without its line ending
  // (\n, or \r\n: KI-21)
  std::string header(reader.line, 0, reader.line.find('\0'));
  if ((not header.empty()) and (header.back() == '\n'))
  {
    header.pop_back();
  }
  if ((not header.empty()) and (header.back() == '\r'))
  {
    header.pop_back();
  }
  if (header[0] == '>')
  {
    query.description.assign(header, 1, std::string::npos);
    read_line(reader.input, reader.line);
  }
  else
  {
    query.description.clear();
  }

  auto size = line_buffer_size;
  Buffer<char> query_sequence(size);
  query_sequence[0] = 0;
  long query_length = 0;
 
  signed char const * map = nullptr;

  if (reader.symtype == SymbolType::sound)
  {
    map = map_sound.data();
  }
  else if ((reader.symtype == SymbolType::blastp) || (reader.symtype == SymbolType::tblastn))
  {
    map = map_ncbi_aa.data();
  }
  else
  {
    map = map_ncbi_nt16.data();
  }

  while((not reader.line.empty()) and (reader.line[0] != '>'))
  {
    // a comment line is not part of the sequence (KI-49): its symbols
    // were added to the query
    if (is_comment_line(reader.line))
    {
      read_line(reader.input, reader.line);
      continue;
    }
    // up to a NUL, as the loop over c_str() it replaces
    for (char const character : as_c_string(reader.line))
    {
      // bytes above 0x7f must not be negative indexes (KI-19)
      int const c = static_cast<unsigned char>(character);
      auto const symbol = map[c];
      if (symbol >= 0)
      {
	if (static_cast<std::size_t>(query_length) + 1 >= size)
	{
	  size += line_buffer_size;
	  query_sequence.resize(size);
	}
	query_sequence[static_cast<std::size_t>(query_length++)] = static_cast<char>(symbol);
      }
    }
    read_line(reader.input, reader.line);
  }
  query_sequence[static_cast<std::size_t>(query_length)] = 0;
    
  if (query_is_nucleotide(reader.symtype))
  {
    query.nt[0].storage = std::move(query_sequence);
    query.nt[0].seq = query.nt[0].storage.data();
    query.nt[0].len = query_length;

    if (searches_strand(reader.strands, 1))
    {
      //      printf("Reverse complement.\n");
      query.nt[1].storage = revcompl(query.nt[0].view());
      query.nt[1].seq = query.nt[1].storage.data();
      query.nt[1].len = query.nt[0].len;
    }
    
    if (query_is_translated(reader.symtype))
    {
      for (long s = plus_strand; s <= minus_strand; s++)
      {
	if (searches_strand(reader.strands, s))
	{
	  for (long f = 0; f <= last_reading_frame; f++)
	  {
	    struct sequence & frame_sequence = query.aa[frame_index(s, f)];
	    frame_sequence.len = translate(query.nt[0].view(), {s, f}, reader.translation, frame_sequence.storage);
	    frame_sequence.seq = frame_sequence.storage.data();
	  }
	}
      }
    }
  }
  else
  {
    query.aa[0].storage = std::move(query_sequence);
    query.aa[0].seq = query.aa[0].storage.data();
    query.aa[0].len = query_length;
  }

  return true;
}

auto reverse_complement(View<char> const sequence, Span<char> const complement) -> void
{
  assert(complement.size() > sequence.size());  // room for the NUL
  // the complements in reverse order, then a NUL
  auto * const end = std::transform(sequence.rbegin(), sequence.rend(), complement.begin(),
                                    [](char const nucleotide) -> char {
                                      return ntcompl[static_cast<std::size_t>(nucleotide)];
                                    });
  *end = 0;
}

auto revcompl(View<char> const sequence) -> Buffer<char>
{
  Buffer<char> rc_buffer(sequence.size() + 1);
  reverse_complement(sequence, make_span(rc_buffer));
  return rc_buffer;
}

namespace {

// the amino acid of an ambiguous codon: aa, the amino acid so far ('-':
// none yet), merged with x, the amino acid of one more of the codons it
// stands for: the same amino acid, B (a mix of B, D and N), Z (a mix of
// Z, E and Q), or X (any other mix)
auto merge_amino_acids(char const aa, char const x) -> char
{
  if (aa == '-')
  {
    return x;
  }
  if (aa == x)
  {
    return aa;
  }
  auto const is_b_or_d_or_n = [](char const symbol) -> bool {
    return (symbol == 'B') or (symbol == 'D') or (symbol == 'N');
  };
  auto const is_z_or_e_or_q = [](char const symbol) -> bool {
    return (symbol == 'Z') or (symbol == 'E') or (symbol == 'Q');
  };
  if (is_b_or_d_or_n(aa) and is_b_or_d_or_n(x))
  {
    return 'B';
  }
  if (is_z_or_e_or_q(aa) and is_z_or_e_or_q(x))
  {
    return 'Z';
  }
  return 'X';
}

}  // anonymous namespace

auto translation_table(long const tableno) -> std::array<char, translation_table_size>
{
  /* initialize translation table */

  std::array<char, translation_table_size> table {{}};

  constexpr long bases = 4;  // the codons are numbered in base 4
  for (std::size_t a = 0; a < nucleotide_codes; a++)
  {
    for (std::size_t b = 0; b < nucleotide_codes; b++)
    {
      for (std::size_t c = 0; c < nucleotide_codes; c++)
      {
	char aa = '-';
	for (long i = 0; i < bases; i++)
	{
	  for (long j = 0; j < bases; j++)
	  {
	    for (long k = 0; k < bases; k++)
	    {
	      if (((a & (1U << i)) != 0) && ((b & (1U << j)) != 0) && ((c & (1U << k)) != 0))
	      {
		long const codon = (remap[static_cast<std::size_t>(i)] * bases * bases) + (remap[static_cast<std::size_t>(j)] * bases) + remap[static_cast<std::size_t>(k)];
		char const x = code[static_cast<std::size_t>(tableno-1)][codon];
		aa = merge_amino_acids(aa, x);
	      }
	    }
	  }
	}

	if (aa == '-')
	{
	  aa = 'X';
	}

	table[(((a * nucleotide_codes) + b) * nucleotide_codes) + c] = static_cast<char>(map_ncbi_aa[static_cast<unsigned char>(aa)]);
      }
    }
  }

  return table;
}

auto translate_codons(View<char> const sequence,
		      StrandFrame const where,
		      std::array<char, translation_table_size> const & table,
		      Span<char> const prot) -> long
{
  auto const * const dna = sequence.data();
  auto const dlen = static_cast<long>(sequence.size());
  long const strand = where.strand;
  long const frame = where.frame;
  //  printf("dlen=%ld, strand=%ld, frame=%ld\n", dlen, strand, frame);

  long pos = 0;
  long ppos = 0;
  long const plen = (dlen - frame) / codon_length;
  assert(plen >= 0);
  assert(prot.size() > static_cast<std::size_t>(plen));  // room for the NUL

  if (strand == 0)
  {
    pos = frame;
    while(ppos < plen)
    {
      long c = dna[pos++];
      c <<= 4;
      c |= dna[pos++];
      c <<= 4;
      c |= dna[pos++];
      prot[static_cast<std::size_t>(ppos++)] = table[static_cast<std::size_t>(c)];
    }
  }
  else
  {
    pos = dlen - 1 - frame;
    while(ppos < plen)
    {
      long c = ntcompl[static_cast<std::size_t>(dna[pos--])];
      c <<= 4;
      c |= ntcompl[static_cast<std::size_t>(dna[pos--])];
      c <<= 4;
      c |= ntcompl[static_cast<std::size_t>(dna[pos--])];
      prot[static_cast<std::size_t>(ppos++)] = table[static_cast<std::size_t>(c)];
    }
  }

  prot[static_cast<std::size_t>(ppos)] = 0;
  return plen;
}



auto query_show(std::FILE * const out, Query const & query) -> void
{
  constexpr std::size_t linewidth = 60;
  for (std::size_t i=0; i<query.description.size(); i+=linewidth)
  {
    // at most linewidth characters, up to a NUL, left-aligned and
    // padded to linewidth (was "%-60.60s")
    auto const rest = as_c_string(std::next(query.description.c_str(), static_cast<std::ptrdiff_t>(i)));
    auto const text = rest.first(std::min(rest.size(), linewidth));
    if (i == 0)
    {
      fprint(out, "Query description: ");
    }
    else
    {
      fprint(out, "                   ");
    }
    fprint(out, text);
    fprint_spaces(out, linewidth - text.size());
    fprint(out, '\n');
  }

}

