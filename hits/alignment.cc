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

#include "hits/alignment.h"
#include "decimal_digits.h"  // decimal::Buffer, decimal::to_decimal
#include "print_view.h"  // as_c_string, fprint, fprint_integer, fprint_spaces
#include "hits/hit_list.h"  // hits::hit_entry
#include "symbol_type.h"  // database_is_translated, query_is_translated, SymbolType
#include "view.h"  // View
#include "basics.h"  // decimal_base
#include "fatal.h"  // fatal
#include "matrices.h"  // ScoreMatrix63, score_matrix_cell
#include "parameters.h"  // Parameters
#include "strands.h"  // codon_length, frame_index, strand_index
#include "symbols.h"  // sym_ncbi_aa, sym_ncbi_nt16, sym_sound
#include <algorithm>  // std::transform
#include <array>
#include <cassert>
#include <cstddef>  // std::size_t
#include <cstdio>  // std::FILE
#include <cstdlib>  // std::strtol
#include <initializer_list>
#include <iterator>  // std::back_inserter, std::next
#include <string>

namespace hits {

namespace {

// the score of an aligned pair of residues (symbol codes)
auto pair_score(ScoreMatrix63 const & scores, char const query_symbol,
                char const db_symbol) -> long
{
  return scores[score_matrix_cell(static_cast<unsigned char>(query_symbol),
                                           static_cast<unsigned char>(db_symbol))];
}

constexpr std::size_t ALIGNLEN = 60;

// an operation of an alignment string: a letter (M, D, I; 0 ends the
// alignment) and its count
struct AlignmentOperation
{
  char op;
  long len;
};

// show_align(out): the alignment of a hit, in lines of ALIGNLEN columns
class AlignmentLines
{
public:
  explicit AlignmentLines(AlignedHit const & aligned) :
    hit(aligned), q_pos(aligned.q_align_start), d_pos(aligned.d_align_start) {}

  auto putalignop(std::FILE * out, AlignmentOperation const & operation) -> void;

private:
  AlignedHit hit;
  std::size_t line_pos = 0;
  long q_start = 0;
  long d_start = 0;
  long q_pos = 0;
  long d_pos = 0;
  std::array<char, ALIGNLEN + 1> q_line {{}};
  std::array<char, ALIGNLEN + 1> a_line {{}};
  std::array<char, ALIGNLEN + 1> d_line {{}};
};

auto AlignmentLines::putalignop(std::FILE * const out, AlignmentOperation const & operation) -> void
{
  char const c = operation.op;
  long const len = operation.len;

  long count = len;
  while(count != 0)
  {
    if (line_pos == 0)
    {
      q_start = q_pos;
      d_start = d_pos;
    }

    char qs = 0;
    char ds = 0;

    switch(c)
    {
    case 'M':
      qs = hit.q_seq[q_pos++];
      ds = hit.d_seq[d_pos++];
      q_line[line_pos] = hit.sym[static_cast<int>(qs)];
      if (hit.symtype == SymbolType::blastn)
      {
	a_line[line_pos] = (qs == ds) ? '|' : ' ';
      }
      else
      {
	a_line[line_pos] = (qs == ds) ? hit.sym[static_cast<int>(qs)] : 
	  (pair_score(*hit.scores, qs, ds) > 0 ? '+' : ' ');
      }
      d_line[line_pos] = hit.sym[static_cast<int>(ds)];
      line_pos++;
      break;

    case 'D':
      qs = hit.q_seq[q_pos++];
      q_line[line_pos] = hit.sym[static_cast<int>(qs)];
      a_line[line_pos] = ' ';
      d_line[line_pos] = '-';
      line_pos++;
      break;

    case 'I':
      ds = hit.d_seq[d_pos++];
      q_line[line_pos] = '-';
      a_line[line_pos] = ' ';
      d_line[line_pos] = hit.sym[static_cast<int>(ds)];
      line_pos++;
      break;
    default:
      break;
    }

    if ((line_pos == ALIGNLEN) || ((c == 0) && (line_pos > 0)))
    {
      // print alignment lines

      q_line[line_pos] = 0;
      a_line[line_pos] = 0;
      d_line[line_pos] = 0;

      long q1 = q_start + 1;
      long q2 = q_pos;

      long d1 = d_start + 1;
      long d2 = d_pos;

      if ((hit.symtype == SymbolType::blastn) && (hit.d_strand != 0))
      {
	d1 = hit.d_len - d1 + 1;
	d2 = hit.d_len - d2 + 1;
      }

      if (query_is_translated(hit.symtype))
      {
	if (hit.q_strand != 0)
	{
	  q1 = hit.q_len_nt - (codon_length * q_start) - hit.q_frame;
	  q2 = hit.q_len_nt - (codon_length * q_pos) - hit.q_frame + 1;
	}
	else
	{
	  q1 = (codon_length * q_start) + hit.q_frame + 1;
	  q2 = (codon_length * q_pos) + hit.q_frame;
	}
      }
      
      if (database_is_translated(hit.symtype))
      {
	if (hit.d_strand != 0)
	{
	  d1 = hit.d_len_nt - (codon_length * d_start) - hit.d_frame;
	  d2 = hit.d_len_nt - (codon_length * d_pos) - hit.d_frame + 1;
	}
	else
	{
	  d1 = (codon_length * d_start) + hit.d_frame + 1;
	  d2 = (codon_length * d_pos) + hit.d_frame;
	}
      }

      fprint(out, "\n");
      // positions right-aligned on poswidth columns (was "%*ld")
      assert(hit.poswidth > 0);
      auto const width = static_cast<std::size_t>(hit.poswidth);
      fprint(out, "Query: ");
      fprint_integer(out, q1, width);
      fprint(out, ' ');
      fprint(out, as_c_string(q_line.data()));
      fprint(out, ' ');
      fprint_integer(out, q2);
      fprint(out, '\n');
      fprint(out, "       ");
      fprint_spaces(out, width);
      fprint(out, ' ');
      fprint(out, as_c_string(a_line.data()));
      fprint(out, '\n');
      fprint(out, "Sbjct: ");
      fprint_integer(out, d1, width);
      fprint(out, ' ');
      fprint(out, as_c_string(d_line.data()));
      fprint(out, ' ');
      fprint_integer(out, d2);
      fprint(out, '\n');

      line_pos = 0;
    }

    count--;
  }
}

// one operation of an alignment string ("M12D3...", align.cc): its
// letter and its count; the cursor moves past the count's digits
auto next_operation(char const * & cursor) -> AlignmentOperation
{
  AlignmentOperation operation {0, 0};
  operation.op = *cursor;
  cursor = std::next(cursor);
  char * end = nullptr;
  operation.len = std::strtol(cursor, & end, decimal_base);
  cursor = end;
  return operation;
}

// function(operation) for each operation of an alignment string, in
// order
template <typename Function>
auto for_each_operation(char const * const alignment, Function const & function) -> void
{
  auto const * cursor = alignment;
  while ((*cursor) != 0)
  {
    function(next_operation(cursor));
  }
}

}  // anonymous namespace

auto aligned_hit(Parameters const & parameters, ScoreMatrix63 const & scores,
                 QueryResults const & results, long const i) -> AlignedHit
{
  auto const & hit_list = results.hits;
  auto const & query = results.query;
  auto const & entry = hit_entry(hit_list, i);
  AlignedHit hit;
  hit.symtype = parameters.symtype;
  hit.scores = &scores;
  hit.alignment = entry.alignment.c_str();
  hit.q_align_start = entry.align_q_start;
  hit.d_align_start = entry.align_d_start;
  hit.q_strand = entry.qstrand;
  hit.q_frame = entry.qframe;
  hit.d_strand = entry.dstrand;
  hit.d_frame = entry.dframe;
  
  if (parameters.symtype == SymbolType::blastn)
  {
    // hits of the reverse complement of the query are entered on the
    // reverse strand of the database sequence (reported_strands())
    assert(hit.q_strand == 0);
    hit.sym = sym_ncbi_nt16;
    hit.q_seq = query.nt[strand_index(hit.q_strand)].seq;
    hit.q_len = query.nt[strand_index(hit.q_strand)].len;
  }
  else if (parameters.symtype == SymbolType::sound)
  {
    hit.sym = sym_sound;
    hit.q_seq = query.aa[0].seq;
    hit.q_len = query.aa[0].len;
  }
  else
  {
    hit.sym = sym_ncbi_aa;
    hit.q_seq = query.aa[frame_index(hit.q_strand, hit.q_frame)].seq;
    hit.q_len = query.aa[frame_index(hit.q_strand, hit.q_frame)].len;
    hit.q_len_nt = query.nt[0].len;
    hit.d_len_nt = entry.dlennt;
  }

  hit.d_seq = entry.dseq.data();
  hit.d_len = entry.dlen;

  /* calculate first and last alignment positions for display */

  hit.q_first = entry.align_q_start;
  hit.q_last = entry.align_q_end;
  hit.d_first = entry.align_d_start;
  hit.d_last = entry.align_d_end;
  
  if (parameters.symtype == SymbolType::blastn)
  {
    if (hit.q_strand != 0)
    {
      hit.q_first = hit.q_len - 1 - hit.q_first;
      hit.q_last = hit.q_len - 1 - hit.q_last;
    }

    if (hit.d_strand != 0)
    {
      hit.d_first = hit.d_len - 1 - hit.d_first;
      hit.d_last = hit.d_len - 1 - hit.d_last;
    }
  }
  
  if (query_is_translated(parameters.symtype))
  {
    if (hit.q_strand != 0)
    {
      hit.q_first = query.nt[0].len - 1 - (codon_length * hit.q_first) - hit.q_frame;
      hit.q_last = query.nt[0].len - 1 - (codon_length * hit.q_last) - hit.q_frame - (codon_length - 1);
    }
    else
    {
      hit.q_first = (codon_length * hit.q_first) + hit.q_frame;
      hit.q_last = (codon_length * hit.q_last) + hit.q_frame + (codon_length - 1);
    }
  }
  
  if (database_is_translated(parameters.symtype))
  {
    if (hit.d_strand != 0)
    {
      hit.d_first = hit.d_len_nt - 1 - (codon_length * hit.d_first) - hit.d_frame;
      hit.d_last = hit.d_len_nt - 1 - (codon_length * hit.d_last) - hit.d_frame - (codon_length - 1);
    }
    else
    {
      hit.d_first = (codon_length * hit.d_first) + hit.d_frame;
      hit.d_last = (codon_length * hit.d_last) + hit.d_frame + (codon_length - 1);
    }
  }

  hit.q_first++;
  hit.q_last++;
  hit.d_first++;
  hit.d_last++;

  long const maxqpos = hit.q_first > hit.q_last ? hit.q_first : hit.q_last; 
  long const maxdpos = hit.d_first > hit.d_last ? hit.d_first : hit.d_last; 
  long const maxpos = maxqpos > maxdpos ? maxqpos : maxdpos;
  decimal::Buffer buffer {{}};
  hit.poswidth = static_cast<int>(decimal::to_decimal(buffer, maxpos).size());

  return hit;
}

auto show_align(std::FILE * const out, AlignedHit const & hit) -> void
{
  AlignmentLines lines(hit);
  
  for_each_operation(hit.alignment, [&lines, out](AlignmentOperation const & operation) -> void
  {
    lines.putalignop(out, operation);
  });
  
  lines.putalignop(out, {0, 1});
}

auto whole_align(AlignedHit const & hit) -> WholeAlignment
{
  WholeAlignment alignment;
  auto & counts = alignment.counts;
  auto & qline = alignment.qline;
  auto & aline = alignment.aline;
  auto & dline = alignment.dline;

  long al = 0;
  for_each_operation(hit.alignment, [&al](AlignmentOperation const & operation) -> void
  {
    al += operation.len;
  });

  for (auto * line : {&qline, &aline, &dline})
  {
    line->reserve(static_cast<std::size_t>(al));
  }
  
  long q_pos = hit.q_align_start;
  long d_pos = hit.d_align_start;

  // the symbols of len residues of a sequence from pos, appended to a line
  auto const append_symbols = [&hit](std::string & line, char const * const sequence,
                                     long const pos, long const len) -> void
  {
    auto const residues = View<char>{std::next(sequence, pos), static_cast<std::size_t>(len)};
    std::transform(residues.begin(), residues.end(), std::back_inserter(line),
                   [&hit](char const residue) -> char
                   {
                     return hit.sym[static_cast<int>(residue)];
                   });
  };
  
  for_each_operation(hit.alignment, [&](AlignmentOperation const & operation) -> void
  {
    char const op = operation.op;
    long const len = operation.len;
    
    counts.aligned += len;
    if (op == 'D')
    {
      append_symbols(qline, hit.q_seq, q_pos, len);
      aline.append(static_cast<std::size_t>(len), ' ');
      dline.append(static_cast<std::size_t>(len), '-');
      q_pos += len;
      counts.gaps += 1;
      counts.indels += len;
    }
    else if (op == 'I')
    {
      qline.append(static_cast<std::size_t>(len), '-');
      aline.append(static_cast<std::size_t>(len), ' ');
      append_symbols(dline, hit.d_seq, d_pos, len);
      d_pos += len;
      counts.gaps += 1;
      counts.indels += len;
    }
    else if (op == 'M')
    {
      for(long j=0; j<len; j++)
      {
	char const qs = hit.q_seq[q_pos++];
	char const ds = hit.d_seq[d_pos++];
	qline += hit.sym[static_cast<int>(qs)];
	if (qs == ds)
	{
	  aline += '|';
	  counts.identities++;
	  counts.positives++;
	}
	else if (pair_score(*hit.scores, qs, ds) > 0)
	{
	  aline += '+';
	  counts.positives++;
	}
	else
	{
	  aline += ' ';
	}
	dline += hit.sym[static_cast<int>(ds)];
      }
    }
    else
    {
      fatal("Illegal alignment string.");
    }
  });

  return alignment;
}

auto count_align(AlignedHit const & hit) -> AlignmentCounts
{
  AlignmentCounts counts;
  
  long q_pos = hit.q_align_start;
  long d_pos = hit.d_align_start;
  
  for_each_operation(hit.alignment, [&](AlignmentOperation const & operation) -> void
  {
    char const op = operation.op;
    long const len = operation.len;
    
    counts.aligned += len;
    if (op == 'D')
    {
      counts.gaps += 1;
      counts.indels += len;
      q_pos += len;
    }
    else if (op == 'I')
    {
      counts.gaps += 1;
      counts.indels += len;
      d_pos += len;
    }
    else
    {
      for(long j=0; j<len; j++)
      {
	char const qs = hit.q_seq[q_pos++];
	char const ds = hit.d_seq[d_pos++];
	if (qs == ds)
	{
	  counts.identities++;
	  counts.positives++;
	}
	else if (pair_score(*hit.scores, qs, ds) > 0)
	{
	  counts.positives++;
	}
      }
    }
  });
  return counts;
}

}  // namespace hits
