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

#ifndef SWIPE_STRANDS_H
#define SWIPE_STRANDS_H

#include <cassert>
#include <cstddef>  // std::size_t

// the strands of a nucleotide sequence, as numbered in the strand
// fields of hits and sequence entries
constexpr long plus_strand = 0;
constexpr long minus_strand = 1;

// the mark of a strand in the outputs: '+' (plus) or '-' (minus)
inline auto strand_sign(long const strand) noexcept -> char
{
  return (strand != plus_strand) ? '-' : '+';
}

// a nucleotide sequence has two strands, each translated in three
// reading frames
constexpr std::size_t strand_count = 2;
constexpr std::size_t frames_per_strand = 3;
constexpr std::size_t frame_count = strand_count * frames_per_strand;

// the last reading frame of a strand (frames are numbered from 0)
constexpr long last_reading_frame = static_cast<long>(frames_per_strand) - 1;

// the nucleotides of a codon (one amino acid of a translated sequence)
constexpr long codon_length = 3;

// the index of a query strand (0: plus, 1: minus), and of a frame of a
// translated query or of its search tables: (3 x strand) + frame
inline auto strand_index(long const strand) -> std::size_t
{
  assert((strand >= 0) and (static_cast<std::size_t>(strand) < strand_count));
  return static_cast<std::size_t>(strand);
}

inline auto frame_index(long const strand, long const frame) -> std::size_t
{
  assert((frame >= 0) and (static_cast<std::size_t>(frame) < frames_per_strand));
  return (frames_per_strand * strand_index(strand)) + static_cast<std::size_t>(frame);
}

// a strand (0: plus, 1: minus) and a reading frame (0 to 2, or
// untranslated_frame) of a nucleotide sequence
struct StrandFrame
{
  long strand;
  long frame;
};

// a database sequence and the strand and frame to search, packed in
// one entry of the sequence lists of the search and alignment threads
// and of the kernels: seqno << 3 | strand << 2 | frame
struct SequenceEntry
{
  long seqno;
  StrandFrame where;
};

constexpr long entry_frame_bits = 2;  // frames 0 to 2
constexpr long entry_strand_bits = 1;  // strands 0 and 1
constexpr long entry_strand_shift = entry_frame_bits;
constexpr long entry_seqno_shift = entry_frame_bits + entry_strand_bits;
constexpr long entry_frame_mask = (1L << entry_frame_bits) - 1;
constexpr long entry_strand_mask = (1L << entry_strand_bits) - 1;
static_assert(entry_frame_mask >= static_cast<long>(frames_per_strand) - 1, "the frames fit");
static_assert(entry_strand_mask >= static_cast<long>(strand_count) - 1, "the strands fit");

constexpr auto pack_entry(SequenceEntry const & entry) -> long
{
  return (entry.seqno << entry_seqno_shift)
    | (entry.where.strand << entry_strand_shift)
    | entry.where.frame;
}

constexpr auto entry_seqno(long const entry) -> long
{
  return entry >> entry_seqno_shift;
}

constexpr auto entry_where(long const entry) -> StrandFrame
{
  return StrandFrame{(entry >> entry_strand_shift) & entry_strand_mask,
                     entry & entry_frame_mask};
}

constexpr auto unpack_entry(long const entry) -> SequenceEntry
{
  return SequenceEntry{entry_seqno(entry), entry_where(entry)};
}

#endif  // SWIPE_STRANDS_H
