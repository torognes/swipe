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

#ifndef SWIPE_MATRICES_H
#define SWIPE_MATRICES_H

#include "basics.h"  // BYTE, WORD
#include "kernel_sizes.h"  // vector_bytes
#include <array>
#include <cassert>
#include <cstddef>  // std::size_t

struct Parameters;  // parameters.h

// the score matrices are 32 x 32, row-major (symbol codes 0 to 31)
constexpr std::size_t score_matrix_width = 32;

inline auto score_matrix_cell(std::size_t const row, std::size_t const column) -> std::size_t
{
  assert((row < score_matrix_width) and (column < score_matrix_width));
  return (row * score_matrix_width) + column;
}

// the score matrices of the search (matrices.cc): 32 x 32, aligned for
// the SIMD kernels, in the four score widths of the search stages, and
// the limits below which a 7-bit or 16-bit score is accepted
constexpr std::size_t score_matrix_size = score_matrix_width * score_matrix_width;

// the 63-bit score matrix (scores as long), as align() reads it
using ScoreMatrix63 = std::array<long, score_matrix_size>;

struct ScoreMatrices
{
  // the 7-bit and 16-bit scores (two's complement), as the kernels read them
  alignas(vector_bytes) std::array<BYTE, score_matrix_size> score_7 {{}};
  alignas(vector_bytes) std::array<BYTE, score_matrix_size> score_7t {{}};  // transposed
  alignas(vector_bytes) std::array<WORD, score_matrix_size> score_16 {{}};
  alignas(vector_bytes) ScoreMatrix63 score_63 {{}};
  long limit_7 = 0;  // SCORELIMIT_7
  long limit_16 = 0;  // SCORELIMIT_16
};

// the score matrices of the search (-M, or -r and -q for blastn), built
// once by main()
auto score_matrix_init(Parameters const & parameters) -> ScoreMatrices;

#endif  // SWIPE_MATRICES_H
