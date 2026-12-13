/* ===========================================================================
 *
 *                            PUBLIC DOMAIN NOTICE
 *               National Center for Biotechnology Information
 *
 *  This software/database is a "United States Government Work" under the
 *  terms of the United States Copyright Act.  It was written as part of
 *  the author's official duties as a United States Government employee and
 *  thus cannot be copyrighted.  This software/database is freely available
 *  to the public for use. The National Library of Medicine and the U.S.
 *  Government have not placed any restriction on its use or reproduction.
 *
 *  Although all reasonable efforts have been taken to ensure the accuracy
 *  and reliability of the software and data, the NLM and the U.S.
 *  Government do not and cannot warrant the performance or results that
 *  may be obtained by using this software or data. The NLM and the U.S.
 *  Government disclaim all warranties, express or implied, including
 *  warranties of performance, merchantability or fitness for any particular
 *  purpose.
 *
 *  Please cite the author in any work or product based on this material.
 *
 * ===========================================================================*/

// swipe: compiled as its own translation unit (it was #included by
// stats.cc); the NCBI names used below
#include "swipe.h"
#include "ignore_case.h"  // equal_ignoring_case
#include "blastkar_partial.h"  // array_of_8, BlastnTables
#include "view.h"  // make_view, View
#include <algorithm>  // std::find_if, std::max
#include <array>
#include <cmath>  // std::ceil, std::log, std::sqrt
#include <cstdint>  // std::int32_t, std::int64_t

// the NCBI integer types: 4 and 8 bytes
using Int4 = std::int32_t;
using Int8 = std::int64_t;
using Nlm_FloatHi = double;

constexpr Int4 BLAST_MATRIX_NOMINAL = 0;
constexpr Int4 BLAST_MATRIX_BEST = 1;
constexpr Int4 INT2_MAX = 32767;



/**************************************************************************************

How the statistical parameters for the matrices are stored:
-----------------------------------------------------------
They parameters are stored in a two-dimensional array FloatHi (i.e., 
doubles, which has as it's first dimensions the number of different 
gap existence and extension combinations and as it's second dimension 8.
The eight different columns specify:

1.) gap existence penalty (INT2_MAX denotes infinite).
2.) gap extension penalty (INT2_MAX denotes infinite).
3.) decline to align penalty (INT2_MAX denotes infinite).
4.) Lambda
5.) K
6.) H
7.) alpha
8.) beta

(Items 4-8 are explained in:
Altschul SF, Bundschuh R, Olsen R, Hwa T.
The estimation of statistical parameters for local alignment score distributions.
Nucleic Acids Res. 2001 Jan 15;29(2):351-61.).

Take BLOSUM45 (below) as an example.  Currently (5/17/02) there are
14 different allowed combinations (specified by "#define BLOSUM45_VALUES_MAX 14").
The first row in the array "blosum45_values" has INT2_MAX (i.e., 32767) for gap 
existence, extension, and decline-to-align penalties.  For all practical purposes
this value is large enough to be infinite, so the alignments will be ungapped.
BLAST may also use this value (INT2_MAX) as a signal to skip gapping, so a
different value should not be used if the intent is to have gapless extensions.
The next row is for the gap existence penalty 13 and the extension penalty 3.
The decline-to-align penalty is only supported in a few cases, so it is normally
set to INT2_MAX.


How to add a new matrix to blastkar.c:
--------------------------------------
To add a new matrix to blastkar.c it is necessary to complete 
four steps.  As an example consider adding the matrix
called TESTMATRIX

1.) add a define specifying how many different existence and extensions
penalties are allowed, so it would be necessary to add the line:

#define TESTMATRIX_VALUES_MAX 14

if 14 values were to be allowed.

2.) add a two-dimensional array to contain the statistical parameters:

static Nlm_FloatHi testmatrix_values[TESTMATRIX_VALUES_MAX][8] ={ ...

3.) add a "prefs" array that should hint about the "optimal" 
gap existence and extension penalties:

static Int4 testmatrix_prefs[TESTMATRIX_VALUES_MAX] = {
BLAST_MATRIX_NOMINAL,
...
};

4.) Go to the function BlastLoadMatrixValues (in this file) and
add two lines before the return at the end of the function: 

        matrix_info = MatrixInfoNew("TESTMATRIX", testmatrix_values, testmatrix_prefs, TESTMATRIX_VALUES_MAX);
        ValNodeAddPointer(&retval, 0, matrix_info);



***************************************************************************************/


	
	

constexpr Int4 BLOSUM45_VALUES_MAX = 14;
static std::array<array_of_8, BLOSUM45_VALUES_MAX> const blosum45_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.2291, 0.0924, 0.2514, 0.9113, -5.7},
    {13, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.207, 0.049, 0.14, 1.5, -22},
    {12, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.199, 0.039, 0.11, 1.8, -34},
    {11, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.190, 0.031, 0.095, 2.0, -38},
    {10, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.179, 0.023, 0.075, 2.4, -51},
    {16, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.210, 0.051, 0.14, 1.5, -24},
    {15, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.203, 0.041, 0.12, 1.7, -31},
    {14, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.195, 0.032, 0.10, 1.9, -36},
    {13, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.185, 0.024, 0.084, 2.2, -45},
    {12, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.171, 0.016, 0.061, 2.8, -65},
    {19, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.205, 0.040, 0.11, 1.9, -43},
    {18, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.198, 0.032, 0.10, 2.0, -43},
    {17, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.189, 0.024, 0.079, 2.4, -57},
    {16, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.176, 0.016, 0.063, 2.8, -67},
}};

static std::array<Int4, BLOSUM45_VALUES_MAX> const blosum45_prefs {{
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
}};


constexpr Int4 BLOSUM50_VALUES_MAX = 16;
static std::array<array_of_8, BLOSUM50_VALUES_MAX> const blosum50_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.2318, 0.112, 0.3362, 0.6895, -4.0},
    {13, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.212, 0.063, 0.19, 1.1, -16},
    {12, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.206, 0.055, 0.17, 1.2, -18},
    {11, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.197, 0.042, 0.14, 1.4, -25},
    {10, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.186, 0.031, 0.11, 1.7, -34},
    {9, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.172, 0.022, 0.082, 2.1, -48},
    {16, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.215, 0.066, 0.20, 1.05, -15},
    {15, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.210, 0.058, 0.17, 1.2, -20},
    {14, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.202, 0.045, 0.14, 1.4, -27},
    {13, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.193, 0.035, 0.12, 1.6, -32},
    {12, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.181, 0.025, 0.095, 1.9, -41},
    {19, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.212, 0.057, 0.18, 1.2, -21},
    {18, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.207, 0.050, 0.15, 1.4, -28},
    {17, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.198, 0.037, 0.12, 1.6, -33},
    {16, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.186, 0.025, 0.10, 1.9, -42},
    {15, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.171, 0.015, 0.063, 2.7, -76},
}};

static std::array<Int4, BLOSUM50_VALUES_MAX> const blosum50_prefs {{
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
}};

constexpr Int4 BLOSUM62_VALUES_MAX = 12;
static std::array<array_of_8, BLOSUM62_VALUES_MAX> const blosum62_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.3176, 0.134, 0.4012, 0.7916, -3.2},
    {11, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.297, 0.082, 0.27, 1.1, -10},
    {10, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.291, 0.075, 0.23, 1.3, -15},
    {9, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.279, 0.058, 0.19, 1.5, -19},
    {8, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.264, 0.045, 0.15, 1.8, -26},
    {7, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.239, 0.027, 0.10, 2.5, -46},
    {6, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.201, 0.012, 0.061, 3.3, -58},
    {13, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.292, 0.071, 0.23, 1.2, -11},
    {12, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.283, 0.059, 0.19, 1.5, -19},
    {11, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.267, 0.041, 0.14, 1.9, -30},
    {10, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.243, 0.024, 0.10, 2.5, -44},
    {9, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.206, 0.010, 0.052, 4.0, -87},
}};

static std::array<Int4, BLOSUM62_VALUES_MAX> const blosum62_prefs {{
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_BEST,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
}};


constexpr Int4 BLOSUM80_VALUES_MAX = 10;
static std::array<array_of_8, BLOSUM80_VALUES_MAX> const blosum80_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.3430, 0.177, 0.6568, 0.5222, -1.6},
    {25, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.342, 0.17, 0.66, 0.52, -1.6},
    {13, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.336, 0.15, 0.57, 0.59, -3},
    {9, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.319, 0.11, 0.42, 0.76, -6},
    {8, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.308, 0.090, 0.35, 0.89, -9},
    {7, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.293, 0.070, 0.27, 1.1, -14},
    {6, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.268, 0.045, 0.19, 1.4, -19},
    {11, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.314, 0.095, 0.35, 0.90, -9},
    {10, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.299, 0.071, 0.27, 1.1, -14},
    {9, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.279, 0.048, 0.20, 1.4, -19},
}};

static std::array<Int4, BLOSUM80_VALUES_MAX> const blosum80_prefs {{
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_BEST,
    BLAST_MATRIX_NOMINAL,
}};

constexpr Int4 BLOSUM90_VALUES_MAX = 8;
static std::array<array_of_8, BLOSUM90_VALUES_MAX> const blosum90_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.3346, 0.190, 0.7547, 0.4434, -1.4},
    {9, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.310, 0.12, 0.46, 0.67, -6},
    {8, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.300, 0.099, 0.39, 0.76, -7},
    {7, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.283, 0.072, 0.30, 0.93, -11},
    {6, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.259, 0.048, 0.22, 1.2, -16},
    {11, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.302, 0.093, 0.39, 0.78, -8},
    {10, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.290, 0.075, 0.28, 1.04, -15},
    {9, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.265, 0.044, 0.20, 1.3, -19},
}};

static std::array<Int4, BLOSUM90_VALUES_MAX> const blosum90_prefs {{
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_NOMINAL,
	BLAST_MATRIX_BEST,
	BLAST_MATRIX_NOMINAL,
}};

constexpr Int4 PAM250_VALUES_MAX = 16;
static std::array<array_of_8, PAM250_VALUES_MAX> const pam250_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.2252, 0.0868, 0.2223, 0.98, -5.0},
    {15, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.205, 0.049, 0.13, 1.6, -23},
    {14, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.200, 0.043, 0.12, 1.7, -26},
    {13, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.194, 0.036, 0.10, 1.9, -31},
    {12, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.186, 0.029, 0.085, 2.2, -41},
    {11, 3, static_cast<Nlm_FloatHi>(INT2_MAX), 0.174, 0.020, 0.070, 2.5, -48},
    {17, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.204, 0.047, 0.12, 1.7, -28},
    {16, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.198, 0.038, 0.11, 1.8, -29},
    {15, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.191, 0.031, 0.087, 2.2, -44},
    {14, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.182, 0.024, 0.073, 2.5, -53},
    {13, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.171, 0.017, 0.059, 2.9, -64},
    {21, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.205, 0.045, 0.11, 1.8, -34},
    {20, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.199, 0.037, 0.10, 1.9, -35},
    {19, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.192, 0.029, 0.083, 2.3, -52},
    {18, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.183, 0.021, 0.070, 2.6, -60},
    {17, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.171, 0.014, 0.052, 3.3, -86},
}};

static std::array<Int4, PAM250_VALUES_MAX> const pam250_prefs {{
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
}};

constexpr Int4 PAM30_VALUES_MAX = 7;
static std::array<array_of_8, PAM30_VALUES_MAX> const pam30_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.3400, 0.283, 1.754, 0.1938, -0.3},
    {7, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.305, 0.15, 0.87, 0.35, -3},
    {6, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.287, 0.11, 0.68, 0.42, -4},
    {5, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.264, 0.079, 0.45, 0.59, -7},
    {10, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.309, 0.15, 0.88, 0.35, -3},
    {9, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.294, 0.11, 0.61, 0.48, -6},
    {8, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.270, 0.072, 0.40, 0.68, -10},
}};

static std::array<Int4, PAM30_VALUES_MAX> const pam30_prefs {{
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
}};


constexpr Int4 PAM70_VALUES_MAX = 7;
static std::array<array_of_8, PAM70_VALUES_MAX> const pam70_values {{
    {static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), static_cast<Nlm_FloatHi>(INT2_MAX), 0.3345, 0.229, 1.029, 0.3250,   -0.7},
    {8, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.301, 0.12, 0.54, 0.56, -5},
    {7, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.286, 0.093, 0.43, 0.67, -7},
    {6, 2, static_cast<Nlm_FloatHi>(INT2_MAX), 0.264, 0.064, 0.29, 0.90, -12},
    {11, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.305, 0.12, 0.52, 0.59, -6},
    {10, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.291, 0.091, 0.41, 0.71, -9},
    {9, 1, static_cast<Nlm_FloatHi>(INT2_MAX), 0.270, 0.060, 0.28, 0.97, -14},
}};

static std::array<Int4, PAM70_VALUES_MAX> const pam70_prefs {{
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
}};


/** Supported substitution and gap costs with corresponding quality values
 * for nucleotide sequence comparisons.
 * NB: the values 0 and 0 for the gap costs are treated as the defaults used for
 * the greedy gapped extension, i.e.
 * gap opening = 0,
 * gap extension = 1/2 match - mismatch.
 *
 * The fields are:
 *
 * 1. Gap opening cost,
 * 2. Gap extension cost,
 * 3. Lambda,
 * 4. K,
 * 5. H,
 * 6. Alpha,
 * 7. Beta,
 * 8. Theta
 */

/** Karlin-Altschul parameter values for substitution scores 1 and -5. */
static std::array<array_of_8, 2> const blastn_values_1_5 {{
  { 0, 0, 1.39, 0.747, 1.38, 1.00,  0, 100 },
  { 3, 3, 1.39, 0.747, 1.38, 1.00,  0, 100 },
}};

/** Karlin-Altschul parameter values for substitution scores 1 and -4. */
static std::array<array_of_8, 5> const blastn_values_1_4 {{
  { 0, 0, 1.383, 0.738, 1.36, 1.02,  0, 100 },
  { 1, 2,  1.36,  0.67,  1.2,  1.1,  0,  98 },
  { 0, 2,  1.26,  0.43, 0.90,  1.4, -1,  91 },
  { 2, 1,  1.35,  0.61,  1.1,  1.2, -1,  98 },
  { 1, 1,  1.22,  0.35, 0.72,  1.7, -3,  88 },
}};

/** Karlin-Altschul parameter values for substitution scores 2 and -7.
 * These parameters can only be applied to even scores. Any odd score must be
 * rounded down to the nearest even number before calculating the e-value.
 */
static std::array<array_of_8, 5> const blastn_values_2_7 {{
  { 0, 0,  0.69, 0.73, 1.34, 0.515,  0, 100 },
  { 2, 4,  0.68, 0.67,  1.2,  0.55,  0,  99 },
  { 0, 4,  0.63, 0.43, 0.90,   0.7, -1,  91 },
  { 4, 2, 0.675, 0.62,  1.1,   0.6, -1,  98 },
  { 2, 2,  0.61, 0.35, 0.72,   1.7, -3,  88 },
}};

/** Karlin-Altschul parameter values for substitution scores 1 and -3. */
static std::array<array_of_8, 6> const blastn_values_1_3 {{
  { 0, 0, 1.374, 0.711, 1.31, 1.05,  0, 100 },
  { 2, 2,  1.37,  0.70,  1.2,  1.1,  0,  99 },
  { 1, 2,  1.35,  0.64,  1.1,  1.2, -1,  98 },
  { 0, 2,  1.25,  0.42, 0.83,  1.5, -2,  91 },
  { 2, 1,  1.34,  0.60,  1.1,  1.2, -1,  97 },
  { 1, 1,  1.21,  0.34, 0.71,  1.7, -2,  88 },
}};

/** Karlin-Altschul parameter values for substitution scores 2 and -5.
 * These parameters can only be applied to even scores. Any odd score must be
 * rounded down to the nearest even number before calculating the e-value.
 */
static std::array<array_of_8, 5> const blastn_values_2_5 {{
  { 0, 0, 0.675, 0.65,  1.1,  0.6, -1, 99 },
  { 2, 4,  0.67, 0.59,  1.1,  0.6, -1, 98 },
  { 0, 4,  0.62, 0.39, 0.78,  0.8, -2, 91 },
  { 4, 2,  0.67, 0.61,  1.0, 0.65, -2, 98 },
  { 2, 2,  0.56, 0.32, 0.59, 0.95, -4, 82 },
}};

/** Karlin-Altschul parameter values for substitution scores 1 and -2. */
static std::array<array_of_8, 7> const blastn_values_1_2 {{
  { 0, 0, 1.28, 0.46, 0.85, 1.5, -2, 96 },
  { 2, 2, 1.33, 0.62,  1.1, 1.2,  0, 99 },
  { 1, 2, 1.30, 0.52, 0.93, 1.4, -2, 97 },
  { 0, 2, 1.19, 0.34, 0.66, 1.8, -3, 89 },
  { 3, 1, 1.32, 0.57,  1.0, 1.3, -1, 99 },
  { 2, 1, 1.29, 0.49, 0.92, 1.4, -1, 96 },
  { 1, 1, 1.14, 0.26, 0.52, 2.2, -5, 85 },
}};

/** Karlin-Altschul parameter values for substitution scores 2 and -3.
 * These parameters can only be applied to even scores. Any odd score must be
 * rounded down to the nearest even number before calculating the e-value.
 */
static std::array<array_of_8, 9> const blastn_values_2_3 {{
  { 0, 0,  0.55, 0.21, 0.46,  1.2, -5, 87 },
  { 4, 4,  0.63, 0.42, 0.84, 0.75, -2, 99 },
  { 2, 4, 0.615, 0.37, 0.72, 0.85, -3, 97 },
  { 0, 4,  0.55, 0.21, 0.46,  1.2, -5, 87 },
  { 3, 3, 0.615, 0.37, 0.68,  0.9, -3, 97 },
  { 6, 2,  0.63, 0.42, 0.84, 0.75, -2, 99 },
  { 5, 2, 0.625, 0.41, 0.78,  0.8, -2, 99 },
  { 4, 2,  0.61, 0.35, 0.68,  0.9, -3, 96 },
  { 2, 2, 0.515, 0.14, 0.33, 1.55, -9, 81 },
}};

/** Karlin-Altschul parameter values for substitution scores 3 and -4. */
static std::array<array_of_8, 6> const blastn_values_3_4 {{
  { 6, 3, 0.389, 0.25, 0.56, 0.7, -5, 95},
  { 5, 3, 0.375, 0.21, 0.47, 0.8, -6, 92},
  { 4, 3, 0.351, 0.14, 0.35, 1.0, -9, 86},
  { 6, 2, 0.362, 0.16, 0.45, 0.8, -4, 88},
  { 5, 2, 0.330, 0.092, 0.28, 1.2, -13, 81},
  { 4, 2, 0.281, 0.046, 0.16, 1.8, -23, 69},
}};

/** Karlin-Altschul parameter values for substitution scores 4 and -5. */
static std::array<array_of_8, 5> const blastn_values_4_5 {{
  { 0, 0, 0.22, 0.061, 0.22, 1.0, -15, 74 },
  { 6, 5, 0.28,  0.21, 0.47, 0.6 , -7, 93 },
  { 5, 5, 0.27,  0.17, 0.39, 0.7,  -9, 90 },
  { 4, 5, 0.25,  0.10, 0.31, 0.8, -10, 83 },
  { 3, 5, 0.23, 0.065, 0.25, 0.9, -11, 76 },
}};

/** Karlin-Altschul parameter values for substitution scores 1 and -1. */
static std::array<array_of_8, 7> const blastn_values_1_1 {{
  { 3,  2, 1.09,  0.31, 0.55, 2.0,  -2, 99 },
  { 2,  2, 1.07,  0.27, 0.49, 2.2,  -3, 97 },
  { 1,  2, 1.02,  0.21, 0.36, 2.8,  -6, 92 },
  { 0,  2, 0.80, 0.064, 0.17, 4.8, -16, 72 },
  { 4,  1, 1.08,  0.28, 0.54, 2.0,  -2, 98 },
  { 3,  1, 1.06,  0.25, 0.46, 2.3,  -4, 96 },
  { 2,  1, 0.99,  0.17, 0.30, 3.3, -10, 90 },
}};

/** Karlin-Altschul parameter values for substitution scores 3 and -2. */
static std::array<array_of_8, 1> const blastn_values_3_2 {{
  {  5,  5, 0.208, 0.030, 0.072, 2.9, -47, 77},
}};

/** Karlin-Altschul parameter values for substitution scores 5 and -4. */
static std::array<array_of_8, 2> const blastn_values_5_4 {{
  { 10, 6, 0.163, 0.068, 0.16, 1.0, -19, 85 },
  {  8, 6, 0.146, 0.039, 0.11, 1.3, -29, 76 },
}};




/** 
 * Computes the adjustment to the lengths of the query and database sequences
 * that is used to compensate for edge effects when computing evalues. 
 *
 * The length adjustment is an integer-valued approximation to the fixed
 * point of the function
 *
 *    f(ell) = beta + 
 *               (alpha/lambda) * (log K + log((m - ell)*(n - N ell)))
 *
 * where m is the query length n is the length of the database and N is the
 * number of sequences in the database. The values beta, alpha, lambda and
 * K are statistical, Karlin-Altschul parameters.
 * 
 * The value of the length adjustment computed by this routine, A, 
 * will always be an integer smaller than the fixed point of
 * f(ell). Usually, it will be the largest such integer.  However, the
 * computed length adjustment, A, will also be so small that 
 *
 *    K * (m - A) * (n - N * A) > min(m,n).
 *
 * Moreover, an iterative method is used to compute A, and under
 * unusual circumstances the iterative method may not converge. 
 *
 * @param K      the statistical parameter K
 * @param logK   the natural logarithm of K
 * @param alpha_d_lambda    the ratio of the statistical parameters 
 *                          alpha and lambda (for ungapped alignments, the
 *                          value 1/H should be used)
 * @param beta              the statistical parameter beta (for ungapped
 *                          alignments, beta == 0)
 * @param query_length      the length of the query sequence
 * @param db_length         the length of the database
 * @param db_num_seq        the number of sequences in the database
 * @param length_adjustment the computed value of the length adjustment [out]
 *
 * @return   0 if length_adjustment is known to be the largest integer less
 *           than the fixed point of f(ell); 1 otherwise.
 */
auto
BlastComputeLengthAdjustment(Nlm_FloatHi K,
                             Nlm_FloatHi logK,
                             Nlm_FloatHi alpha_d_lambda,
                             Nlm_FloatHi beta,
                             Int4 query_length,
                             Int8 db_length,
                             Int4 db_num_seqs,
                             Int4 * length_adjustment) -> Int4
{
    Int4 i = 0;                 /* iteration index */
    const Int4 maxits = 20;     /* maximum allowed iterations */
    // swipe: db_length is converted explicitly (NCBI: implicitly)
    Nlm_FloatHi const m = query_length;
    Nlm_FloatHi const n = static_cast<double>(db_length);
    Nlm_FloatHi const N = db_num_seqs;

    Nlm_FloatHi ell_min = 0;   /* At each iteration i,
                                         * ell_min <= ell <= ell_max. */
    Nlm_FloatHi ell_max = 0;
    bool converged       = false;       /* True if the iteration converged */
    Nlm_FloatHi ell_next = 0;   /* Value the variable ell takes at iteration
                                 * i + 1 */
    /* Choose ell_max to be the largest nonnegative value that satisfies
     *
     *    K * (m - ell) * (n - N * ell) > max(m,n)
     *
     * Use quadratic formula: 2 c /( - b + sqrt( b*b - 4 * a * c )) */
    { /* scope of a, mb, and c, the coefficients in the quadratic formula
       * (the variable mb is -b) */
        Nlm_FloatHi const a  = N;
        Nlm_FloatHi const mb = (m * N) + n;
        Nlm_FloatHi const c  = (n * m) - (std::max(m, n) / K);

        if(c < 0) {
            *length_adjustment = 0;
            return 1;
        }
        ell_max = 2 * c / (mb + sqrt((mb * mb) - (4 * a * c)));
    } /* end scope of a, mb and c */

    for(i = 1; i <= maxits; i++) {      /* for all iteration indices */
        Nlm_FloatHi const ell = ell_next;        /* A float value of the length adjustment */
        Nlm_FloatHi const ss = (m - ell) * (n - (N * ell));         /* effective size of the search space */
        Nlm_FloatHi const ell_bar = (alpha_d_lambda * (logK + log(ss))) + beta;    /* proposed next value of ell */
        if(ell_bar >= ell) { /* ell is no bigger than the true fixed point */
            ell_min = ell;
            if(ell_bar - ell_min <= 1.0) {
                converged = true;
                break;
            }
            // swipe: >= where NCBI tests ell_min == ell_max (a
            // floating-point equality; >= also ends the search if
            // ell_min passes ell_max)
            if(ell_min >= ell_max) { /* There are no more points to check */
                break;
            }
        } else { /* else ell is greater than the true fixed point */
            ell_max = ell;
        }
        if(ell_min <= ell_bar && ell_bar <= ell_max) { 
          /* ell_bar is in range. Accept it */
            ell_next = ell_bar;
        } else { /* else ell_bar is not in range. Reject it */
            ell_next = (i == 1) ? ell_max : (ell_min + ell_max) / 2;
        }
    } /* end for all iteration indices */
    if(converged) { /* the iteration converged */
        /* If ell_fixed is the (unknown) true fixed point, then we
         * wish to set (*length_adjustment) to floor(ell_fixed).  We
         * assume that floor(ell_min) = floor(ell_fixed) */
        *length_adjustment = static_cast<Int4>(ell_min);
        /* But verify that ceil(ell_min) != floor(ell_fixed) */
        Nlm_FloatHi const ell = ceil(ell_min);
        if( ell <= ell_max ) {
          Nlm_FloatHi const ss = (m - ell) * (n - (N * ell));
          if((alpha_d_lambda * (logK + log(ss))) + beta >= ell) {
            /* ceil(ell_min) == floor(ell_fixed) */
            *length_adjustment = static_cast<Int4>(ell);
          }
        }
    } else { /* else the iteration did not converge. */
        /* Use the best value seen so far */
        *length_adjustment = static_cast<Int4>(ell_min);
    }

    return converged ? 0 : 1;
}


// swipe addition (see blastkar_partial.h)
auto length_adjustment(double const K,
                       double const logK,
                       double const alpha_d_lambda,
                       double const beta,
                       long const query_length,
                       std::int64_t const db_length,
                       std::int64_t const db_sequences) -> std::int32_t
{
  Int4 adjustment = 0;
  static_cast<void>(BlastComputeLengthAdjustment(K, logK, alpha_d_lambda, beta,
                                                 static_cast<Int4>(query_length),
                                                 db_length,
                                                 static_cast<Int4>(db_sequences),
                                                 & adjustment));
  return adjustment;
}


/* swipe additions: the tables of a score matrix, found by its name
   (case-insensitive), and those of a blastn score pair, with the gap
   costs from which the ungapped parameters apply (gap_open_max,
   gap_extend_max, the first row). Views are empty for an unknown name
   or pair. */

namespace {

struct MatrixTables
{
  char const * name;
  View<array_of_8> values;
  View<Int4> prefs;
};

struct BlastnPair
{
  long match_score;
  long mismatch_score;
  BlastnTables tables;
};

auto matrix_tables(char const * const matrix) -> MatrixTables
{
  static std::array<MatrixTables, 8> const known {{
      { "BLOSUM45", make_view(blosum45_values), make_view(blosum45_prefs) },
      { "BLOSUM50", make_view(blosum50_values), make_view(blosum50_prefs) },
      { "BLOSUM62", make_view(blosum62_values), make_view(blosum62_prefs) },
      { "BLOSUM80", make_view(blosum80_values), make_view(blosum80_prefs) },
      { "BLOSUM90", make_view(blosum90_values), make_view(blosum90_prefs) },
      { "PAM30", make_view(pam30_values), make_view(pam30_prefs) },
      { "PAM70", make_view(pam70_values), make_view(pam70_prefs) },
      { "PAM250", make_view(pam250_values), make_view(pam250_prefs) }, }};
  auto const found = std::find_if(known.begin(), known.end(),
                                  [matrix](MatrixTables const & tables) -> bool {
                                    return equal_ignoring_case(matrix, tables.name);
                                  });
  return (found == known.end()) ? MatrixTables{"", View<array_of_8>{}, View<Int4>{}} : *found;
}

}  // anonymous namespace

auto blast_matrix_values(char const * const matrix) -> View<array_of_8>
{
  return matrix_tables(matrix).values;
}

auto blast_matrix_prefs(char const * const matrix) -> View<Int4>
{
  return matrix_tables(matrix).prefs;
}

auto blastn_tables(long const match_score, long const mismatch_score) -> BlastnTables
{
  static std::array<BlastnPair, 12> const known {{
      { 1, -5, { make_view(blastn_values_1_5), 3, 3 } },
      { 1, -4, { make_view(blastn_values_1_4), 2, 2 } },
      { 2, -7, { make_view(blastn_values_2_7), 4, 4 } },
      { 1, -3, { make_view(blastn_values_1_3), 2, 2 } },
      { 2, -5, { make_view(blastn_values_2_5), 4, 4 } },
      { 1, -2, { make_view(blastn_values_1_2), 2, 2 } },
      { 2, -3, { make_view(blastn_values_2_3), 6, 4 } },
      { 3, -4, { make_view(blastn_values_3_4), 6, 3 } },
      { 4, -5, { make_view(blastn_values_4_5), 4, 2 } },
      { 1, -1, { make_view(blastn_values_1_1), 5, 5 } },
      { 3, -2, { make_view(blastn_values_3_2), 12, 8 } },
      { 5, -4, { make_view(blastn_values_5_4), 25, 10 } }, }};
  auto const found = std::find_if(known.begin(), known.end(),
                                  [match_score, mismatch_score](BlastnPair const & pair) -> bool {
                                    return (pair.match_score == match_score) and
                                      (pair.mismatch_score == mismatch_score);
                                  });
  return (found == known.end()) ? BlastnTables{View<array_of_8>{}, 0, 0} : found->tables;
}
