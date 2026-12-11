#!/bin/bash -
#
# The portable vector operations (arch/generic/intrinsics_to_functions.h)
# must give the same results as the native intrinsics (SSE on x86-64,
# NEON on aarch64): build generic_operations.cc with both, run both,
# compare the outputs (one line per operation and input: every pair of
# 8-bit lanes, edge and pseudo-random 16-bit lanes). On x86-64 and
# aarch64 (on aarch64, NEON = portable = x86-64 by transitivity).
#
# usage: bash .github/scripts/generic_operations.sh [compiler]

set -o errexit -o nounset -o pipefail
export LC_ALL=C

CXX="${1:-${CXX:-g++}}"
SOURCES="$(cd "$(dirname "${0}")/../.." && pwd)"
WORK=$(mktemp -d)
trap 'rm -rf "${WORK}"' EXIT

# -iquote, not -I: see the Makefile (VERSION is <version> on macOS)
FLAGS=(-std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror -iquote "${SOURCES}")
"${CXX}" "${FLAGS[@]}" -o "${WORK}/native" "${SOURCES}/.github/scripts/generic_operations.cc"
"${CXX}" "${FLAGS[@]}" -DSWIPE_ARCH_GENERIC -o "${WORK}/generic" "${SOURCES}/.github/scripts/generic_operations.cc"
"${WORK}/native" > "${WORK}/native.txt"
"${WORK}/generic" > "${WORK}/generic.txt"

printf "%d results compared\n" "$(wc -l < "${WORK}/native.txt")"
if ! cmp -s "${WORK}/native.txt" "${WORK}/generic.txt" ; then
    echo "DIFFER: the portable operations do not give the native results"
    diff "${WORK}/native.txt" "${WORK}/generic.txt" | head -n 20
    exit 1
fi
echo "OK: the portable operations give the native results"
