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

#ifndef SWIPE_H
#define SWIPE_H

#include <array>
#include <cassert>
#include <chrono>  // std::chrono::steady_clock
#include <climits>  // LONG_MAX
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int32_t, std::int64_t
#include <cstdio>  // FILE
#include <ctime>  // time_t
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>
#include "fatal_allocator.h"  // Buffer, xmalloc
#include "span.h"  // Span
#include "view.h"  // View

// the size of the line buffers: a line of a score matrix, and the
// first allocation (then the growth step) of a query sequence
constexpr std::size_t line_buffer_size = 2048;

// "SWIPE X.Y.Z": the program name and its version (defined in swipe.cc)
extern char const * const swipe_name_and_version;

// Should be 32bits integer
using UINT32 = unsigned int;
using WORD = unsigned short;
using BYTE = unsigned char;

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

// output format of the results (option -m, --outfmt)
enum struct OutputFormat : long
{
  plain = 0,                  // BLAST-like plain text
  blast_xml = 5,              // BLAST XML (BLAST+ -outfmt 5, GitHub #2)
  xml = 7,                    // simple XML
  tabular = 8,                // tabular (BLAST -m 8)
  tabular_with_comments = 9,  // tabular with comment lines (BLAST -m 9)
  paralign_xml = 99,           // ParAlign XML
};

// query strands to search (option -S, --strand): a bit mask of the
// plus (1) and minus (2) strands
enum struct QueryStrands : long
{
  plus = 1,
  minus = 2,
  both = 3,
};

// the strands of a nucleotide sequence, as numbered in the strand
// fields of hits and sequence entries
constexpr long plus_strand = 0;
constexpr long minus_strand = 1;

// the mark of a strand in the outputs: '+' (plus) or '-' (minus)
inline auto strand_sign(long const strand) noexcept -> char
{
  return (strand != plus_strand) ? '-' : '+';
}

// true when the query strand of index strand (0: plus, 1: minus) is
// searched
inline auto searches_strand(QueryStrands const strands, long const strand) -> bool
{
  return ((strand + 1) & static_cast<long>(strands)) != 0;
}

/* ARGUMENTS AND THEIR DEFAULTS */

constexpr long default_maxmatches = 250;
constexpr long default_alignments = 100;
constexpr long default_show_best = 0;  // 0: all the hits, whatever their score
constexpr long default_minscore = 1;
constexpr long default_maxscore = LONG_MAX;
constexpr char const * default_queryname = "-";
constexpr char const * default_databasename = "";
constexpr long default_gapopen = 0;
constexpr long default_gapextend = 0;
// the gap penalties of blastn and of sound searches when not given
constexpr long default_blastn_gapopen = 5;
constexpr long default_blastn_gapextend = 2;
constexpr long default_sound_gapopen = 15;
constexpr long default_sound_gapextend = 5;
constexpr char const * default_sound_matrixname = "IDENTITY_5_1";
constexpr char const * default_matrixname = "BLOSUM62";
constexpr long default_matchscore = 1;
constexpr long default_mismatchscore = -3;
constexpr long default_threads = 1;
constexpr OutputFormat default_view = OutputFormat::plain;
constexpr SymbolType default_symtype = SymbolType::blastp;
// the gi numbers in the deflines (-I), the taxids and memberships (-H)
enum struct GiNumbers : unsigned char { hidden, shown };
enum struct TaxidInfo : unsigned char { hidden, shown };

constexpr GiNumbers default_show_gis = GiNumbers::hidden;
constexpr TaxidInfo default_show_taxid = TaxidInfo::hidden;
constexpr double default_expect = 10.0;
constexpr double default_minexpect = 0.0;
constexpr QueryStrands default_querystrands = QueryStrands::both;
constexpr long default_query_gencode = 1;
constexpr long default_db_gencode = 1;
constexpr long default_subalignments = 1;
// the database dump (-N): none, or each sequence with its deflines on
// one header line (joined) or with one record per defline (split)
enum struct DumpMode : unsigned char { none = 0, joined = 1, split = 2 };

constexpr DumpMode default_dump = DumpMode::none;
constexpr std::int64_t default_effdbsize = 0;

// the command-line options, final once args_init() has parsed and
// checked them (including the gap penalties that default to those of
// the score matrix or of the symbol type); gapopenextend is derived
struct Parameters
{
  char const * progname = nullptr;
  char const * matrixname = "";
  char const * databasename = default_databasename;
  char const * queryname = default_queryname;
  char const * taxidfilename = nullptr;
  char const * outfile = nullptr;
  double expect = default_expect;
  double minexpect = default_minexpect;
  long alignments = default_alignments;
  long maxmatches = default_maxmatches;
  long show_best = default_show_best;  // hits with one of the N best scores (GitHub #37)
  long minscore = default_minscore;
  long maxscore = default_maxscore;
  long gapopen = default_gapopen;
  long gapextend = default_gapextend;
  long gapopenextend = 0;
  long matchscore = default_matchscore;
  long mismatchscore = default_mismatchscore;
  long threads = default_threads;
  SymbolType symtype = default_symtype;
  QueryStrands querystrands = default_querystrands;
  OutputFormat view = default_view;
  GiNumbers show_gis = default_show_gis;
  TaxidInfo show_taxid = default_show_taxid;
  long query_gencode = default_query_gencode;
  long db_gencode = default_db_gencode;
  long subalignments = default_subalignments;
  DumpMode dump = default_dump;
  std::int64_t effdbsize = default_effdbsize;
};

// the description and the totals of the database, filled once by
// blastdb::open(), read-only afterwards (blastdb::summary())
struct DatabaseSummary
{
  std::string title;
  std::string time;
  long version = 0;
  std::int64_t seqcount = 0;  // all the sequences of the volumes
  std::int64_t symcount = 0;  // their residues
  // with an alias mask (MEMB_BIT): the sequences and residues of the
  // members; otherwise, seqcount and symcount
  std::int64_t masked_seqcount = 0;
  std::int64_t masked_symcount = 0;
  bool masked = false;  // an alias file selects members (MEMB_BIT)
  long longest = 0;  // the longest sequence (all the volumes)
  std::vector<long> volume_seqcounts;  // the sequences of each volume
};

struct Query;  // a query (below)

// options.cc
auto args_init(int argc, char * const * argv) -> Parameters;
auto args_show(std::FILE * out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> void;



// the score matrices are 32 x 32, row-major (symbol codes 0 to 31)
constexpr std::size_t score_matrix_width = 32;

inline auto score_matrix_cell(std::size_t const row, std::size_t const column) -> std::size_t
{
  assert((row < score_matrix_width) and (column < score_matrix_width));
  return (row * score_matrix_width) + column;
}

// the genetic codes 1 to 23 (nullptr: no code of that number)
constexpr std::size_t gencode_count = 23;
extern std::array<char const *, gencode_count> const gencode_names;

// the tables indexed by a byte (an unsigned char)
constexpr std::size_t byte_values = 256;

// the base of the numbers read by strtol() and its siblings
constexpr int decimal_base = 10;

// the symbol code (0 to 31) of each byte of a sequence, or -1 when it
// is not a symbol: signed char, as plain char is unsigned on aarch64,
// ppc64le and riscv64, where -1 would read 255
extern std::array<signed char, byte_values> const map_ncbi_nt16;
extern std::array<signed char, byte_values> const map_ncbi_aa;
extern std::array<signed char, byte_values> const map_sound;

extern char const * const sym_ncbi_nt16;
extern char const * const sym_ncbi_nt16u;
extern char const * const sym_ncbi_aa;
extern char const * const sym_sound;

// the 4-bit nucleotide codes: a bit per base (A, C, G, T), 16 values
// (0: none, 15: any base)
constexpr std::size_t nucleotide_codes = 16;

extern std::array<char, nucleotide_codes> const ntcompl;
constexpr std::size_t translation_table_size = nucleotide_codes * nucleotide_codes * nucleotide_codes;

// the codon translation table of a genetic code (16 x 16 x 16 codes of
// nucleotides), in query.cc: the one of the query (-Q) is held by the
// query reader (query_init()), the one of the database (-D) by the
// database (blastdb::open())
auto translation_table(long tableno) -> std::array<char, translation_table_size>;


struct sequence
{
  char * seq;  // storage.data(), or nullptr
  long len;
  Buffer<char> storage;  // owns seq

  // the residues, as a read-only view
  auto view() const -> View<char>
  {
    assert(len >= 0);
    return View<char>(seq, static_cast<std::size_t>(len));
  }
};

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

// a query: its sequence (nucleotides: 2 strands; amino acids, or
// the 6 frames of a translated query), read by query_read()
struct Query
{
  std::array<struct sequence, strand_count> nt; /* 2 strands */
  std::array<struct sequence, frame_count> aa; /* 6 frames */
  std::string description;
  SymbolType symtype;
  char const * sym;
};

//extern char * qseq;
//extern long qlen;

// a date of the outputs ("%a, %e %b %Y %T UTC"): at most 29 characters,
// "Wed, 30 Sep 2026 07:10:01 UTC", and the terminating NUL
constexpr std::size_t date_string_size = 30;

// a speed in GCUPS: billions of cell updates per second
inline auto gcups(double const cell_updates_per_second) -> double
{
  constexpr double billion = 1e9;
  return cell_updates_per_second / billion;
}

struct time_info
{
  time_t t1, t2;
  // monotonic clock for the elapsed time (KI-33)
  std::chrono::steady_clock::time_point clock1;
  std::chrono::steady_clock::time_point clock2;

  // kept until the results are shown (-m 99, KI-28)
  std::array<char, date_string_size> starttime;
  std::array<char, date_string_size> endtime;
  double elapsed;
  double speed;
};

// the state of the run (swipe.cc): the query being searched, the
// counts of the -m 99 output, and the timing of the search (one per
// query, local to work())
struct SearchRun
{
  long queryno = 0;  // the number of the query, from 0
  long compute7 = 0;  // sequences searched by the 7-bit stage
  struct time_info ti;
};

// print the message to stderr and exit with status 1; [[noreturn]]
// belongs on the declarations: callers know that fatal() never returns
[[noreturn]] auto fatal(char const * message) noexcept -> void;
[[noreturn]] auto fatal(std::string const & message) noexcept -> void;

namespace blastdb {

// what a thread needs to read the sequences of the database
// (blastdb/database.cc: its window over the sequence file, and the buffers of
// the sequences it decodes, one per channel of the kernels), owned by
// a SequenceReaderPtr
struct SequenceReader;

struct SequenceReaderDelete
{
  auto operator()(SequenceReader * reader) const noexcept -> void;
};

using SequenceReaderPtr = std::unique_ptr<SequenceReader, SequenceReaderDelete>;

// what a thread needs to read the headers of the database
// (blastdb/database.cc: its window over the header file, and its header
// parser), owned by a HeaderReaderPtr
struct HeaderReader;

struct HeaderReaderDelete
{
  auto operator()(HeaderReader * reader) const noexcept -> void;
};

using HeaderReaderPtr = std::unique_ptr<HeaderReader, HeaderReaderDelete>;

// a thread reading both
struct Reader
{
  SequenceReaderPtr sequences;
  HeaderReaderPtr headers;
};

}  // namespace blastdb

auto fullsw(char const * dseq,
	    char const * dend,
	    char const * qseq,
	    char const * qend,
	    long * hearray, 
	    long const * score_matrix,
	    long gap_open_extend,
	    long gap_extend_penalty) -> long;

// the query file and the settings of its queries (query.cc), owned
// by a QueryReaderPtr from query_init(); the deleter closes the file
struct QueryReader;

struct QueryReaderDelete
{
  auto operator()(QueryReader * reader) const noexcept -> void;
};

using QueryReaderPtr = std::unique_ptr<QueryReader, QueryReaderDelete>;

auto query_init(char const * query_filename, SymbolType symbol_type, QueryStrands strands,
                long query_gencode) -> QueryReaderPtr;
auto query_read(QueryReader & reader, Query & query) -> bool;
auto query_show(std::FILE * out, Query const & query) -> void;

// the reverse complement of a nucleotide sequence, NUL-terminated, into
// complement (at least sequence.size() + 1 bytes)
auto reverse_complement(View<char> sequence, Span<char> complement) -> void;
auto revcompl(View<char> sequence) -> Buffer<char>;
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

// the translation of one strand and frame of a nucleotide sequence
// with a genetic code table (of the query or of the database),
// NUL-terminated, into prot (at least length / 3 + 1 bytes); returns
// the protein length
auto translate_codons(View<char> sequence, StrandFrame where,
                      std::array<char, translation_table_size> const & table,
                      Span<char> prot) -> long;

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

// print a character to out, escaped as XML (&amp; &lt; &gt; &quot; &apos;)
auto xml_putc(std::FILE * out, char symbol) noexcept -> void;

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

// the taxids of the database filter (-x, read by blastdb::open()): one bit
// per taxid
struct TaxidFilter
{
  // true when the taxid passes the filter (always, without -x)
  auto check(long taxid) const -> bool;
  // true with -x (inline: called for every database sequence by
  // blastdb::check_inclusion())
  auto is_active() const -> bool
  {
    return not bitmap_.empty();
  }
  // the taxids of the file, separated by white space (fatal error
  // when the file cannot be opened or holds an illegal taxid)
  auto read(char const * filename) -> void;

private:
  auto add(unsigned long taxid) -> void;

  Buffer<unsigned char> bitmap_;  // one bit per taxid (-x); empty: no filter
};

auto parse_header(std::FILE * out, asnparse_info & p, View<char> header, long memb,
		  TaxidFilter const & taxids, HeaderLayout const & layout) -> void;

// the deflines of a header that pass the membership and taxid filters
auto parse_getdeflines(asnparse_info & p, View<char> header, long memb, TaxidFilter const & taxids, GiNumbers show_gis) -> std::vector<std::string>;

auto parse_getdeflinecount(asnparse_info & p, View<char> header,
                           long memb, TaxidFilter const & taxids) -> long;

// the database (blastdb/database.cc: its volumes, files and filters), owned
// by a DatabasePtr from blastdb::open(); its files are closed by the
// deleter
struct Database;

struct DatabaseDelete
{
  auto operator()(Database * database) const noexcept -> void;
};

using DatabasePtr = std::unique_ptr<Database, DatabaseDelete>;

namespace blastdb {

auto open(Parameters const & parameters) -> DatabasePtr;
auto summary(Database const & database) -> DatabaseSummary const &;

auto make_sequence_reader(Database const & database) -> SequenceReaderPtr;
auto make_header_reader(Database const & database) -> HeaderReaderPtr;
auto make_reader(Database const & database) -> Reader;

auto parse_header(HeaderReader & t, View<char> header,
                  GiNumbers show_gis) -> std::vector<std::string>;

auto showheader(std::FILE * out, HeaderReader & t, View<char> header,
                HeaderLayout const & layout) -> void;

auto show_fasta(std::FILE * out, Reader & t, long seqno,
                StrandFrame where, DumpMode mode) -> void;

auto check_inclusion(HeaderReader & t, long seqno) -> bool;

auto mapsequences(SequenceReader & t, long firstseqno, long lastseqno) -> void;
auto mapheaders(HeaderReader & t, long firstseqno, long lastseqno) -> void;

}  // namespace blastdb

// frame value asking blastdb::getsequence() for the nucleotide
// sequence of a translated database (symtypes 3 and 4), without
// translation
constexpr long untranslated_frame = -1;
// the channels (database sequences searched at once) of the kernels:
// 16 bytes in the 7-bit kernel, 8 words in the 16-bit kernels; c, the
// channel of blastdb::getsequence(), is below max_channels
constexpr std::size_t channels_7 = 16;
constexpr std::size_t channels_7_avx2 = 32;
constexpr std::size_t channels_16 = 8;
constexpr std::size_t channels_16_avx2 = 16;
constexpr std::size_t max_channels = channels_7_avx2;
static_assert(channels_7 <= max_channels, "a buffer per channel");
static_assert(channels_16 <= max_channels, "a buffer per channel");
static_assert(channels_16_avx2 <= max_channels, "a buffer per channel");

// the SIMD vectors of the kernels (SSE, __m128i) are 16 bytes, and
// the buffers they load from and store to are aligned on them
constexpr std::size_t vector_bytes = 16;

// the AVX2 vectors (__m256i) are 32 bytes: the buffers allocated by
// xmalloc() are aligned on the widest vector
constexpr std::size_t vector_bytes_avx2 = 32;

// the H/E array of the kernels: per query position, H and E, one
// vector each
constexpr auto hearray_row_bytes_of(std::size_t const bytes) -> std::size_t
{
  return 2 * bytes;
}
constexpr std::size_t hearray_row_bytes = hearray_row_bytes_of(vector_bytes);
constexpr std::size_t hearray_row_bytes_avx2 = hearray_row_bytes_of(vector_bytes_avx2);

// the score matrices of the search (matrices.cc): 32 x 32, aligned for
// the SIMD kernels, in the four score widths of the search stages, and
// the limits below which a 7-bit or 16-bit score is accepted
constexpr std::size_t score_matrix_size = score_matrix_width * score_matrix_width;

// the 63-bit score matrix (scores as long), as align() reads it
using ScoreMatrix63 = std::array<long, score_matrix_size>;

struct ScoreMatrices
{
  alignas(vector_bytes) std::array<char, score_matrix_size> score_7 {{}};
  alignas(vector_bytes) std::array<char, score_matrix_size> score_7t {{}};  // transposed
  alignas(vector_bytes) std::array<short, score_matrix_size> score_16 {{}};
  alignas(vector_bytes) ScoreMatrix63 score_63 {{}};
  long limit_7 = 0;  // SCORELIMIT_7
  long limit_16 = 0;  // SCORELIMIT_16
};

// the score matrices of the search (-M, or -r and -q for blastn), built
// once by main()
auto score_matrix_init(Parameters const & parameters) -> ScoreMatrices;

namespace blastdb {

// the residues of a sequence (GitHub #27: without the separator that
// follows it)
// precondition: the sequence is in the window of the reader (mapped by
// blastdb::mapsequences()); the view is valid until the next map of
// the reader, or until the next call for the same channel c
auto getsequence(SequenceReader & t, long seqno, StrandFrame where,
                 std::size_t c) -> View<char>;
// the length in nucleotides of a sequence of a nucleotide database
// (blastn, tblastn, tblastx), mapped by blastdb::mapsequences()
auto getsequence_ntlength(SequenceReader const & t, long seqno) -> long;
// the symbol type of the search the database was opened for (-p)
auto symtype_of(SequenceReader const & t) -> SymbolType;
// the header of a sequence, as stored: binary ASN.1 (a Blast-def-line-set)
// precondition: the header is in the window of the reader (mapped by
// blastdb::mapheaders()); the view is valid until the next map
auto getheader(HeaderReader const & t, long seqno) -> View<char>;

}  // namespace blastdb

// the results of the search of a query (hits.cc, defined in
// hits/hit_list.h): its best hits and their statistics, owned by work()
// through a QueryResultsPtr
struct QueryResults;

struct QueryResultsDelete
{
  auto operator()(QueryResults * results) const noexcept -> void;
};

using QueryResultsPtr = std::unique_ptr<QueryResults, QueryResultsDelete>;

// the results of the query (they hold a reference to it)
auto hits_init(std::FILE * out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> QueryResultsPtr;
// strands and frames of a hit: query and database sequence
struct HitStrands
{
  long qstrand;
  long qframe;
  long dstrand;
  long dframe;
};

auto hits_enter(QueryResults & results, long seqno, long score,
                HitStrands const & strands) -> void;
auto hits_sort(QueryResults const & results) -> Buffer<long>;
auto hits_keep_best(Parameters const & parameters, QueryResults & results) -> void;
auto hits_getcount(QueryResults const & results) -> long;
auto hits_align(Parameters const & parameters, ScoreMatrix63 const & scores,
                QueryResults & results, blastdb::Reader & t, long i) -> void;
auto hits_show_begin(std::FILE * out, OutputFormat view) -> void;
auto hits_show_end(std::FILE * out, Parameters const & parameters, long queries) -> void;
auto hits_show(std::FILE * out, Parameters const & parameters, ScoreMatrix63 const & scores,
               Database const & database, QueryResults const & results,
               SearchRun const & run) -> void;
// a hit of the list: its database sequence, score, strands and frames
struct Hit
{
  long seqno;
  long score;
  HitStrands strands;
};

auto hits_gethit(QueryResults const & results, long i) -> Hit;

auto hits_enter_align_hint(QueryResults & results, long i, long q_end, long d_end) -> void;


// the gap penalties of a scoring system: opening and extension
struct GapPenalties
{
  long open;
  long extend;
};

// the cells where a local alignment begins and ends (a: in the query,
// b: in the database sequence) and its score; as a hint to align(), a
// non-zero score with the end cell (the beginning is then ignored)
struct AlignmentRegion
{
  long a_begin;
  long b_begin;
  long a_end;
  long b_end;
  long score;
};

// the optimal local alignment of the two sequences (align.cc), as a
// string of operations (e.g. M12D1M5) in alignment, and its region
auto align(View<char> query_sequence,
           View<char> database_sequence,
           ScoreMatrix63 const & scorematrix,
           GapPenalties gaps,
           AlignmentRegion const & hint,
           std::string & alignment) -> AlignmentRegion;

// the scores of a nucleotide match and mismatch (blastn)
struct BlastnScores
{
  long match;
  long mismatch;
};

// the Karlin-Altschul parameters of a scoring system (NCBI tables)
struct KarlinAltschul
{
  double lambda;
  double K;
  double H;
  double alpha;
  double beta;
};

// the parameters of a scoring system, if the NCBI tables have them
struct StatisticsLookup
{
  bool found;
  KarlinAltschul values;
};

// the default gap penalties of a score matrix, if it has some
struct DefaultGaps
{
  bool found;
  GapPenalties penalties;
};

auto stats_getparams_nt(BlastnScores scores, GapPenalties gaps) -> StatisticsLookup;
auto stats_getparams(char const * matrix, GapPenalties gaps) -> StatisticsLookup;
auto stats_getprefs(char const * matrix) -> DefaultGaps;


// the NCBI integer types of blastkar_partial.ccc: 4 and 8 bytes
using Int4 = std::int32_t;
using Int8 = std::int64_t;
using Nlm_FloatHi = double;

#include "blastkar_partial.h"

#endif  // SWIPE_H
