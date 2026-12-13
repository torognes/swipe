/*
    SWIPE
    Smith-Waterman database searches with Inter-sequence Parallel Execution

    Copyright (C) 2008-2014 Torbjorn Rognes, University of Oslo, 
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

#include "swipe.h"  // swipe_name_and_version
#include "arch/cpu_features.h"  // cpu_features_show
#include "ignore_case.h"  // equal_ignoring_case
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include "symbol_type.h"  // database_is_translated, query_is_nucleotide, query_is_translated, SymbolType
#include "basics.h"  // decimal_base
#include "blastdb/database.h"  // DatabaseSummary
#include "fatal.h"  // fatal
#include "parameters.h"  // QueryStrands, OutputFormat, Parameters, GiNumbers, ...
#include "query.h"  // Query, query_show
#include "stats.h"  // stats_getprefs
#include "translation.h"  // gencode_names, gencode_count
#include <algorithm>  // std::find_if
#include <array>
#include <cassert>
#include <cerrno>  // errno, ERANGE
#include <cmath>  // std::floor, std::isfinite
#include <cstddef>  // std::size_t
#include <cstdint>  // std::int64_t
#include <cstdio>  // fprintf, std::FILE
#include <cstdlib>  // std::strtol, std::strtod
#include <cstring>  // std::strcmp, std::strlen
#include <limits>
#include <string>
#include <getopt.h>  // getopt_long, struct option, optarg, opterr (GNU)

// the options: parsed and checked by args_init(), shown by args_show()

constexpr int max_threads = 256;

auto args_show(std::FILE * const out, Parameters const & parameters,
               DatabaseSummary const & summary, Query const & query) -> void
{
  if (parameters.view == OutputFormat::plain)
  {
    
    cpu_features_show(out);
    
    static constexpr std::array<char const *, 6> symtypestring {{ "Nucleotide", "Amino acid", "Translated query", "Translated database", "Both translated", "Sound" }};
    
    //      char * viewtypestring[] = { "plain", 0, 0, 0, 0, 0, 0, "xml",
    //			  "tab-separated", "tab-separated with comments" };
    
    fprint(out, "Database file:     ");
    fprint(out, as_c_string(parameters.databasename));
    fprint(out, '\n');
    fprint(out, "Database title:    ");
    fprint(out, as_c_string(summary.title));
    fprint(out, '\n');
    fprint(out, "Database time:     ");
    fprint(out, as_c_string(summary.time));
    fprint(out, '\n');
    
    if (summary.masked)
      {
	fprint(out, "Database size:     ");
	fprint_integer(out, summary.masked_symcount);
	fprint(out, " residues");
	fprint(out, " in ");
	fprint_integer(out, summary.masked_seqcount);
	fprint(out, " sequences\n");
      }
      else
      {
	fprint(out, "Database size:     ");
	fprint_integer(out, summary.symcount);
	fprint(out, " residues");
	fprint(out, " in ");
	fprint_integer(out, summary.seqcount);
	fprint(out, " sequences\n");
      }

      fprint(out, "Longest db seq:    ");
      fprint_integer(out, summary.longest);
      fprint(out, " residues\n");

      if (parameters.effdbsize > 0)
      {
	fprint(out, "Effective db size: ");
	fprint_integer(out, parameters.effdbsize);
	fprint(out, "\n");
      }

      fprint(out, "Query file name:   ");
      fprint(out, as_c_string(parameters.queryname));
      fprint(out, '\n');

      long qlen = 0;
      if (query_is_nucleotide(parameters.symtype))
      {
	qlen = query.nt[0].len;
      }
      else
      {
	qlen = query.aa[0].len;
      }

      fprint(out, "Query length:      ");
      fprint_integer(out, qlen);
      fprint(out, " residues\n");

      query_show(out, query);

      if (parameters.symtype == SymbolType::blastn)
      {
	fprint(out, "Query strands:     ");
	switch (parameters.querystrands)
	{
	case QueryStrands::plus:
	  fprint(out, "Plus");
	  break;
	case QueryStrands::minus:
	  fprint(out, "Minus");
	  break;
	case QueryStrands::both:
	  fprint(out, "Plus and minus");
	  break;
	default:
	  break;
	}
	fprint(out, "\n");
	fprint(out, "Score matrix:      ");
	fprint_integer(out, parameters.matchscore);
	fprint(out, '/');
	fprint_integer(out, parameters.mismatchscore);
	fprint(out, '\n');
      }
      else
      {
	fprint(out, "Score matrix:      ");
	fprint(out, as_c_string(parameters.matrixname));
	fprint(out, '\n');
      }

      fprint(out, "Gap penalty:       ");
      fprint_integer(out, parameters.gapopen);
      fprint(out, '+');
      fprint_integer(out, parameters.gapextend);
      fprint(out, "k\n");
      fprintf(out, "Max expect shown:  %-g\n", parameters.expect);
      fprint(out, "Min score shown:   ");
      fprint_integer(out, parameters.minscore);
      fprint(out, "\n");
      fprint(out, "Max matches shown: ");
      fprint_integer(out, parameters.maxmatches);
      fprint(out, "\n");
      fprint(out, "Alignments shown:  ");
      fprint_integer(out, parameters.alignments);
      fprint(out, "\n");
      // only when given: the parameter block is unchanged by default
      if (parameters.show_best > 0)
      {
        fprint(out, "Best scores shown: ");
        fprint_integer(out, parameters.show_best);
        fprint(out, "\n");
      }
      fprint(out, "Show gi's:         ");
      fprint_integer(out, (parameters.show_gis == GiNumbers::shown) ? 1 : 0);
      fprint(out, "\n");
      fprint(out, "Show taxid's:      ");
      fprint_integer(out, (parameters.show_taxid == TaxidInfo::shown) ? 1 : 0);
      fprint(out, "\n");
      fprint(out, "Threads:           ");
      fprint_integer(out, parameters.threads);
      fprint(out, "\n");
      fprint(out, "Symbol type:       ");
      fprint(out, as_c_string(symtypestring[static_cast<std::size_t>(parameters.symtype)]));
      fprint(out, '\n');
      if (query_is_translated(parameters.symtype))
      {
	fprint(out, "Query genetic code:");
	fprint(out, as_c_string(gencode_names[static_cast<std::size_t>(parameters.query_gencode - 1)]));
	fprint(out, " (");
	fprint_integer(out, parameters.query_gencode);
	fprint(out, ")\n");
      }
      if (database_is_translated(parameters.symtype))
      {
	fprint(out, "DB genetic code:   ");
	fprint(out, as_c_string(gencode_names[static_cast<std::size_t>(parameters.db_gencode - 1)]));
	fprint(out, " (");
	fprint_integer(out, parameters.db_gencode);
	fprint(out, ")\n");
      }

      // fprintf(out, "View:              %s\n", viewtypestring[view]);
      if (parameters.taxidfilename != nullptr)
      {
	fprint(out, "Taxid filename:    ");
	fprint(out, as_c_string(parameters.taxidfilename));
	fprint(out, '\n');
      }
      fprint(out, "\n");
    }
}
  

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the usage, the version and the help are shown while the options are
// parsed: on stdout (the file of -o is opened only once all the
// options are checked, KI-8)
auto args_usage(std::FILE * const out, char const * const program_name) -> void
{
  /* options unused by BLAST: chkuxHN */
  /* options used by SWIPE:   chkuxHN  */

  fprint(out, "Usage: ");
  fprint(out, as_c_string(program_name));
  fprint(out, " [OPTIONS]\n");
  fprint(out, "  -h, --help                 show help\n");
  fprint(out, "      --version              show version\n");
  fprint(out, "  -d, --db=FILE              sequence database base name (required)\n");
  fprint(out, "  -i, --query=FILE           query sequence filename (stdin)\n");
  fprint(out, "  -M, --matrix=NAME/FILE     score matrix name or filename (BLOSUM62)\n");
  fprint(out, "  -q, --penalty=NUM          penalty for nucleotide mismatch (-3)\n");
  fprint(out, "  -r, --reward=NUM           reward for nucleotide match (1)\n");
  fprint(out, "  -G, --gapopen=NUM          gap open penalty (11)\n");
  fprint(out, "  -E, --gapextend=NUM        gap extension penalty (1)\n");
  fprint(out, "  -v, --num_descriptions=NUM sequence descriptions to show (250)\n");
  fprint(out, "  -b, --num_alignments=NUM   sequence alignments to show (100)\n");
  fprint(out, "      --show_best=NUM        hits with one of the NUM best scores (0=all)\n");
  fprint(out, "  -e, --evalue=REAL          maximum expect value of sequences to show (10.0)\n");
  fprint(out, "  -k, --minevalue=REAL       minimum expect value of sequences to show (0.0)\n");
  fprint(out, "  -c, --min_score=NUM        minimum score of sequences to show (1)\n");
  fprint(out, "  -u, --max_score=NUM        maximum score of sequences to show (inf.)\n");
  fprint(out, "  -a, --num_threads=NUM      number of threads to use [1-");
  fprint_integer(out, max_threads);
  fprint(out, "] (1)\n");
  fprint(out, "  -m, --outfmt=NUM           output format [0,5,7-9=plain,blast,xml,tsv,tsv+] (0)\n");
  fprint(out, "  -I, --show_gis             show gi numbers in results (no)\n");
  fprint(out, "  -p, --symtype=NAME/NUM     symbol type/translation [0-4] (1)\n");
  fprint(out, "  -S, --strand=NAME/NUM      query strands to search [1-3] (3)\n");
  fprint(out, "  -Q, --query_gencode=NUM    query genetic code [1-23] (1)\n");
  fprint(out, "  -D, --db_gencode=NUM       database genetic code [1-23] (1)\n");
  fprint(out, "  -x, --taxidlist=FILE       taxid list filename (none)\n");
  fprint(out, "  -N, --dump=NUM             dump database [0-2=no,yes,split headers] (0)\n");
  fprint(out, "  -H, --show_taxid           show taxid etc in results (no)\n");
  fprint(out, "  -o, --out=FILE             output file (stdout)\n");
  fprint(out, "  -z, --dbsize=NUM           set effective database size (0)\n");
}

auto args_version(std::FILE * const out) -> void
{
  constexpr char const * ref = "Reference: T. Rognes (2011) Faster Smith-Waterman database searches\nwith inter-sequence SIMD parallelisation, BMC Bioinformatics, 12:221.";
  fprint(out, as_c_string(swipe_name_and_version));
  fprint(out, "\n\n");
  fprint(out, as_c_string(ref));
  fprint(out, '\n');
}

auto args_help(std::FILE * const out, char const * const program_name) -> void
{
  args_version(out);
  fprint(out, "\n");
  
  args_usage(out, program_name);
}

// strict conversions of option values (KI-9): the whole value must be
// a number, without trailing characters, and within the range of the
// type; otherwise, swipe stops with the error message of the option
auto parse_long(char const * const text, char const * const message) -> long
{
  assert(text != nullptr);
  char * end = nullptr;
  errno = 0;
  auto const value = std::strtol(text, &end, decimal_base);
  if ((end == text) or (*end != '\0') or (errno == ERANGE))
  {
    fatal(message);
  }
  return value;
}

auto parse_double(char const * const text, char const * const message) -> double
{
  assert(text != nullptr);
  char * end = nullptr;
  errno = 0;
  auto const value = std::strtod(text, &end);
  if ((end == text) or (*end != '\0') or (errno == ERANGE) or
      (not std::isfinite(value)))
  {
    fatal(message);
  }
  return value;
}

// a value of an option, given by its name or by its number (the
// number of the enum value); nullptr: by number only
template <typename Value>
struct NamedValue
{
  char const * name;
  Value value;
};

// the value of an option given by its name or its number, checked
// where it is parsed: fatal (message) when it is neither one of the
// names nor one of the numbers of the table
template <typename Value, std::size_t count>
auto lookup_option(char const * const text,
                   std::array<NamedValue<Value>, count> const & table,
                   char const * const message) -> Value
{
  auto const by_name = std::find_if(table.begin(), table.end(),
                                    [text](NamedValue<Value> const & entry) -> bool {
                                      return (entry.name != nullptr) and
                                        (std::strcmp(text, entry.name) == 0);
                                    });
  if (by_name != table.end())
  {
    return by_name->value;
  }
  auto const number = parse_long(text, message);
  auto const by_number = std::find_if(table.begin(), table.end(),
                                      [number](NamedValue<Value> const & entry) -> bool {
                                        return static_cast<long>(entry.value) == number;
                                      });
  if (by_number != table.end())
  {
    return by_number->value;
  }
  fatal(message);
}

// the program of -p: a name, else its number (0 to 5)
auto parse_program(char const * const text) -> SymbolType
{
  static std::array<NamedValue<SymbolType>, 6> const programs {{
      { "blastn", SymbolType::blastn },
      { "blastp", SymbolType::blastp },
      { "blastx", SymbolType::blastx },
      { "tblastn", SymbolType::tblastn },
      { "tblastx", SymbolType::tblastx },
      { "sound", SymbolType::sound },
  }};
  return lookup_option(text, programs, "Illegal symbol type.");
}

// the query strands of -S: a name, else its number (1 to 3)
auto parse_strands(char const * const text) -> QueryStrands
{
  static std::array<NamedValue<QueryStrands>, 3> const names {{
      { "plus", QueryStrands::plus },
      { "minus", QueryStrands::minus },
      { "both", QueryStrands::both },
  }};
  return lookup_option(text, names, "Illegal query strands specified.");
}

// the output format of -m: its number (0, 5, 7, 8, 9 or 99)
auto parse_view(char const * const text) -> OutputFormat
{
  static std::array<NamedValue<OutputFormat>, 6> const output_formats {{
      { nullptr, OutputFormat::plain },
      { nullptr, OutputFormat::blast_xml },
      { nullptr, OutputFormat::xml },
      { nullptr, OutputFormat::tabular },
      { nullptr, OutputFormat::tabular_with_comments },
      { nullptr, OutputFormat::paralign_xml },
  }};
  return lookup_option(text, output_formats, "Illegal view type.");
}


// the effective database size accepts the real notation of blastall's
// -z (e.g. 7.06e+06, GitHub #9), but must be a non-negative integer
auto parse_dbsize(char const * const text) -> std::int64_t
{
  constexpr char const * message = "Illegal effective db size specified";
  constexpr auto upper_limit = static_cast<double>(std::numeric_limits<std::int64_t>::max());
  auto const value = parse_double(text, message);
  if ((value < 0.0) or (std::floor(value) < value) or (value >= upper_limit))
  {
    fatal(message);
  }
  return static_cast<std::int64_t>(value);
}

// a genetic code number of -Q and -D: one of the codes 1 to 23 that
// exist
auto is_known_gencode(long const code) -> bool
{
  return (code >= 1) and (code <= static_cast<long>(gencode_count)) and
    (gencode_names[static_cast<std::size_t>(code - 1)] != nullptr);
}

// the options of the command line, as parsed, before their defaults
// and checks
struct ParsedOptions
{
  Parameters parameters;
  // gap penalties not given on the command line take the default
  // values of the score matrix or of the symbol type; a penalty of
  // zero is a valid value (KI-6)
  bool gapopen_given = false;
  bool gapextend_given = false;
  // the dump mode (-N), checked with the other options by
  // check_parameters()
  long dump_mode = 0;
};

// parse the command line; -h and --version print and exit, an unknown
// option prints the usage and exits
auto parse_options(int argc, char * const * argv) -> ParsedOptions
{
  ParsedOptions options;
  auto & parameters = options.parameters;
  parameters.progname = argv[0];

  opterr = 1;
  constexpr char const * short_options = "d:i:M:q:r:G:E:S:v:b:c:u:e:k:a:m:p:x:C:Q:D:F:K:N:o:z:IHh";

  static std::array<struct option, 33> const long_options {{
    {"db",               required_argument, nullptr, 'd' },
    {"query",            required_argument, nullptr, 'i' },
    {"matrix",           required_argument, nullptr, 'M' },
    {"penalty",          required_argument, nullptr, 'q' },
    {"reward",           required_argument, nullptr, 'r' },
    {"gapopen",          required_argument, nullptr, 'G' },
    {"gapextend",        required_argument, nullptr, 'E' },
    {"strand",           required_argument, nullptr, 'S' },
    {"num_descriptions", required_argument, nullptr, 'v' },
    {"num_alignments",   required_argument, nullptr, 'b' },
    {"show_best",        required_argument, nullptr, 'B' },
    {"min_score",        required_argument, nullptr, 'c' },
    {"max_score",        required_argument, nullptr, 'u' },
    {"evalue",           required_argument, nullptr, 'e' },
    {"minevalue",        required_argument, nullptr, 'k' },
    {"num_threads",      required_argument, nullptr, 'a' },
    {"outfmt",           required_argument, nullptr, 'm' },
    {"symtype",          required_argument, nullptr, 'p' },
    {"taxidlist",        required_argument, nullptr, 'x' },
    {"taxid",            required_argument, nullptr, 'x' },  /* alias (2.1.1 and older) */
    {"comp_based_stats", required_argument, nullptr, 'C' },
    {"query_gencode",    required_argument, nullptr, 'Q' },
    {"db_gencode",       required_argument, nullptr, 'D' },
    {"filter",           required_argument, nullptr, 'F' },
    {"subalignments",    required_argument, nullptr, 'K' },
    {"dump",             required_argument, nullptr, 'N' },
    {"out",              required_argument, nullptr, 'o' },
    {"dbsize",           required_argument, nullptr, 'z' },
    {"show_gis",         no_argument,       nullptr, 'I' },
    {"show_taxid",       no_argument,       nullptr, 'H' },
    {"help",             no_argument,       nullptr, 'h' },
    {"version",          no_argument,       nullptr, 'V' },
    { nullptr, 0, nullptr, 0 },
  }};
  
  int option_index = 0;
  
  while (true)
    {
      int const c = getopt_long(argc, argv, short_options, long_options.data(), &option_index);
      if (c == -1)
      {
	break;
      }

      switch(c)
	{
	case 'a':
	  /* threads */
	  parameters.threads = parse_long(optarg, "Illegal number of threads specified");
	  break;
	  
	case 'b':
	  /* alignments */
	  parameters.alignments = parse_long(optarg, "Illegal number of alignments specified.");
	  break;

	case 'B':
	  /* long option only: blastall's -B is the number of concatenated
	     queries */
	  parameters.show_best = parse_long(optarg, "Illegal number of best scores specified.");
	  break;
	  
	case 'c':
	  /* min score threshold */
	  parameters.minscore = parse_long(optarg, "Illegal minimum score specified.");
	  break;
	  
	case 'C':
	  /* composition-based adjustments */
	  if ((not equal_ignoring_case(optarg, "F")) && (strcmp(optarg, "0") != 0))
	  {
	    fatal("Composition-based score adjustments not supported.");
	  }
	  break;

	case 'd':
	  /* database */
	  parameters.databasename = optarg;
	  break;
	  
	case 'D':
	  /* database genetic code */
	  parameters.db_gencode = parse_long(optarg, "Illegal database genetic code specified.");
	  break;
	  
	case 'e':
	  /* evalue */
	  parameters.expect = parse_double(optarg, "Illegal expect value specified.");
	  break;
	  
	case 'E':
	  /* gap extend */
	  parameters.gapextend = parse_long(optarg, "Illegal gap penalties.");
	  options.gapextend_given = true;
	  break;
	  
	case 'F':
	  /* filter */
	  if ((strlen(optarg) != 0) && (not equal_ignoring_case(optarg, "F")))
	  {
	    fatal("Query sequence filtering not supported.");
	  }
	  break;
	  
	case 'G':
	  /* gap open */
	  parameters.gapopen = parse_long(optarg, "Illegal gap penalties.");
	  options.gapopen_given = true;
	  break;
	  
	case 'h':
	  args_help(stdout, parameters.progname);
	  exit(0);
	  break;

	case 'V':
	  /* long option only: -v is --num_descriptions */
	  args_version(stdout);
	  exit(0);
	  break;
	  
	case 'H':
	  /* show_taxid */
	  parameters.show_taxid = TaxidInfo::shown;
	  break;
	  
	case 'i':
	  /* query */
	  parameters.queryname = optarg;
	  break;
	  
	case 'I':
	  /* show_gis */
	  parameters.show_gis = GiNumbers::shown;
	  break;
	  
	case 'k':
	  /* min evalue threshold */
	  parameters.minexpect = parse_double(optarg, "Illegal minimum expect value specified.");
	  break;
	  
	case 'K':
	  /* subalignments */
	  parameters.subalignments = parse_long(optarg, "Illegal number of subalignments specified.");
	  break;
	  
	case 'm':
	  /* view */
	  parameters.view = parse_view(optarg);
	  break;
	  
	case 'M':
	  /* matrix */
	  parameters.matrixname = optarg;
	  break;
	  
	case 'N':
	  /* dump */
	  options.dump_mode = parse_long(optarg, "Illegal dump mode.");
	  break;
	  
	case 'o':
	  /* output file */
	  parameters.outfile = optarg;
	  break;
	  
	case 'p':
	  /* symtype */
	  parameters.symtype = parse_program(optarg);
	  break;
	  
	case 'q':
	  /* penalty */
	  parameters.mismatchscore = parse_long(optarg, "Illegal mismatch penalty specified.");
	  break;
	  
	case 'Q':
	  /* query genetic code */
	  parameters.query_gencode = parse_long(optarg, "Illegal query genetic code specified.");
	  break;
	  
	case 'r':
	  /* reward */
	  parameters.matchscore = parse_long(optarg, "Illegal match reward specified.");
	  break;
	  
	case 'S':
	  parameters.querystrands = parse_strands(optarg);
	  break;

	case 'u':
	  /* maxscore */
	  parameters.maxscore = parse_long(optarg, "Illegal maximum score specified.");
	  break;
	  
	case 'v':
	  /* max matches shown */
	  parameters.maxmatches = parse_long(optarg, "Illegal number of descriptions specified.");
	  break;
	  
	case 'x':
	  /* taxid filename */
	  parameters.taxidfilename = optarg;
	  break;
	  
	case 'z':
	  /* effective db size */
	  parameters.effdbsize = parse_dbsize(optarg);
	  break;
	  
	case '?':
	default:
	  args_usage(stdout, parameters.progname);
	  exit(1);
	  break;
	}
    }

  return options;
}

// the gap penalties and the score matrix not given on the command line
// take their default values
auto set_default_penalties(ParsedOptions & options) -> void
{
  auto & parameters = options.parameters;
  if (parameters.symtype == SymbolType::blastn)
  {
    if (not options.gapopen_given)
    {
      parameters.gapopen = default_blastn_gapopen;
    }
    if (not options.gapextend_given)
    {
      parameters.gapextend = default_blastn_gapextend;
    }
  }
  else if (parameters.symtype != SymbolType::sound)
  {
    if (strlen(parameters.matrixname) == 0)
    {
      parameters.matrixname = default_matrixname;
    }

    auto const defaults = stats_getprefs(parameters.matrixname);
    if (defaults.found)
    {
      if (not options.gapopen_given)
      {
	parameters.gapopen = defaults.penalties.open;
      }
      if (not options.gapextend_given)
      {
	parameters.gapextend = defaults.penalties.extend;
      }
    }
    else
    {
      // no default for this matrix: a penalty not given is zero
      if ((not options.gapopen_given) && (not options.gapextend_given))
      {
	fatal("Unknown score matrix. Gap penalties must be specified (-G and -E).");
      }
    }
  }
  else if (parameters.symtype == SymbolType::sound)
  {
    if (strlen(parameters.matrixname) == 0)
    {
      parameters.matrixname = default_sound_matrixname;
    }
    if (not options.gapopen_given)
    {
      parameters.gapopen = default_sound_gapopen;
    }
    if (not options.gapextend_given)
    {
      parameters.gapextend = default_sound_gapextend;
    }
  }

  parameters.gapopenextend = parameters.gapopen + parameters.gapextend;
}

// the values and combinations of the options (fatal error otherwise),
// and the dump mode (-N) once checked
auto check_parameters(Parameters & parameters, long const dump_mode) -> void
{
  if (parameters.effdbsize < 0)
  {
    fatal("Illegal effective db size specified");
  }

  if ((parameters.threads < 1) || (parameters.threads > max_threads))
  {
    fatal("Illegal number of threads specified");
  }

  if (strlen(parameters.databasename) == 0)
  {
    fatal("No database specified.");
  }

  if ((parameters.gapopen < 0) || (parameters.gapextend < 0) || ((parameters.gapopen + parameters.gapextend) < 1))
  {
    fatal("Illegal gap penalties.");
  }

  if ((parameters.querystrands == QueryStrands::minus) && ((parameters.symtype == SymbolType::blastp) || (parameters.symtype == SymbolType::tblastn)))
  {
    fatal("Illegal strand specified for protein query.");
  }

  if (not is_known_gencode(parameters.query_gencode))
  {
    fatal("Illegal query genetic code specified.");
  }

  if (not is_known_gencode(parameters.db_gencode))
  {
    fatal("Illegal database genetic code specified.");
  }

  if ((dump_mode < 0) || (dump_mode > 2))
  {
    fatal("Illegal dump mode.");
  }
  parameters.dump = static_cast<DumpMode>(dump_mode);

  /* ranges of the result limits (KI-7, KI-9) */
  if (parameters.maxmatches < 0)
  {
    fatal("Illegal number of descriptions specified.");
  }

  if (parameters.alignments < 0)
  {
    fatal("Illegal number of alignments specified.");
  }

  if (parameters.show_best < 0)
  {
    fatal("Illegal number of best scores specified.");
  }

  /* scores below 1 are not alignments ("Internal error in align
     function.") */
  if (parameters.minscore < 1)
  {
    fatal("Illegal minimum score specified.");
  }

  if (parameters.maxscore < 0)
  {
    fatal("Illegal maximum score specified.");
  }

  if (parameters.expect <= 0.0)
  {
    fatal("Illegal expect value specified.");
  }

  if (parameters.minexpect < 0.0)
  {
    fatal("Illegal minimum expect value specified.");
  }
}

}  // anonymous namespace

auto args_init(int argc, char * const * argv) -> Parameters
{
  auto options = parse_options(argc, argv);
  set_default_penalties(options);
  check_parameters(options.parameters, options.dump_mode);
  return options.parameters;
}
