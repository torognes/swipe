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

#include "print_view.h"  // fprint, fprint_spaces
#include "view.h"  // make_view, View
#include "asnparse.h"  // Parser, DeflineText, HeaderLayout, parse_getdeflinecount, ...
#include "fatal.h"  // fatal
#include "hits/xml_print.h"  // xml_putc
#include "parameters.h"  // GiNumbers, TaxidInfo
#include "taxid_filter.h"  // TaxidFilter
#include <algorithm>  // std::min
#include <array>
#include <cassert>
#include <climits>  // CHAR_BIT
#include <cstddef>  // std::ptrdiff_t, std::size_t
#include <cstdio>  // fprintf, std::FILE
#include <cstring>  // std::memcpy, std::strlen
#include <iterator>  // std::next
#include <string>
#include <vector>

/* http://selab.janelia.org/people/farrarm/blastdbfmtv4/blastdbfmt.html */

struct asnparse_info
{
  char const * header_p;
  char const * header_end;
  
  std::string parsed_string;
  unsigned long parsed_integer;
  
  unsigned char ch;
  unsigned char obj;
  unsigned char len;
  
  std::string name;
  std::string accession;
  std::string release;
  unsigned long version;
  unsigned long taxid;
  unsigned long memberships;
  unsigned long links;
  
  std::string pdb_molid;
  long pdb_chain;
  std::string pdb_chain_id;
  
  std::string gnl_db;
  std::string gnl_id_string;
  unsigned long gnl_id_integer;
  
  unsigned long pat_sequence;
  std::string pat_country;
  bool pat_granted = false;  // the last patent id parsed was granted (number), not applied for
  std::string pat_id;

  std::string id;
  std::string title;
  
  std::string defline;

  GiNumbers show_gis;
  TaxidInfo show_taxid;
  long indent;
  TaxidFilter const * taxids;  // the -x filter of the database
  unsigned long maxlen;
  unsigned long memb;
  long linelen;
  long maxdeflines;
  DeflineText text;
  Escaping escaping;
};

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// a parsed string stored the way the C parser strcpy()'d it: up to
// its first NUL, if the VisibleString contains one (assigned in place:
// the capacity of the target is reused from one header to the next)
auto assign_up_to_nul(std::string & target, std::string const & text) -> void
{
  target.assign(text.c_str(), std::strlen(text.c_str()));
}

// The headers are NCBI's Blast-def-line-set, encoded with the Basic
// Encoding Rules of ASN.1 (ITU-T X.690) as makeblastdb writes them:
// constructed types with an indefinite length, closed by an
// end-of-contents, and context tags [n] for the n-th field of a
// SEQUENCE or the n-th alternative of a CHOICE.
namespace ber {

constexpr unsigned char end_of_contents = 0x00;
constexpr unsigned char sequence = 0x30;  // SEQUENCE, SEQUENCE OF
// a length above long_form is followed by (length - long_form) bytes
// of length (big-endian), at most max_length_bytes here
constexpr unsigned char long_form = 0x80;
constexpr unsigned char max_length_bytes = 4;
// the INTEGER values of the headers fit in 4 bytes (big-endian)
constexpr unsigned long max_integer_bytes = 4;
constexpr unsigned char context_tag_0 = 0xA0;  // [0], constructed

}  // namespace ber

// the fields of the NCBI types read here (blastdb.asn, seqloc.asn,
// general.asn, biblio.asn), in the order of their context tags
enum struct BlastDefLine : unsigned char { title, seqid, taxid, memberships, links, other_info };
enum struct SeqId : unsigned char { local, gibbsq, gibbmt, giim, genbank, embl, pir, swissprot,
                                    patent, other, general, gi, ddbj, prf, pdb, tpg, tpe, tpd,
                                    gpipe, named_annot_track };
enum struct TextseqId : unsigned char { name, accession, release, version };
enum struct ObjectId : unsigned char { id, str };
enum struct Dbtag : unsigned char { db, tag };
enum struct IdPat : unsigned char { country, id, doc_type };
enum struct IdPatId : unsigned char { number, app_number };
enum struct PatentSeqId : unsigned char { seqid, cit };
enum struct GiimportId : unsigned char { id, db, release };
enum struct Date : unsigned char { str, std };
enum struct DateStd : unsigned char { year, month, day, season, hour, minute, second };
enum struct PdbSeqId : unsigned char { mol, chain, rel, chain_id };

// the context tag [n] of a field
template <typename Field>
constexpr auto tag(Field const field) -> unsigned char
{
  return static_cast<unsigned char>(ber::context_tag_0 + static_cast<unsigned char>(field));
}

auto nextch(asnparse_info & p) -> void
{
  if (p.header_p < p.header_end)
  {
    p.ch = static_cast<unsigned char>(*p.header_p);
    p.header_p = std::next(p.header_p);
  }
  else
  {
    p.ch = 0;
  }
}

auto nextobj(asnparse_info & p) -> void
{
  p.obj = p.ch;
  nextch(p);
  p.len = p.ch;
  nextch(p);
}

auto match_obj(asnparse_info & p, unsigned short x) -> void
{

  if (p.obj != x)
    {
      fprintf(stderr, "Unexpected object %2x, expected %2x.\n", p.obj, x);
      fatal("Error parsing binary ASN.1 in database sequence definition.");
    }
  nextobj(p);
}

auto parse_integer(asnparse_info & p) -> void
{

  p.parsed_integer = 0;

  unsigned long const length = p.len;

  //  match_obj(0x02);

  if ((length > 0) && (length <= ber::max_integer_bytes))
    {
      for(unsigned long i = 0; i < length; i++)
      {
	//	printf("%02x ", ch);
	p.parsed_integer = (p.parsed_integer << CHAR_BIT) | p.ch;
	nextch(p);
      }
    }
  else
    {
      fprintf(stderr, "Illegal length of integer object (%02x).\n", p.len);
      fatal("Error parsing binary ASN.1 in database sequence definition.");
    }
  nextobj(p);
}

auto parse_visiblestring(asnparse_info & p) -> void
{

  unsigned long length = p.len;

  // the long form: the length is in the next 1 to 4 bytes (a length
  // byte of exactly long_form, the indefinite form, is not decoded:
  // strings are always written with a definite length)
  if (p.len > ber::long_form)
    {
      auto const length_bytes = static_cast<unsigned char>(p.len - ber::long_form);
      if (length_bytes > ber::max_length_bytes)
	{
	  fprintf(stderr, "Error: illegal string length (%02x).\n", p.len);
	  fatal("Error parsing binary ASN.1 in database sequence definition.");
	}
      length = 0;
      for (unsigned char i = 0; i < length_bytes; i++)
	{
	  length = (length << CHAR_BIT) | p.ch;
	  nextch(p);
	}
    }
  
  //  printf("length=%lu ", length);

  // the string must end within the header: the current byte and the
  // bytes after it (KI-45: zeros were read past the end, and a length
  // of gigabytes exhausted the memory)
  auto const available = static_cast<unsigned long>(std::distance(p.header_p, p.header_end)) + 1;
  if (length > available)
    {
      fprint(stderr, "Error: string longer than the header (");
      fprint_integer(stderr, length);
      fprint(stderr, " bytes).\n");
      fatal("Error parsing binary ASN.1 in database sequence definition.");
    }

  // the current byte, then the length - 1 bytes after it, all within
  // the header: one copy instead of a nextch() per byte
  p.parsed_string.clear();
  if (length > 0)
    {
      auto const rest = static_cast<std::ptrdiff_t>(length - 1);
      p.parsed_string += static_cast<char>(p.ch);
      p.parsed_string.append(p.header_p, static_cast<std::size_t>(rest));
      p.header_p = std::next(p.header_p, rest);
      nextch(p);  // the byte after the string
    }


  //  printf("(len=%lu, psl=%lu) ", length, parsed_string_length);

  nextobj(p);
}

auto parse_object_id(asnparse_info & p) -> void
{
  p.gnl_id_integer = 0;
  p.gnl_id_string.clear();

  switch(p.obj)
  {
  case tag(ObjectId::id):
    match_obj(p, tag(ObjectId::id));
    parse_integer(p);
    p.gnl_id_integer = p.parsed_integer;
    match_obj(p, ber::end_of_contents);
    break;
  case tag(ObjectId::str):
    match_obj(p, tag(ObjectId::str));
    parse_visiblestring(p);
    assign_up_to_nul(p.gnl_id_string, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
    break;
  default:
    break;
  }
}

auto parse_dbtag(asnparse_info & p) -> void
{
  p.gnl_db.clear();

  match_obj(p, ber::sequence);

  match_obj(p, tag(Dbtag::db));
  parse_visiblestring(p);
  assign_up_to_nul(p.gnl_db, p.parsed_string);  // up to a NUL, as strcpy()
  match_obj(p, ber::end_of_contents);

  match_obj(p, tag(Dbtag::tag));
  parse_object_id(p);
  match_obj(p, ber::end_of_contents);

  match_obj(p, ber::end_of_contents);
}

auto parse_id_pat(asnparse_info & p) -> void
{
  p.pat_country.clear();
  p.pat_id.clear();

  match_obj(p, ber::sequence);

  /* Country */
  match_obj(p, tag(IdPat::country));
  parse_visiblestring(p);
  assign_up_to_nul(p.pat_country, p.parsed_string);  // up to a NUL, as strcpy()
  match_obj(p, ber::end_of_contents);

  /* id */
  match_obj(p, tag(IdPat::id));
  switch(p.obj)
  {
  case tag(IdPatId::number):
    match_obj(p, tag(IdPatId::number));
    /* granted patent number */
    p.pat_granted = true;
    parse_visiblestring(p);
    assign_up_to_nul(p.pat_id, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
    break;
  case tag(IdPatId::app_number):
    match_obj(p, tag(IdPatId::app_number));
    /* patent application number */
    p.pat_granted = false;
    parse_visiblestring(p);
    assign_up_to_nul(p.pat_id, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
    break;
  default:
    break;
  }
  match_obj(p, ber::end_of_contents);

  if(p.obj == tag(IdPat::doc_type))
  {
    /* doc type */
    match_obj(p, tag(IdPat::doc_type));
    parse_visiblestring(p);
    match_obj(p, ber::end_of_contents);
  }

  match_obj(p, ber::end_of_contents);
}

auto parse_patent_seq_id(asnparse_info & p) -> void
{
  match_obj(p, ber::sequence);

  /* sequence number in patent */
  match_obj(p, tag(PatentSeqId::seqid));
  parse_integer(p);
  p.pat_sequence = p.parsed_integer;
  match_obj(p, ber::end_of_contents);

  /* citation */
  match_obj(p, tag(PatentSeqId::cit));
  parse_id_pat(p);
  match_obj(p, ber::end_of_contents);

  match_obj(p, ber::end_of_contents);
}

auto parse_textseq_id(asnparse_info & p) -> void
{
  p.name.clear();
  p.accession.clear();
  p.release.clear();
  p.version = 0;

  match_obj(p, p.obj);
  if (p.obj == tag(TextseqId::name))
  {
    match_obj(p, tag(TextseqId::name));
    parse_visiblestring(p);
    assign_up_to_nul(p.name, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
  }
  if (p.obj == tag(TextseqId::accession))
  {
    match_obj(p, tag(TextseqId::accession));
    parse_visiblestring(p);
    assign_up_to_nul(p.accession, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
  }
  if (p.obj == tag(TextseqId::release))
  {
    match_obj(p, tag(TextseqId::release));
    parse_visiblestring(p);
    assign_up_to_nul(p.release, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
  }
  if (p.obj == tag(TextseqId::version))
  {
    match_obj(p, tag(TextseqId::version));
    parse_integer(p);
    p.version = p.parsed_integer;
    match_obj(p, ber::end_of_contents);
  }
  match_obj(p, ber::end_of_contents);
}

auto parse_gi_import_id(asnparse_info & p) -> void
{
  match_obj(p, ber::sequence);

  match_obj(p, tag(GiimportId::id));
  parse_integer(p);
  match_obj(p, ber::end_of_contents);

  if (p.obj == tag(GiimportId::db))
  {
    match_obj(p, tag(GiimportId::db));
    parse_visiblestring(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(GiimportId::release))
  {
    match_obj(p, tag(GiimportId::release));
    parse_visiblestring(p);
    match_obj(p, ber::end_of_contents);
  }

  match_obj(p, ber::end_of_contents);
}

auto parse_date_std(asnparse_info & p) -> void
{
  match_obj(p, ber::sequence);

  match_obj(p, tag(DateStd::year));
  parse_integer(p); // year
  match_obj(p, ber::end_of_contents);

  if (p.obj == tag(DateStd::month))
  {
    match_obj(p, tag(DateStd::month));
    parse_integer(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(DateStd::day))
  {
    match_obj(p, tag(DateStd::day));
    parse_integer(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(DateStd::season))
  {
    match_obj(p, tag(DateStd::season));
    parse_visiblestring(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(DateStd::hour))
  {
    // the hour [4] (KI-41: it was matched with the tag of the minute)
    match_obj(p, tag(DateStd::hour));
    parse_integer(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(DateStd::minute))
  {
    match_obj(p, tag(DateStd::minute));
    parse_integer(p);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(DateStd::second))
  {
    match_obj(p, tag(DateStd::second));
    parse_integer(p);
    match_obj(p, ber::end_of_contents);
  }

  match_obj(p, ber::end_of_contents);
}

auto parse_date(asnparse_info & p) -> void
{
  unsigned char const object = p.obj;
  match_obj(p, object);
  switch(object)
  {
  case tag(Date::str):
    parse_visiblestring(p);
    break;
  case tag(Date::std):
    parse_date_std(p);
    break;
  default:
    break;
  }
  match_obj(p, ber::end_of_contents);
}

auto parse_pdb_seq_id(asnparse_info & p) -> void
{
  p.pdb_molid.clear();
  p.pdb_chain = ' ';  // the default chain of a PDB-seq-id (32)
  p.pdb_chain_id.clear();

  match_obj(p, ber::sequence);

  match_obj(p, tag(PdbSeqId::mol));
  parse_visiblestring(p);
  assign_up_to_nul(p.pdb_molid, p.parsed_string);  // up to a NUL, as strcpy()
  match_obj(p, ber::end_of_contents);

  if (p.obj == tag(PdbSeqId::chain))
  {
    match_obj(p, tag(PdbSeqId::chain));
    parse_integer(p); // default = 32 = @
    p.pdb_chain = static_cast<long>(p.parsed_integer);
    match_obj(p, ber::end_of_contents);
  }

  if (p.obj == tag(PdbSeqId::rel))
  {
    match_obj(p, tag(PdbSeqId::rel));
    parse_date(p);
    match_obj(p, ber::end_of_contents);
  }

  // chain-id [3] (VisibleString, optional): chain names of any length
  // and case, written by current versions of makeblastdb (KI-22)
  if (p.obj == tag(PdbSeqId::chain_id))
  {
    match_obj(p, tag(PdbSeqId::chain_id));
    parse_visiblestring(p);
    assign_up_to_nul(p.pdb_chain_id, p.parsed_string);  // up to a NUL, as strcpy()
    match_obj(p, ber::end_of_contents);
  }

  match_obj(p, ber::end_of_contents);
}

// p.id = id
auto set_id(asnparse_info & p, std::string const & id) -> void
{
  p.id = id;
}

auto show_seq_id(asnparse_info & p, char const * dbi) -> void
{
  char const * db = dbi;
  if ((strcmp(db, "sp") == 0) && (p.release == "unreviewed"))
  {
    db = "tr";
  }
  if (p.version != 0U)
  {
    set_id(p, std::string(db) + "|" + p.accession + "." +
           std::to_string(p.version) + "|" + p.name);
  }
  else
  {
    set_id(p, std::string(db) + "|" + p.accession + "|" + p.name);
  }
}

auto show_id_int(asnparse_info & p, char const * db) -> void
{
  set_id(p, std::string(db) + "|" + std::to_string(p.parsed_integer));
}

auto show_pat(asnparse_info & p) -> void
{
  set_id(p, std::string(p.pat_granted ? "pat" : "pgp") + "|" +
         p.pat_country + "|" + p.pat_id + "|" +
         std::to_string(p.pat_sequence));
}

auto parse_seq_id(asnparse_info & p) -> void
{
  /* http://www.ncbi.nlm.nih.gov/books/NBK7183/?rendertype=table&id=ch_demo.T5 */

  static constexpr std::array<char const *, 20> dbstr {{
      "lcl", "bbs", "bbm", "gim", "gb", "emb", "pir", "sp", "pat", "ref",
      "gnl", "gi", "dbj", "prf", "pdb", "tpg", "tpe", "tpd", "gpp", "nat", }};

  p.id.clear();
  p.name.clear();
  p.accession.clear();
  p.version = 0;

  unsigned char const object = p.obj;
  match_obj(p, object);
  
  char const * db = "";
  if ((object >= tag(SeqId::local)) && (object <= tag(SeqId::named_annot_track)))
  {
    db = dbstr[static_cast<std::size_t>(object - tag(SeqId::local))];
  }
  
  switch(object)
  {
  case tag(SeqId::genbank):
  case tag(SeqId::embl):
  case tag(SeqId::pir):
  case tag(SeqId::swissprot):
  case tag(SeqId::other):
  case tag(SeqId::ddbj):
  case tag(SeqId::prf):
  case tag(SeqId::tpg):
  case tag(SeqId::tpe):
  case tag(SeqId::tpd):
  case tag(SeqId::gpipe):
  case tag(SeqId::named_annot_track):
    parse_textseq_id(p);
    show_seq_id(p, db);
    break;

  case tag(SeqId::gibbsq):
  case tag(SeqId::gibbmt):
    parse_integer(p);
    show_id_int(p, db);
    break;

  case tag(SeqId::local):
    parse_object_id(p);
    if (not p.gnl_id_string.empty())
    {
      set_id(p, std::string(db) + "|" + p.gnl_id_string);
    }
    else
    {
      set_id(p, std::string(db) + "|" + std::to_string(p.gnl_id_integer));
    }
    break;

  case tag(SeqId::giim):
    parse_gi_import_id(p);
    show_id_int(p, db);
    break;

  case tag(SeqId::patent):
    parse_patent_seq_id(p);
    show_pat(p);
    break;

  case tag(SeqId::general):
    parse_dbtag(p);
    if (not p.gnl_id_string.empty())
    {
      set_id(p, std::string(db) + "|" + p.gnl_db + "|" + p.gnl_id_string);
    }
    else
    {
      set_id(p, std::string(db) + "|" + p.gnl_db + "|" +
             std::to_string(p.gnl_id_integer));
    }
    break;

  case tag(SeqId::gi):
    parse_integer(p);
    if (p.show_gis == GiNumbers::shown)
    {
      show_id_int(p, db);
    }
    break;

  case tag(SeqId::pdb):
    parse_pdb_seq_id(p);
    if (not p.pdb_chain_id.empty())
    {
      // the chain name is shown as is, as done by BLAST+ (KI-22)
      set_id(p, std::string(db) + "|" + p.pdb_molid + "|" + p.pdb_chain_id);
      break;
    }
    {
      // a lowercase chain letter is shown as two uppercase letters
      // (e.g. chain 'a' -> "AA")
      auto const chain = (p.pdb_chain > '_') ?
        std::string(2, static_cast<char>(p.pdb_chain - ('a' - 'A'))) :
        std::string(1, static_cast<char>(p.pdb_chain));
      set_id(p, std::string(db) + "|" + p.pdb_molid + "|" + chain);
    }
    break;

  default:
    break;
  }

  match_obj(p, ber::end_of_contents);
}

auto parse_blast_def_line(asnparse_info & p) -> void
{
  match_obj(p, ber::sequence);

  if (p.obj == ber::end_of_contents)
  {
    fatal("Missing defline.");
  }

  std::string seqids;

  p.defline.clear();
  p.title = "unnamed protein product";
  p.taxid = 0;
  p.memberships = 0;
  p.links = 0;

  if (p.obj == tag(BlastDefLine::title))
    {
      match_obj(p, tag(BlastDefLine::title));
      parse_visiblestring(p);
      assign_up_to_nul(p.title, p.parsed_string);  // up to a NUL, as strcpy()
      match_obj(p, ber::end_of_contents);
    }

  if (p.obj == tag(BlastDefLine::seqid))
    {
      match_obj(p, tag(BlastDefLine::seqid));
      match_obj(p, ber::sequence);
      while(p.obj != ber::end_of_contents)
      {
	parse_seq_id(p);
	if (not seqids.empty())
	{
	  seqids += "|";
	}
	seqids += p.id;
      }
      match_obj(p, ber::end_of_contents);
      match_obj(p, ber::end_of_contents);
    }

  if (p.obj == tag(BlastDefLine::taxid))
    {
      match_obj(p, tag(BlastDefLine::taxid));
      parse_integer(p);
      p.taxid = p.parsed_integer;
      match_obj(p, ber::end_of_contents);
    }
  if (p.obj == tag(BlastDefLine::memberships))
    {
      match_obj(p, tag(BlastDefLine::memberships));
      match_obj(p, ber::sequence);
      while(p.obj != ber::end_of_contents)
      {
	parse_integer(p);
	p.memberships = p.parsed_integer;
      }
      match_obj(p, ber::end_of_contents);
      match_obj(p, ber::end_of_contents);
    }
  if (p.obj == tag(BlastDefLine::links))
    {
      match_obj(p, tag(BlastDefLine::links));
      match_obj(p, ber::sequence);
      while(p.obj != ber::end_of_contents)
      {
	parse_integer(p);
	p.links = p.parsed_integer;
      }
      match_obj(p, ber::end_of_contents);
      match_obj(p, ber::end_of_contents);
    }
  if (p.obj == tag(BlastDefLine::other_info))
    {
      match_obj(p, tag(BlastDefLine::other_info));
      match_obj(p, ber::sequence);
      while (p.obj != ber::end_of_contents)
      {
	parse_integer(p);
      }
      match_obj(p, ber::end_of_contents);
      match_obj(p, ber::end_of_contents);
    }

  match_obj(p, ber::end_of_contents);
  
  p.defline += seqids;
  
  if (p.show_taxid == TaxidInfo::shown)
    {
      if (p.taxid != 0U)
	{
	  p.defline += "|taxid|" + std::to_string(p.taxid);
	}
      if (p.links != 0U)
	{
	  p.defline += "|link|" + std::to_string(p.links);
	}
      if (p.memberships != 0U)
	{
	  p.defline += "|memb|" + std::to_string(p.memberships);
	}
    }

    if ((not p.defline.empty()) && (not p.title.empty()))
    {
      p.defline += " ";
    }

  p.defline += p.title;
}

// the length of the ellipsis ("...") that ends a truncated defline
constexpr unsigned long ellipsis_length = 3;

auto show_deflines(std::FILE * const out, asnparse_info const & p,
                   std::vector<std::string> & deflinetable) -> void
{
  auto const deflines = static_cast<long>(deflinetable.size());
  for (long x = 0; x < std::min(deflines, p.maxdeflines); x++)
  {
    auto & defline = deflinetable[static_cast<std::size_t>(x)];

    unsigned long pos = 0;
    // up to its first NUL, as strlen() read it (npos: no NUL)
    unsigned long const length = std::min(defline.find('\0'), defline.size());
    unsigned long show = length;
    if ((p.maxlen != 0U) && (show > p.maxlen))
    {
      show = p.maxlen;
    }

    // a truncated defline ends with an ellipsis
    if ((show < length) && (show >= ellipsis_length))
    {
      defline.replace(show - ellipsis_length, ellipsis_length, ellipsis_length, '.');
    }
    auto const text = make_view(defline).first(show);

    long line = 0;
    while (pos < show)
    {
      long col = 0;
	
      if (p.maxdeflines > 1)
      {
	// indentation

	if ((line != 0) and (col < 1 + p.indent))
	{
	  fprint_spaces(out, static_cast<std::size_t>(1 + p.indent - col));
	  col = 1 + p.indent;
	}
	else
	{
	  fprint(out, (x != 0) ? ' ' : '>');
	  col++;
	}
      }
	
      // defline

      while((pos < show) && (col < p.linelen))
      {
	char const c = text[pos];
	if ((p.text == DeflineText::identifier) && (c == ' '))
	{
	  pos = show;
	}
	else
	{
	  if (p.escaping == Escaping::xml)
	  {
	    xml_putc(out, text[pos]);
	  }
	  else
	  {
	    fprint(out, text[pos]);
	  }
	  pos++;
	  col++;
	}
      }
	
      // padding

      if ((p.linelen < LONG_MAX) and (col < p.linelen))
      {
	fprint_spaces(out, static_cast<std::size_t>(p.linelen - col));
      }

      if (p.maxdeflines > 1)
      {
	fprint(out, '\n');
      }

      line++;
    }
    
  }
}

// a Blast-def-line-set: each defline that passes the taxid and
// membership filters is handed to accept()
template <typename Accept>
auto parse_blast_def_line_set(asnparse_info & p, Accept accept) -> void
{
  match_obj(p, ber::sequence);

  while (p.obj != ber::end_of_contents)
    {
      p.defline.clear();
      parse_blast_def_line(p);
      if (p.taxids->check(static_cast<long>(p.taxid)) and ((p.memberships & p.memb) == p.memb))
      {
	accept(p.defline);
      }
    }
  
  match_obj(p, ber::end_of_contents);
}

auto parse_deflines(asnparse_info & p) -> std::vector<std::string>
{
  std::vector<std::string> deflinetable;
  parse_blast_def_line_set(p, [&deflinetable](std::string const & defline) -> void
                           { deflinetable.emplace_back(defline); });
  return deflinetable;
}

auto count_deflines(asnparse_info & p) -> long
{
  long deflines = 0;
  parse_blast_def_line_set(p, [&deflines](std::string const & /* defline */) -> void
                           { ++deflines; });
  return deflines;
}

// the parser at the first object of a header (inline: called for
// every database sequence by parse_getdeflinecount() with -x)
inline auto start_header(asnparse_info & p, View<char> const header) -> void
{
  p.header_p = header.begin();
  p.header_end = header.end();
  p.parsed_string.clear();
  p.parsed_integer = 0;
  nextch(p);
  nextobj(p);
}

}  // anonymous namespace

auto parser_create(TaxidInfo const show_taxid) -> Parser
{
  // default-initialized (not zero-filled), as the former xmalloc()
  Parser p(new asnparse_info);
  p->show_taxid = show_taxid;
  return p;
}

auto ParserDelete::operator()(asnparse_info * const parser) const noexcept -> void
{
  delete parser;
}

auto parse_getdeflines(asnparse_info & p, View<char> const header, long memb, TaxidFilter const & taxids, GiNumbers const show_gis) -> std::vector<std::string>
{
  p.show_gis = show_gis;
  p.indent = 0;
  p.maxlen = 0;
  p.memb = static_cast<unsigned long>(memb);
  p.taxids = & taxids;
  p.linelen = LONG_MAX;
  p.maxdeflines = LONG_MAX;
  p.text = DeflineText::full;

  start_header(p, header);

  return parse_deflines(p);
}

auto parse_header(std::FILE * const out, asnparse_info & p, View<char> const header,
		  long memb, TaxidFilter const & taxids, HeaderLayout const & layout) -> void
{
  p.escaping = layout.escaping;
  p.show_gis = layout.show_gis;
  p.indent = layout.indent;
  assert(layout.maxlen >= 0);
  p.maxlen = static_cast<unsigned long>(layout.maxlen);
  p.memb = static_cast<unsigned long>(memb);
  p.taxids = & taxids;
  p.linelen = layout.linelen;
  p.maxdeflines = layout.maxdeflines;
  p.text = layout.text;

  start_header(p, header);

  auto deflinetable = parse_deflines(p);
  show_deflines(out, p, deflinetable);
}

auto parse_getdeflinecount(asnparse_info & p, View<char> const header,
			   long memb, TaxidFilter const & taxids) -> long
{
  p.show_gis = GiNumbers::hidden;
  p.memb = static_cast<unsigned long>(memb);
  p.taxids = & taxids;

  start_header(p, header);

  return count_deflines(p);
}
