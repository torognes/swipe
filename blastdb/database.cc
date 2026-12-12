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

#include "swipe.h"
#include "print_view.h"  // as_c_string, fprint
#include "blastdb/alias.h"  // al_info_t, db_read_alias, get_path, addpath
#include "blastdb/file.h"  // MemoryMap
#include "blastdb/volume.h"  // MappedFile, Volume, VolumeTable, uint32_bytes
#include "blastdb/byte_load.h"  // load_uint32_be, load_uint64_be, load_uint64_host
#include <algorithm>  // std::fill, std::max, std::min
#include <array>
#include <cassert>
#include <cstddef>  // std::size_t
#include <cstdint>  // std::uint64_t
#include <cstring>  // std::memcpy
#include <iterator>  // std::next
#include <memory>  // std::unique_ptr
#include <string>
#include <vector>
#include <unistd.h>  // getpagesize (POSIX)

/* http://selab.janelia.org/people/farrarm/blastdbfmtv4/blastdbfmt.html */

// anonymous namespace: limit visibility and usage to this translation unit
namespace {

// the four nucleotides of a packed byte (2 bits each, first in the high
// bits), as four 4-bit codes in the bytes of an unsigned int
auto make_decompress_nt() -> std::array<unsigned int, byte_values>
{
  std::array<unsigned int, byte_values> table {{}};
  for(std::size_t b=0; b<table.size(); b++)
  {
    unsigned int unpacked = 0;
    for (long i = 0; i < 4; i++)
    {
      (reinterpret_cast<unsigned char *>(&unpacked))[i] = static_cast<unsigned char>(1 << ((b >> ((3 - (i & 3)) << 1)) & 3));
    }
    table[b] = unpacked;
  }
  return table;
}

std::array<unsigned int, byte_values> const decompress_nt = make_decompress_nt();

// the parts of the database in blastdb/
using blastdb::MemoryMap;
using blastdb::al_info_t;
using blastdb::db_read_alias;
using blastdb::get_path;
using blastdb::addpath;
using blastdb::MappedFile;
using blastdb::Volume;
using blastdb::VolumeTable;
using blastdb::uint32_bytes;

}  // anonymous namespace


// the database: its volumes and their totals, the taxid filter
struct Database
{
  VolumeTable volumes;

  std::string path;  // directory of the database, with its final /

  SymbolType symtype = static_cast<SymbolType>(-1);  // not set yet: blastdb::open() sets it

  DatabaseSummary summary;  // filled by blastdb::open()

  long memb_bit = 0;

  TaxidFilter taxids;  // -x

  TaxidInfo show_taxid = TaxidInfo::hidden;  // -H: taxids and memberships in the deflines

  // the codon translation table of the genetic code of the database
  // (-D), for tblastn and tblastx
  std::array<char, translation_table_size> translation {{}};
};

namespace {

// a window over a sequence or header file of a volume: the entries of
// the database sequences first to last, mapped by map()
class FileWindow
{
public:
  // map the window of a sequence or header file that holds the
  // sequences firstseqno to lastseqno (in one volume)
  auto map(Database const & database, MappedFile file,
           long firstseqno, long lastseqno) -> void;

  // true when the window holds the entry of the database sequence
  auto holds(long const seqno) const -> bool
  {
    return (seqno >= first_) and (seqno <= last_);
  }

  // the bytes begin to end (offsets in the file) of the window
  auto bytes(long const begin, long const end) const -> View<char>
  {
    assert(begin >= offset_);
    assert(begin <= end);
    assert(end <= offset_ + region_.size());
    return View<char>{std::next(region_.data(), begin - offset_),
                      static_cast<std::size_t>(end - begin)};
  }

private:
  MemoryMap region_; // address in mem of mapped region (multiple of pagesize)
  long offset_ = 0;  // offset in file of the mapped region
  // the database sequences whose entries the region holds (none
  // before the first map: last < first)
  long first_ = 0;
  long last_ = -1;
};

}  // anonymous namespace

struct blastdb::SequenceReader
{
  explicit SequenceReader(Database const & owner) : database(owner) {}

  Database const & database;  // the database read by the thread
  // the window over the sequence file: a cache, remapped by
  // blastdb::mapsequences()
  FileWindow map_seq;
  // per channel (c) of blastdb::getsequence(): the decompressed
  // nucleotide sequence, and its reverse complement or translation
  std::array<Buffer<char>, max_channels> ntbuffer;
  std::array<Buffer<char>, max_channels> xxbuffer;
};

struct blastdb::HeaderReader
{
  explicit HeaderReader(Database const & owner) : database(owner) {}

  Database const & database;  // the database read by the thread
  // the window over the header file: a cache, remapped by
  // blastdb::mapheaders()
  FileWindow map_hdr;
  Parser parser;
};

namespace {

auto db_print_seq_map(std::FILE * const out, View<char> const sequence, char const * map) -> void
{
  constexpr std::size_t linelength = 80;
  auto remaining = sequence;
  while (not remaining.empty())
  {
    auto const line = remaining.first(std::min(linelength, remaining.size()));
    for (auto const symbol : line)
    {
      fprint(out, map[static_cast<int>(symbol)]);
    }
    fprint(out, '\n');
    remaining = remaining.drop(line.size());
  }
}

}  // anonymous namespace

auto blastdb::make_sequence_reader(Database const & database) -> SequenceReaderPtr
{
  return SequenceReaderPtr(new SequenceReader(database));
}

auto blastdb::make_header_reader(Database const & database) -> HeaderReaderPtr
{
  HeaderReaderPtr reader(new HeaderReader(database));
  reader->parser = parser_create(database.show_taxid);
  return reader;
}

auto blastdb::make_reader(Database const & database) -> Reader
{
  return Reader {make_sequence_reader(database), make_header_reader(database)};
}

auto blastdb::SequenceReaderDelete::operator()(SequenceReader * const reader) const noexcept -> void
{
  delete reader;
}

auto blastdb::HeaderReaderDelete::operator()(HeaderReader * const reader) const noexcept -> void
{
  delete reader;  // and its parser
}

namespace {

// a decoded nucleotide buffer larger than this (in bytes) is released
// after use
constexpr std::size_t large_buffer_size = 1000000;

}  // anonymous namespace


namespace {

auto db_check_msk(Database const & database, long seqno) -> bool
{
  if (database.memb_bit == 0)
  {
    return true;
  }
  // find() sets s: it must be called before s is read (the order of a
  // call and of its arguments is unspecified in C++11)
  long s = 0;
  auto const & volume = database.volumes.find(seqno, s);
  return volume.is_member(s);
}

}  // anonymous namespace





namespace {

// the totals of a volume added to the totals of the database
auto add_volume_totals(DatabaseSummary & summary, Volume const & volume) -> void
{
  summary.seqcount += volume.seqcount();
  summary.symcount += volume.symcount();
  summary.masked_seqcount += volume.masked_nseq();
  summary.masked_symcount += volume.masked_length();

  summary.longest = std::max(volume.longest(), summary.longest);
}

}  // anonymous namespace

auto blastdb::open(Parameters const & parameters) -> DatabasePtr
{
  DatabasePtr database(new Database());

  SymbolType const symbol_type = parameters.symtype;
  char const * const basename = parameters.databasename;
  char const * const taxidfilename = parameters.taxidfilename;
  std::unique_ptr<al_info_t> ai;

  database->show_taxid = parameters.show_taxid;

  database->symtype  = symbol_type;
  database->translation = translation_table(parameters.db_gencode);
  
  database->path = get_path(basename);


  ai = db_read_alias(symbol_type, basename);
  if (ai != nullptr)
  {
    database->summary.title = ai->title;
    database->memb_bit = ai->memb_bit;

    for (std::size_t i = 0; i < ai->dblist.size(); i++)
    {
      auto const basename2 = addpath(database->path, ai->dblist[i]);
      
      auto const ai2 = db_read_alias(symbol_type, basename2.c_str());
      if (ai2 != nullptr)
      {
	if ((ai->memb_bit != 0) && ((ai2->oidlist.size() != 1) || (ai2->dblist.size() != 1)))
	{
	  fatal("Illegal alias file (2).");
	}

	for (std::size_t j = 0; j < ai2->dblist.size(); j++)
	{
	  auto const basename3 = addpath(database->path, ai2->dblist[j]);
	  
	  auto * const v = & database->volumes.add();
	  v->open(symbol_type, basename3.c_str());
	  
	  if (ai->memb_bit != 0)
	  {
	    v->set_mask(*ai2, addpath(database->path, ai2->oidlist[j]));
	    v->open_mask();
	  }


	  add_volume_totals(database->summary, *v);
	}
      }
      else
      {
        if (ai->oidlist.empty())
          {
            ai->memb_bit = 0;
            database->memb_bit = 0;
          }

	  if ((ai->memb_bit != 0) && ((ai->oidlist.size() != 1) || (ai->dblist.size() != 1)))
	  {
	    fatal("Illegal alias file (1).");
	  }

	auto * const v = & database->volumes.add();
	v->open(symbol_type, basename2.c_str());
	
	if (ai->memb_bit != 0)
	{
	  v->set_mask(*ai, addpath(database->path, ai->oidlist[i]));
	  v->open_mask();
	}


	add_volume_totals(database->summary, *v);
      }
      
    }
  }
  else
  {
    auto * const v = & database->volumes.add();
    v->open(symbol_type, basename);
    


    database->memb_bit = 0;
    database->summary.title    = database->volumes.at(0).title();
    add_volume_totals(database->summary, *v);

  }
  
  database->summary.version  = database->volumes.at(0).version();
  database->summary.time     = database->volumes.at(0).time();
  
  if(database->memb_bit == 0)
  {
    database->summary.masked_seqcount = database->summary.seqcount;
    database->summary.masked_symcount = database->summary.symcount;
  }

  database->summary.masked = database->memb_bit > 0;
  for (auto const & volume : database->volumes)
  {
    database->summary.volume_seqcounts.push_back(volume.seqcount());
  }

  
  if (taxidfilename != nullptr)
  {
    database->taxids.read(taxidfilename);
  }

  return database;
}



auto DatabaseDelete::operator()(Database * const database) const noexcept -> void
{
  database->volumes.close();
  delete database;  // and its taxid filter
}

auto blastdb::summary(Database const & database) -> DatabaseSummary const &
{
  return database.summary;
}

namespace {

auto FileWindow::map(Database const & database, MappedFile const file,
                     long const firstseqno, long const lastseqno) -> void
{
  // unmap if some map exist
  
  region_.reset();

  long s1 = 0;
  long s2 = 0;
  auto const * const v1 = & database.volumes.find(firstseqno, s1);
  auto const * const v2 = & database.volumes.find(lastseqno, s2);
  
  //  printf("first seqno: %ld -> vol %p, seq %ld\n", firstseqno, v1, s1);
  //  printf("last seqno: %ld -> vol %p, seq %ld\n", lastseqno, v2, s2);

  if (v1 != v2)
  {
    fatal("Cannot map across database volumes.");
  }

  // find new map area
  
  long const offset1 = v1->entry_start(file, s1);
  long const offset2 = v1->entry_start(file, s2 + 1);
  long const pagesize = getpagesize();
  long const offset = offset1 - (offset1 % pagesize);
  long const length = offset2 - offset;
  
  // map it
  
  auto const mapped = region_.map(v1->descriptor(file), offset, length);
  
  //  fprintf(stderr, "offset: %ld, length: %ld\n", offset, length);

  if (not mapped)
  {
    fatal((file == MappedFile::sequences) ? "Unable to memory map sequence file."
                                          : "Unable to memory map header file.");
  }

  // update
  
  offset_ = offset;
  first_ = firstseqno;
  last_ = lastseqno;
}

}  // anonymous namespace

auto blastdb::mapsequences(SequenceReader & t, long firstseqno, long lastseqno) -> void
{
  //  printf("db_mapsequence called with seqnos %ld-%ld.\n", firstseqno, lastseqno);

  t.map_seq.map(t.database, MappedFile::sequences, firstseqno, lastseqno);
}

auto blastdb::mapheaders(HeaderReader & t, long firstseqno, long lastseqno) -> void
{
  t.map_hdr.map(t.database, MappedFile::headers, firstseqno, lastseqno);
}

namespace {

// the length in nucleotides of a packed nucleotide sequence (four
// nucleotides per byte): the last of its aoff bytes holds the count
// of nucleotides in that byte, in its two low bits
auto packed_nt_length(char const * const address, long const aoff) -> long
{
  unsigned char const last = (reinterpret_cast<unsigned char const *>(address))[aoff-1];
  return (4 * (aoff - 1)) + (last & 3);
}

}  // anonymous namespace

auto blastdb::getsequence_ntlength(SequenceReader const & t, long const seqno) -> long
{
  assert(t.map_seq.holds(seqno));  // mapped by blastdb::mapsequences()
  long s = 0;
  auto const & v = t.database.volumes.find(seqno, s);

  long const offset1 = v.entry_start(MappedFile::sequences, s);
  long const offset3 = v.ambiguity_start(s);
  auto const packed = t.map_seq.bytes(offset1, offset3);
  return packed_nt_length(packed.data(), static_cast<long>(packed.size()));
}

namespace {

// the nt_length nucleotides of a packed sequence (four per byte),
// one per byte into nt, then a NUL (nt holds nt_length + 1 bytes)
auto unpack_nucleotides(View<char> const packed, long const nt_length,
                        char * const nt) -> void
{
  for(long j=0; j < nt_length/4; j++)
  {
    auto const b = static_cast<unsigned char>(packed[static_cast<std::size_t>(j)]);
    std::memcpy(std::next(nt, 4 * j), &decompress_nt[b], sizeof(unsigned int));
  }
  
  for(long i=4*(nt_length/4); i<nt_length; i++)
  {
    auto const b = static_cast<unsigned char>(packed[static_cast<std::size_t>(i/4)]);
    nt[i] = static_cast<char>(1 << ((b >> ((3-(i&3))<<1)) & 3));
  }
  nt[nt_length] = 0;
}

// the ambiguity table: a 32-bit entry count, then entries that
// must stay within the sequence (KI-46: a corrupted entry wrote
// past the buffer)
auto apply_ambiguities(View<char> const ambiguities, Span<char> const nucleotides,
                       std::string const & file_name) -> void
{
  long const amb_bytes = static_cast<long>(ambiguities.size());
  auto const nt_length = static_cast<long>(nucleotides.size());

  auto const corrupted = [&file_name]() -> void
    {
      fatal(std::string("Database sequence file ") + file_name + " is truncated or corrupted.");
    };

  if (amb_bytes > 0)
  {
    //    printf("#number of ambiguity fixup bytes: %ld\n", amb_bytes);
    if (amb_bytes < uint32_bytes)
    {
      corrupted();
    }
  
    unsigned long const amb_entries = load_uint32_be(ambiguities.first(sizeof(UINT32)).data());
    auto const table = ambiguities.drop(sizeof(UINT32));
    unsigned long const big_table = (amb_entries >> 31);
  
    if (big_table != 0U)
    {
	auto const entries = static_cast<unsigned long>((amb_bytes - 4) / 8);
	for(unsigned long i=0; i < entries; i++)
	{
	  auto const e = load_uint64_be(table.subspan(i * sizeof(std::uint64_t), sizeof(std::uint64_t)).data());
	  auto const n = e >> 60;
	  auto const r = ((e >> 48) & 0xfff) + 1;
	  auto const o = e & 0x0000fffffffffff;
	  if (o + r > static_cast<unsigned long>(nt_length))
	  {
	    corrupted();
	  }

	  auto const run = nucleotides.subspan(static_cast<std::size_t>(o), static_cast<std::size_t>(r));
	  std::fill(run.begin(), run.end(), static_cast<char>(n));
	}
    }
    else
    {
	auto const entries = static_cast<unsigned long>((amb_bytes - 4) / 4);

	for(unsigned long i=0; i < entries; i++)
	{
	  auto const e = load_uint32_be(table.subspan(i * sizeof(UINT32), sizeof(UINT32)).data());
	  auto const n = e >> 28;
	  auto const r = ((e >> 24) & 0xf) + 1;
	  auto const o = e & 0x00ffffff;
	  if (o + r > static_cast<unsigned long>(nt_length))
	  {
	    corrupted();
	  }

	  auto const run = nucleotides.subspan(static_cast<std::size_t>(o), static_cast<std::size_t>(r));
	  std::fill(run.begin(), run.end(), static_cast<char>(n));
	}
    }
  }
}

}  // anonymous namespace

auto blastdb::getsequence(SequenceReader & t, long seqno, StrandFrame const where,
		    std::size_t c) -> View<char>
{
  long const strand = where.strand;
  long const frame = where.frame;
  //  printf("blastdb::getsequence called with seqno %ld.\n", seqno);
  assert(t.map_seq.holds(seqno));  // mapped by blastdb::mapsequences()

  long s = 0;
  auto * const v = & t.database.volumes.find(seqno, s);

  long const offset1 = v->entry_start(MappedFile::sequences, s);
  long const offset2 = v->entry_start(MappedFile::sequences, s + 1);
  long const length = offset2 - offset1;
  auto const entry = t.map_seq.bytes(offset1, offset2);

  if ((t.database.symtype==SymbolType::blastn)||(t.database.symtype==SymbolType::tblastn)||(t.database.symtype==SymbolType::tblastx))
  {
    /* decompress nucleotide sequence */

    long const offset3 = v->ambiguity_start(s);
    long const aoff = offset3 - offset1;
    assert(aoff >= 1);  // checked when the volume is opened (KI-23)

    // the packed nucleotides, then the ambiguity table
    auto const packed = entry.first(static_cast<std::size_t>(aoff));
    long const nt_length = packed_nt_length(packed.data(), aoff);
  
    auto & ntbuffer = t.ntbuffer[static_cast<std::size_t>(c)];
    auto & xxbuffer = t.xxbuffer[static_cast<std::size_t>(c)];
    if (ntbuffer.size() < static_cast<std::size_t>(nt_length + 1))
    {
      ntbuffer.resize(static_cast<std::size_t>(nt_length + 1));
      //      printf("Reallocating large buffer (%ld) for channel %d\n", 
      //	     t.ntbuffersize[c], c);
    }
    auto * const nt = ntbuffer.data();

    unpack_nucleotides(packed, nt_length, nt);

    apply_ambiguities(entry.drop(static_cast<std::size_t>(aoff)),
                      Span<char>(nt, static_cast<std::size_t>(nt_length)),
                      v->sequence_file_name());

    if (t.database.symtype == SymbolType::blastn)
    {
      if (strand != 0)
      {
	/* reverse-complement */

	if (xxbuffer.size() < static_cast<std::size_t>(nt_length + 1))
	{
	  xxbuffer.resize(static_cast<std::size_t>(nt_length + 1));
	}
	auto * const xx = xxbuffer.data();

	reverse_complement(View<char>(nt, static_cast<std::size_t>(nt_length)), make_span(xxbuffer));

	/* deallocate ntbuffer if big */
	if (ntbuffer.size() > large_buffer_size)
	{
	  //	printf("Deallocating large buffer (%ld) for channel %d\n", 
	  //	       t.ntbuffersize[c], c);
	  ntbuffer = Buffer<char>();
	}

	return View<char>{xx, static_cast<std::size_t>(nt_length)};
      }
      else
      {
	return View<char>{nt, static_cast<std::size_t>(nt_length)};
      }
    }
    else if (((t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx)) and
             (frame != untranslated_frame))
    {
      /* translation */

      long const plen = (nt_length - frame) / 3;
      
      if (xxbuffer.size() < static_cast<std::size_t>(plen + 1))
      {
	xxbuffer.resize(static_cast<std::size_t>(plen + 1));
      }
      auto * const xx = xxbuffer.data();
      
      translate_codons(View<char>(nt, static_cast<std::size_t>(nt_length)), {strand, frame},
                       t.database.translation, make_span(xxbuffer));

      /* deallocate ntbuffer if big */
      
      if (ntbuffer.size() > large_buffer_size)
      {
	//	printf("Deallocating large buffer (%ld) for channel %d\n", 
	//	       t.ntbuffersize[c], c);
	ntbuffer = Buffer<char>();
      }
      
      return View<char>{xx, static_cast<std::size_t>(plen)};
    }
    else
    {
      return View<char>{nt, static_cast<std::size_t>(nt_length)};
    }

  }
  else
  {
    // the length counts the separator (a NUL) that follows the sequence
    return entry.first(static_cast<std::size_t>(length - 1));
  }
}

auto blastdb::getheader(HeaderReader const & t, long seqno) -> View<char>
{
  assert(t.map_hdr.holds(seqno));  // mapped by blastdb::mapheaders()
  long s = 0;
  auto const * const v = & t.database.volumes.find(seqno, s);

  long const offset1 = v->entry_start(MappedFile::headers, s);
  long const offset2 = v->entry_start(MappedFile::headers, s + 1);
  assert(offset2 >= offset1);
  return t.map_hdr.bytes(offset1, offset2);
}

auto blastdb::parse_header(HeaderReader & t, View<char> const header,
		     GiNumbers const show_gis) -> std::vector<std::string>
{
  return parse_getdeflines(*t.parser, header,
			   t.database.memb_bit, t.database.taxids, show_gis);
}

auto blastdb::showheader(std::FILE * const out, HeaderReader & t, View<char> const header,
		   HeaderLayout const & layout) -> void
{
  ::parse_header(out, *t.parser, header,
	       t.database.memb_bit, t.database.taxids, layout);
}

namespace {

auto db_print_seq(std::FILE * const out, blastdb::SequenceReader & t, long seqno,
                  StrandFrame const where) -> void
{
  long const strand = where.strand;
  long frame = where.frame;

  // databases of translated searches are dumped as nucleotides,
  // not translated (KI-24)
  if ((t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx))
  {
    frame = untranslated_frame;
  }

  auto const sequence = blastdb::getsequence(t, seqno, {strand, frame}, 0);

  if ((t.database.symtype == SymbolType::blastp) || (t.database.symtype == SymbolType::blastx))
  {
    db_print_seq_map(out, sequence, sym_ncbi_aa);
  }
  else if ((t.database.symtype == SymbolType::blastn) || (t.database.symtype == SymbolType::tblastn) || (t.database.symtype == SymbolType::tblastx))
  {
    db_print_seq_map(out, sequence, sym_ncbi_nt16u);
  }
  else
  {
    db_print_seq_map(out, sequence, sym_sound);
  }
}

auto db_check_taxid_seqno(blastdb::HeaderReader & t, long seqno) -> long
{
  return parse_getdeflinecount(*t.parser, blastdb::getheader(t, seqno), t.database.memb_bit, t.database.taxids);
}

}  // anonymous namespace

auto blastdb::check_inclusion(HeaderReader & t, long seqno) -> bool
{
  if ((t.database.memb_bit != 0) and (not db_check_msk(t.database, seqno)))
  {
    return false;
  }
  
  if (t.database.taxids.is_active())
  {
    auto const ok = db_check_taxid_seqno(t, seqno);
    return ok != 0;
  }
  return true;
}

auto blastdb::show_fasta(std::FILE * const out, Reader & t, long seqno, StrandFrame const where,
                         DumpMode const mode) -> void
{
  long const strand = where.strand;
  long const frame = where.frame;

  /* 
     Some fastacmd -D 1 peculiarities not implemented here:

     - Adds "TPA: " to the beginning of title of TPA records
     - Remove ~~ from end of line (in 113 nt entries, e.g. gi 71912122)
     - Remove dot (and space) from end of line (in PDB entries)
  */
  
  blastdb::mapheaders(*t.headers, seqno, seqno);

  auto const header = blastdb::getheader(*t.headers, seqno);

  auto const deflinetable = blastdb::parse_header(*t.headers, header, GiNumbers::shown);
  auto const deflines = static_cast<long>(deflinetable.size());
  
  if (deflines != 0)
  {
    blastdb::mapsequences(*t.sequences, seqno, seqno);

    for(long i=0; i<deflines; i++)
    {
      if (mode == DumpMode::split)
      {
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	fprint(out, '\n');
	db_print_seq(out, *t.sequences, seqno, {strand, frame});
      }
      else
      {
	if (i != 0)
	{
	  fprint(out, ' ');
	}
	fprint(out, '>');
	fprint(out, as_c_string(deflinetable[static_cast<std::size_t>(i)]));
	if (i==deflines-1)
	{
	  fprint(out, '\n');
	  db_print_seq(out, *t.sequences, seqno, {strand, frame});
	}
      }
    }
    
  }

}

