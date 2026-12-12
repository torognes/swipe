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

#include "hits/formats.h"
#include "swipe.h"
#include "hits/alignment.h"  // aligned_hit, whole_align
#include "hits/xml_print.h"  // xml_print
#include "print_view.h"  // as_c_string, fprint, fprint_integer
#include <cstddef>  // std::size_t
#include <cstdlib>  // std::strtol
#include <cstring>  // std::strncmp
#include <iterator>  // std::distance, std::next
#include <string>

namespace hits {

namespace {

// ParAlign XML (-m 99): the length of the short name of a hit (the
// start of its title)
constexpr std::size_t short_name_length = 35;

// the anchor of a hit: "query_hit_frame_strand..." (numbers and marks)
auto make_anchor(HitList const & hit_list, SymbolType symbol_type, long query_index,
                 long i) -> std::string
{
  auto const & hit = hit_entry(hit_list, i);
  auto const sign = [](long const strand) -> char
  {
    return (strand != 0) ? '-' : '+';
  };
  auto const prefix = std::to_string(query_index) + "_" + std::to_string(hit.seqno);

  switch(symbol_type)
  {
  case SymbolType::blastn:
    // blastn: the strand of a hit is stored as its database strand
    // (KI-29)
    return prefix + "__" + sign(hit.dstrand) + "__+";
  case SymbolType::blastx:
    return prefix + "_" + std::to_string(hit.qframe + 1) + "_" + sign(hit.qstrand) + "__";
  case SymbolType::tblastn:
    return prefix + "___" + std::to_string(hit.dframe + 1) + "_" + sign(hit.dstrand);
  case SymbolType::tblastx:
    return prefix + "_" + std::to_string(hit.qframe + 1) + "_" + sign(hit.qstrand)
      + "_" + std::to_string(hit.dframe + 1) + "_" + sign(hit.dstrand);
  default:
    return prefix + "____";
  }
}

// the parts of a defline: its gi (0: none), the link (the identifier
// before the first space, empty when there is no space), and the rest
// (the title)
struct DeflineParts
{
  long gi;
  View<char> link;
  View<char> rest;
};

auto hits_defline_split(char const * defline) -> DeflineParts
{
  char const * p = defline;

  // no gi (KI-42: it kept the gi of the previous defline)
  DeflineParts parts {0, View<char>{}, View<char>{}};
  
  // "gi|" and a number, as the header parser writes them (set_id(),
  // asnparse.cc)
  constexpr std::size_t gi_prefix_length = 3;
  if (std::strncmp(p, "gi|", gi_prefix_length) == 0)
  {
    auto * const number = std::next(p, gi_prefix_length);
    char * end = nullptr;
    auto const value = std::strtol(number, & end, decimal_base);
    if (end != number)
    {
      parts.gi = value;
      p = end;
    }
  }

  if (*p == '|')
  {
    p = std::next(p);
  }

  auto const * const r = strchr(p, ' ');
  if (r != nullptr)
  {
    parts.link = View<char>{p, static_cast<std::size_t>(std::distance(p, r))};
    parts.rest = as_c_string(std::next(r));
  }
  else
  {
    parts.rest = as_c_string(p);
  }

  return parts;
}

}  // anonymous namespace

auto hits_show_begin_xml_paralign(std::FILE * const out) -> void
{
  constexpr char const * url1 = "http://www.w3.org/2001/XMLSchema-instance";
  constexpr char const * url2 = "http://www.paralign.org/ParalignXML.xsd";

  fprint(out, "<?xml version=\"1.0\"?>\n");
  fprint(out, "<ParalignXML xmlns:xsi=\"");
  fprint(out, as_c_string(url1));
  fprint(out, "\" xsi:noNamespaceSchemaLocation=\"");
  fprint(out, as_c_string(url2));
  fprint(out, "\">\n");
  fprint(out, "\t<programInformation>\n");
  fprint(out, "\t\t<programName>swipe</programName>\n");
  fprint(out, "\t\t<programVersion>");
  fprint(out, as_c_string(swipe_name_and_version));
  fprint(out, "</programVersion>\n");
  fprint(out, "\t\t<programDescription>Smith-Waterman database searches with inter-sequence SIMD parallelisation</programDescription>\n");
  fprint(out, "\t\t<articleReferences>\n");
  fprint(out, "\t\t\t<reference>T. Rognes (2011) Faster Smith-Waterman database searches with inter-sequence SIMD parallelisation, BMC Bioinformatics, 12:221.</reference>\n");
  fprint(out, "\t\t</articleReferences>\n");
  fprint(out, "\t\t<license>SWIPE is available under the GNU Affero General Public License, version 3</license>\n");
  fprint(out, "\t</programInformation>\n");
}

auto hits_show_xml_paralign(std::FILE * const out, Parameters const & parameters,
			    ScoreMatrix63 const & scores,
			    QueryResults const & results,
			    SearchRun const & run,
			    DatabaseSummary const & summary,
			    ShownHits const & shown,
			    blastdb::HeaderReader & t) -> void
{
  auto const & hit_list = results.hits;
  auto const & statistics = results.statistics;
  auto const & query = results.query;
  /* ParAlign XML */
  
  fprint(out, "\t<paralignOutput>\n");
  
  char const * qseqtypedescr = nullptr;
  bool const protein_query = (query.symtype == SymbolType::blastp) || (query.symtype == SymbolType::tblastn) || (query.symtype == SymbolType::sound);
  auto const & q = protein_query ? query.aa[0] : query.nt[0];
  if ((query.symtype == SymbolType::blastp) || (query.symtype == SymbolType::tblastn))
  {
    qseqtypedescr = "Amino Acid";
  }
  else if (query.symtype == SymbolType::sound)
  {
    /* sound queries are stored as amino acid queries (KI-30) */
    qseqtypedescr = "Sound";
  }
  else
  {
    qseqtypedescr = "Nucleotide";
  }
  
  fprint(out, "\t\t<queryInformation>\n");
  fprint(out, "\t\t\t<queryFilename>");
  xml_print(out, as_c_string(parameters.queryname));
  fprint(out, "</queryFilename>\n");
  fprint(out, "\t\t\t<querySequencetype>");
  fprint(out, as_c_string(qseqtypedescr));
  fprint(out, "</querySequencetype>\n");
  fprint(out, "\t\t\t<queryDescription>");
  xml_print(out, as_c_string(query.description));
  fprint(out, "</queryDescription>\n");
  fprint(out, "\t\t\t<queryLength>");
  fprint_integer(out, q.len);
  fprint(out, "</queryLength>\n");
  fprint(out, "\t\t\t<querySequence>");
  for (auto const residue : q.view())
  {
    fprint(out, query.sym[static_cast<int>(residue)]);
  }
  fprint(out, "</querySequence>\n");
  fprint(out, "\t\t</queryInformation>\n");
  
  char const * dbseqtypedescr = nullptr;
  char const * ncbidb = nullptr;
  char const * ncbiopt = nullptr;
  if ((query.symtype == SymbolType::blastn) || (query.symtype == SymbolType::tblastn) || (query.symtype == SymbolType::tblastx))
  {
    dbseqtypedescr = "Nucleotide";
    ncbidb = "Nucleotide";
    ncbiopt = "GenBank";
  }
  else
  {
    dbseqtypedescr = "Amino Acid";
    ncbidb = "Protein";
    ncbiopt = "GenPept";
  }

  /* sound databases are stored as amino acid databases (KI-30) */
  if (query.symtype == SymbolType::sound)
  {
    dbseqtypedescr = "Sound";
  }
  fprint(out, "\t\t<databaseInformation>\n");
  fprint(out, "\t\t\t<databaseFilename>");
  xml_print(out, as_c_string(parameters.databasename));
  fprint(out, "</databaseFilename>\n");
  fprint(out, "\t\t\t<databaseSequencetype>");
  fprint(out, as_c_string(dbseqtypedescr));
  fprint(out, "</databaseSequencetype>\n");
  fprint(out, "\t\t\t<databaseDescription>");
  xml_print(out, as_c_string(summary.title));
  fprint(out, "</databaseDescription>\n");
  fprint(out, "\t\t\t<databaseVersion>");
  fprint_integer(out, summary.version);
  fprint(out, "</databaseVersion>\n");
  fprint(out, "\t\t\t<databaseDate>");
  xml_print(out, as_c_string(summary.time));
  fprint(out, "</databaseDate>\n");
  fprint(out, "\t\t\t<residueCount>");
  fprint_integer(out, summary.masked_symcount);
  fprint(out, "</residueCount>\n");
  fprint(out, "\t\t\t<sequenceCount>");
  fprint_integer(out, summary.masked_seqcount);
  fprint(out, "</sequenceCount>\n");
  fprint(out, "\t\t\t<longestSequenceLength>");
  fprint_integer(out, summary.longest);
  fprint(out, "</longestSequenceLength>\n");
  fprint(out, "\t\t</databaseInformation>\n");
  
  char const * strands = "";
  switch(parameters.querystrands)
  {
  case QueryStrands::plus:
    strands = "Plus";
    break;
  case QueryStrands::minus:
    strands = "Minus";
    break;
  case QueryStrands::both:
    strands = "Both";
    break;
  default:
    break;
  }

  fprint(out, "\t\t<options>\n");
  fprint(out, "\t\t\t<algorithm>Smith-Waterman</algorithm>\n");

  if ((parameters.symtype == SymbolType::blastn) || (parameters.symtype == SymbolType::blastx) || (parameters.symtype == SymbolType::tblastx))
  {
    fprint(out, "\t\t\t<queryStrands>");
    fprint(out, as_c_string(strands));
    fprint(out, "</queryStrands>\n");
  }

  if (parameters.symtype == SymbolType::blastn)
  {
    fprint(out, "\t\t\t<scoreMatrix>NT</scoreMatrix>\n");
  }
  else
  {
    fprint(out, "\t\t\t<scoreMatrix>");
    xml_print(out, as_c_string(parameters.matrixname));
    fprint(out, "</scoreMatrix>\n");
  }

  fprint(out, "\t\t\t<gapPenalties>\n");
  fprint(out, "\t\t\t\t<gapPenaltyOpen>");
  fprint_integer(out, parameters.gapopen);
  fprint(out, "</gapPenaltyOpen>\n");
  fprint(out, "\t\t\t\t<gapPenaltyExtension>");
  fprint_integer(out, parameters.gapextend);
  fprint(out, "</gapPenaltyExtension>\n");
  fprint(out, "\t\t\t\t<ungapped>\n");
  fprintf(out, "\t\t\t\t\t<ungappedLambda>%.4g</ungappedLambda>\n", statistics.ungapped_lambda);
  fprintf(out, "\t\t\t\t\t<ungappedKappa>%.4g</ungappedKappa>\n", statistics.ungapped_K);
  fprintf(out, "\t\t\t\t\t<ungappedEta>%.4g</ungappedEta>\n", statistics.ungapped_H);
  fprint(out, "\t\t\t\t</ungapped>\n");
  fprint(out, "\t\t\t\t<gapped>\n");
  fprintf(out, "\t\t\t\t\t<gappedLambda>%.4g</gappedLambda>\n", statistics.lambda);
  fprintf(out, "\t\t\t\t\t<gappedKappa>%.4g</gappedKappa>\n", statistics.K);
  fprintf(out, "\t\t\t\t\t<gappedEta>%.4g</gappedEta>\n", statistics.H);
  fprint(out, "\t\t\t\t</gapped>\n");

  fprint(out, "\t\t\t</gapPenalties>\n");
  fprint(out, "\t\t\t<expectRange>\n");
  fprintf(out, "\t\t\t\t<expectRangeFrom>%.2g</expectRangeFrom>\n", parameters.minexpect);
  fprintf(out, "\t\t\t\t<expectRangeTo>%.2g</expectRangeTo>\n", parameters.expect);
  fprint(out, "\t\t\t</expectRange>\n");
  fprint(out, "\t\t\t<displayLimits>\n");
  fprint(out, "\t\t\t\t<hitLimit>");
  fprint_integer(out, parameters.maxmatches);
  fprint(out, "</hitLimit>\n");
  fprint(out, "\t\t\t\t<alignmentLimit>");
  fprint_integer(out, parameters.alignments);
  fprint(out, "</alignmentLimit>\n");
  fprint(out, "\t\t\t\t<subalignmentLimit>");
  // one alignment per hit, whatever -K (ignored)
  fprint_integer(out, static_cast<long>(1));
  fprint(out, "</subalignmentLimit>\n");
  fprint(out, "\t\t\t</displayLimits>\n");
  fprint(out, "\t\t\t<threads>");
  fprint_integer(out, parameters.threads);
  fprint(out, "</threads>\n");
  fprint(out, "\t\t</options>\n");

  fprint(out, "\t\t\t<searchInformation>\n");
  fprint(out, "\t\t\t\t<searchStarted>");
  fprint(out, as_c_string(run.ti.starttime.data()));
  fprint(out, "</searchStarted>\n");
  fprint(out, "\t\t\t\t<searchCompleted>");
  fprint(out, as_c_string(run.ti.endtime.data()));
  fprint(out, "</searchCompleted>\n");
  fprintf(out, "\t\t\t\t<searchElapsedTime>%.2fs</searchElapsedTime>\n", run.ti.elapsed);
  if (run.ti.elapsed > 0.0)
  {
    fprintf(out, "\t\t\t\t<searchSpeed>%.3f GCUPS</searchSpeed>\n", gcups(run.ti.speed));
  }
  else
  {
    fprint(out, "\t\t\t\t<searchSpeed>n/a</searchSpeed>\n");
  }
  fprint(out, "\t\t\t\t<searchSWAlignments>\n");
  fprint(out, "\t\t\t\t\t<SWAbsolute>");
  fprint_integer(out, run.compute7);
  fprint(out, "</SWAbsolute>\n");
  fprint(out, "\t\t\t\t\t<SWPercent>100</SWPercent>\n");
  fprint(out, "\t\t\t\t</searchSWAlignments>\n");
  fprint(out, "\t\t\t</searchInformation>\n");

  fprint(out, "\t\t<resultInformation>\n");
  fprint(out, "\t\t\t<resultHits>\n");
  fprint(out, "\t\t\t\t<totalCount>");
  fprint_integer(out, hit_list.totalhits);
  fprint(out, "</totalCount>\n");
  fprint(out, "\t\t\t\t<obviousCount>");
  fprint_integer(out, hit_list.obvious);
  fprint(out, "</obviousCount>\n");
  fprint(out, "\t\t\t\t<shownCount>");
  fprint_integer(out, shown.descriptions);
  fprint(out, "</shownCount>\n");
  fprint(out, "\t\t\t</resultHits>\n");
  fprint(out, "\t\t\t<alignmentCount>");
  fprint_integer(out, shown.alignments);
  fprint(out, "</alignmentCount>\n");
  fprint(out, "\t\t</resultInformation>\n");
  
  fprint(out, "\t\t<shortVersionHits>\n");
  
  for(long i=0; i<shown.descriptions; i++)
  {
    auto const score = hit_entry(hit_list, i).score;
    auto const e = expect_value_of(statistics, score);

    auto const anchor = make_anchor(hit_list, query.symtype, run.queryno, i);

    auto const deflinetable = blastdb::parse_header(t, make_view(hit_entry(hit_list, i).header_address), GiNumbers::shown);
    auto const parts = hits_defline_split(deflinetable[0].c_str());

    fprint(out, "\t\t\t<shortVersionHit>\n");
    fprint(out, "\t\t\t\t<shortVersionAnchor>");
    fprint(out, make_view(anchor));
    fprint(out, "</shortVersionAnchor>\n");
    if (parts.gi != 0)
      {
    fprint(out, "\t\t\t\t<shortVersionLink>\n");
    fprint(out, "\t\t\t\t\t<shortVersionLinkDestination>http://www.ncbi.nlm.nih.gov/entrez/query.fcgi?cmd=Retrieve&amp;db=");
    fprint(out, as_c_string(ncbidb));
    fprint(out, "&amp;list_uids=");
    fprint_integer(out, parts.gi);
    fprint(out, "&amp;dopt=");
    fprint(out, as_c_string(ncbiopt));
    fprint(out, "</shortVersionLinkDestination>\n");
    fprint(out, "\t\t\t\t\t<shortVersionLinkText>gi|");
    fprint_integer(out, parts.gi);
    fprint(out, "</shortVersionLinkText>\n");
    fprint(out, "\t\t\t\t</shortVersionLink>\n");
      }
    fprint(out, "\t\t\t\t<shortVersionLink>\n");
    fprint(out, "\t\t\t\t\t<shortVersionLinkDestination>http://www.ncbi.nlm.nih.gov/entrez/query.fcgi?cmd=Search&amp;db=");
    fprint(out, as_c_string(ncbidb));
    fprint(out, "&amp;term=");
    xml_print(out, parts.link);
    fprint(out, "&amp;doptcmdl=");
    fprint(out, as_c_string(ncbiopt));
    fprint(out, "</shortVersionLinkDestination>\n");
    fprint(out, "\t\t\t\t\t<shortVersionLinkText>");
    xml_print(out, parts.link);
    fprint(out, "</shortVersionLinkText>\n");
    fprint(out, "\t\t\t\t</shortVersionLink>\n");
    fprint(out, "\t\t\t\t<shortVersionName>");
    xml_print(out, parts.rest, short_name_length);
    fprint(out, "</shortVersionName>\n");
    if (parameters.symtype == SymbolType::blastn)
    {
      fprint(out, "\t\t\t\t<shortVersionStrand>");
      fprint(out, (hit_entry(hit_list, i).dstrand != 0) ? '-' : '+');
      fprint(out, "</shortVersionStrand>\n");
    }
    else if (parameters.symtype == SymbolType::blastx)
    {
      fprint(out, "\t\t\t\t<shortVersionFrame>");
      fprint(out, (hit_entry(hit_list, i).qstrand != 0) ? '-' : '+');
      fprint_integer(out, hit_entry(hit_list, i).qframe+1);
      fprint(out, "</shortVersionFrame>\n");
    }
    else if (parameters.symtype == SymbolType::tblastn)
    {
      fprint(out, "\t\t\t\t<shortVersionFrame>");
      fprint(out, (hit_entry(hit_list, i).dstrand != 0) ? '-' : '+');
      fprint_integer(out, hit_entry(hit_list, i).dframe+1);
      fprint(out, "</shortVersionFrame>\n");
    }
    else if (parameters.symtype == SymbolType::tblastx)
    {
      fprint(out, "\t\t\t\t<shortVersionFrame>");
      fprint(out, (hit_entry(hit_list, i).qstrand != 0) ? '-' : '+');
      fprint_integer(out, hit_entry(hit_list, i).qframe+1);
      fprint(out, '/');
      fprint(out, (hit_entry(hit_list, i).dstrand != 0) ? '-' : '+');
      fprint_integer(out, hit_entry(hit_list, i).dframe+1);
      fprint(out, "</shortVersionFrame>\n");
    }
    fprint(out, "\t\t\t\t<shortVersionScore>");
    fprint_integer(out, score);
    fprint(out, "</shortVersionScore>\n");
    fprintf(out, "\t\t\t\t<shortVersionEValue>%.2g</shortVersionEValue>\n", e);
    fprint(out, "\t\t\t</shortVersionHit>\n");

  }

  fprint(out, "\t\t</shortVersionHits>\n");

  if (shown.alignments != 0)
  {
    fprint(out, "\t\t<longVersionHits>\n");
    
    for(long i=0; i<shown.alignments; i++)
    {
      
      auto const anchor = make_anchor(hit_list, query.symtype, run.queryno, i);
      
      fprint(out, "\t\t\t<longVersionHit>\n");
      fprint(out, "\t\t\t\t<longVersionAnchor>");
      fprint(out, make_view(anchor));
      fprint(out, "</longVersionAnchor>\n");
      
      auto const deflinetable = blastdb::parse_header(t, make_view(hit_entry(hit_list, i).header_address), GiNumbers::shown);
      fprint(out, "\t\t\t\t<linkContainer>\n");
      
      for (auto const & defline : deflinetable)
      {
	auto const parts = hits_defline_split(defline.c_str());
  
        if (parts.gi != 0)
	{
          fprint(out, "\t\t\t\t\t<longVersionLink>\n");
	  fprint(out, "\t\t\t\t\t\t<longVersionLinkDestination>http://www.ncbi.nlm.nih.gov/entrez/query.fcgi?cmd=Retrieve&amp;db=");
	  fprint(out, as_c_string(ncbidb));
	  fprint(out, "&amp;list_uids=");
	  fprint_integer(out, parts.gi);
	  fprint(out, "&amp;dopt=");
	  fprint(out, as_c_string(ncbiopt));
	  fprint(out, "</longVersionLinkDestination>\n");
	  fprint(out, "\t\t\t\t\t\t<longVersionLinkText>gi|");
	  fprint_integer(out, parts.gi);
	  fprint(out, "</longVersionLinkText>\n");
	  fprint(out, "\t\t\t\t\t</longVersionLink>\n");
	}
      
	fprint(out, "\t\t\t\t\t<longVersionLink>\n");
	fprint(out, "\t\t\t\t\t\t<longVersionLinkDestination>http://www.ncbi.nlm.nih.gov/entrez/query.fcgi?cmd=Search&amp;db=");
	fprint(out, as_c_string(ncbidb));
	fprint(out, "&amp;term=");
	xml_print(out, parts.link);
	fprint(out, "&amp;doptcmdl=");
	fprint(out, as_c_string(ncbiopt));
	fprint(out, "</longVersionLinkDestination>\n");
	fprint(out, "\t\t\t\t\t\t<longVersionLinkText>");
	xml_print(out, parts.link);
	fprint(out, "</longVersionLinkText>\n");
	fprint(out, "\t\t\t\t\t</longVersionLink>\n");
      
	fprint(out, "\t\t\t\t\t<longVersionName>");
	xml_print(out, parts.rest);
	fprint(out, "</longVersionName>\n");
      }
        
      fprint(out, "\t\t\t\t</linkContainer>\n");
    
      auto const dlen = hit_entry(hit_list, i).dlen;
      auto const dlennt = hit_entry(hit_list, i).dlennt;

      if (parameters.symtype == SymbolType::blastn)
      {
	fprint(out, "\t\t\t\t<databaseSequenceLength>");
	fprint_integer(out, dlen);
	fprint(out, " nt</databaseSequenceLength>\n");
      }
      else if ((parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::tblastx))
      {
	fprint(out, "\t\t\t\t<databaseSequenceLength>");
	fprint_integer(out, dlennt);
	fprint(out, " nt</databaseSequenceLength>\n");
      }
      else
      {
	fprint(out, "\t\t\t\t<databaseSequenceLength>");
	fprint_integer(out, dlen);
	fprint(out, " aa</databaseSequenceLength>\n");
      }

      if (parameters.symtype == SymbolType::blastn)
      {
	fprint(out, "\t\t\t\t<alignmentMatchLocation>");
	fprint(out, as_c_string((hit_entry(hit_list, i).dstrand != 0) ? "Matches on complementary strands." : "Matches on same strands."));
	fprint(out, "</alignmentMatchLocation>\n");
      }
      else if ((parameters.symtype>=SymbolType::blastx) && (parameters.symtype<=SymbolType::tblastx))
      {
	fprint(out, "\t\t\t\t<longVersionFrames>\n");

	if ((parameters.symtype == SymbolType::blastx) || (parameters.symtype == SymbolType::tblastx))
	{
	  fprint(out, "\t\t\t\t\t<longVersionQueryFrame>\n");
	  fprint(out, "\t\t\t\t\t\t<queryStrand>");
	  fprint(out, (hit_entry(hit_list, i).qstrand != 0) ? '-' : '+');
	  fprint(out, "</queryStrand>\n");
	  fprint(out, "\t\t\t\t\t\t<queryFrame>");
	  fprint_integer(out, hit_entry(hit_list, i).qframe+1);
	  fprint(out, "</queryFrame>\n");
	  fprint(out, "\t\t\t\t\t</longVersionQueryFrame>\n");
	}
	
	if ((parameters.symtype == SymbolType::tblastn) || (parameters.symtype == SymbolType::tblastx))
	{
	  fprint(out, "\t\t\t\t\t<longVersionDatabaseFrame>\n");
	  fprint(out, "\t\t\t\t\t\t<databaseStrand>");
	  fprint(out, (hit_entry(hit_list, i).dstrand != 0) ? '-' : '+');
	  fprint(out, "</databaseStrand>\n");
	  fprint(out, "\t\t\t\t\t\t<databaseFrame>");
	  fprint_integer(out, hit_entry(hit_list, i).dframe+1);
	  fprint(out, "</databaseFrame>\n");
	  fprint(out, "\t\t\t\t\t</longVersionDatabaseFrame>\n");
	}

	fprint(out, "\t\t\t\t</longVersionFrames>\n");
      }

      auto const score = hit_entry(hit_list, i).score;
      auto const e = expect_value_of(statistics, score);

    
        
      auto const hit = aligned_hit(parameters, scores, results, i);
      auto const alignment = whole_align(hit);
      auto const & counts = alignment.counts;

      fprint(out, "\t\t\t\t<alignment>\n");
      fprint(out, "\t\t\t\t\t<subalignment>\n");
      fprint(out, "\t\t\t\t\t\t<longVersionScore>");
      fprint_integer(out, score);
      fprint(out, "</longVersionScore>\n");
      fprintf(out, "\t\t\t\t\t\t<longVersionEValue>%.2g</longVersionEValue>\n", e);
      fprint(out, "\t\t\t\t\t\t<identical>\n");
      fprint(out, "\t\t\t\t\t\t\t<identicalNominator>");
      fprint_integer(out, counts.identities);
      fprint(out, "</identicalNominator>\n");
      fprint(out, "\t\t\t\t\t\t\t<identicalDenominator>");
      fprint_integer(out, counts.aligned);
      fprint(out, "</identicalDenominator>\n");
      fprintf(out, "\t\t\t\t\t\t\t<identicalPercentage>%.1f</identicalPercentage>\n", percentage(counts.identities, counts.aligned));
      fprint(out, "\t\t\t\t\t\t</identical>\n");

      if (parameters.symtype != SymbolType::blastn)
      {
	fprint(out, "\t\t\t\t\t\t<positive>\n");
	fprint(out, "\t\t\t\t\t\t\t<positiveNominator>");
	fprint_integer(out, counts.positives);
	fprint(out, "</positiveNominator>\n");
	fprint(out, "\t\t\t\t\t\t\t<positiveDenominator>");
	fprint_integer(out, counts.aligned);
	fprint(out, "</positiveDenominator>\n");
	fprintf(out, "\t\t\t\t\t\t\t<positivePercentage>%.1f</positivePercentage>\n", percentage(counts.positives, counts.aligned));
	fprint(out, "\t\t\t\t\t\t</positive>\n");
      }

      fprint(out, "\t\t\t\t\t\t<indels>\n");
      fprint(out, "\t\t\t\t\t\t\t<indelsNominator>");
      fprint_integer(out, counts.indels);
      fprint(out, "</indelsNominator>\n");
      fprint(out, "\t\t\t\t\t\t\t<indelsDenominator>");
      fprint_integer(out, counts.aligned);
      fprint(out, "</indelsDenominator>\n");
      fprintf(out, "\t\t\t\t\t\t\t<indelsPercentage>%.1f</indelsPercentage>\n", percentage(counts.indels, counts.aligned));
      fprint(out, "\t\t\t\t\t\t</indels>\n");
      fprint(out, "\t\t\t\t\t\t<gaps>");
      fprint_integer(out, counts.gaps);
      fprint(out, "</gaps>\n");
      fprint(out, "\t\t\t\t\t\t<alignmentQuery>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentQueryStart>");
      fprint_integer(out, hit.q_first);
      fprint(out, "</alignmentQueryStart>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentQueryLine>");
      fprint(out, as_c_string(alignment.qline.c_str()));
      fprint(out, "</alignmentQueryLine>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentQueryEnd>");
      fprint_integer(out, hit.q_last);
      fprint(out, "</alignmentQueryEnd>\n");
      fprint(out, "\t\t\t\t\t\t</alignmentQuery>\n");
      fprint(out, "\t\t\t\t\t\t<alignmentLine>");
      fprint(out, as_c_string(alignment.aline.c_str()));
      fprint(out, "</alignmentLine>\n");
      fprint(out, "\t\t\t\t\t\t<alignmentDatabase>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentDatabaseStart>");
      fprint_integer(out, hit.d_first);
      fprint(out, "</alignmentDatabaseStart>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentDatabaseLine>");
      fprint(out, as_c_string(alignment.dline.c_str()));
      fprint(out, "</alignmentDatabaseLine>\n");
      fprint(out, "\t\t\t\t\t\t\t<alignmentDatabaseEnd>");
      fprint_integer(out, hit.d_last);
      fprint(out, "</alignmentDatabaseEnd>\n");
      fprint(out, "\t\t\t\t\t\t</alignmentDatabase>\n");
      fprint(out, "\t\t\t\t\t</subalignment>\n");
      fprint(out, "\t\t\t\t</alignment>\n");
      fprint(out, "\t\t\t</longVersionHit>\n");

    }

    fprint(out, "\t\t</longVersionHits>\n");
  }

  fprint(out, "\t</paralignOutput>\n");
}

auto hits_show_end_xml_paralign(std::FILE * const out) -> void
{
fprint(out, "</ParalignXML>\n");
}

}  // namespace hits
