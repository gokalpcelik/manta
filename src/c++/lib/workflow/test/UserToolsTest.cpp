//
// Manta - Structural Variant and Indel Caller
// Copyright (c) 2013-2019 Illumina, Inc.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
//

#include "boost/test/unit_test.hpp"

#include "testData.hpp"
#include "workflow/Steps.hpp"
#include "workflow/UserTools.hpp"

#include <sstream>

using namespace workflow;

BOOST_AUTO_TEST_SUITE(test_UserTools)

static std::string readAll(const std::string& path) {
  std::string result;
  for (const std::string& line : readLines(path)) result += line;
  return result;
}

BOOST_AUTO_TEST_CASE(test_convertInversions) {
  const ReferenceFetcher fetch(makeFastaFetcher(joinPath(testDataDir(), "inversion/ref.fa")));

  const std::vector<std::string> cases(testCaseDirs("inversion"));
  BOOST_REQUIRE(!cases.empty());
  for (const std::string& dir : cases) {
    std::ostringstream output;
    convertInversions(readLines(joinPath(dir, "in.vcf")), fetch, output);
    BOOST_TEST_CONTEXT(dir) { BOOST_REQUIRE_EQUAL(output.str(), readAll(joinPath(dir, "out.vcf"))); }
  }
}

// ---- inversion conversion cases which the script of manta 1.6.0 did not handle

/// a reference whose base at position p is "ACGT"[p % 4]
static std::string patternReference(const std::string&, const long start, const long end) {
  std::string result;
  for (long pos(start); pos <= end; ++pos) result += "ACGT"[pos % 4];
  return result;
}

static std::string convert(const VcfLines& input) {
  std::ostringstream output;
  convertInversions(input, patternReference, output);
  return output.str();
}

/// a breakend record without sample columns, bracket is '[' (INV5) or ']' (INV3)
static std::string breakend(
    const std::string& id,
    const std::string& mateId,
    const long         pos,
    const long         matePos,
    const char         bracket,
    const std::string& moreInfo) {
  const std::string mate(std::string(1, bracket) + "chr1:" + std::to_string(matePos) + bracket);
  const std::string alt((bracket == '[') ? mate + "N" : "N" + mate);
  return "chr1\t" + std::to_string(pos) + "\t" + id + "\tN\t" + alt + "\t50\tPASS\tSVTYPE=BND;MATEID=" + mateId +
         moreInfo + "\n";
}

static const std::string columnNames("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
static const std::string inversionDefinitions(
    "##INFO=<ID=INV3,Number=0,Type=Flag,Description=\"Inversion breakends open 3' of reported location\">\n"
    "##INFO=<ID=INV5,Number=0,Type=Flag,Description=\"Inversion breakends open 5' of reported location\">\n"
    "##ALT=<ID=INV,Description=\"Inversion\">\n");

BOOST_AUTO_TEST_CASE(test_convertSitesOnlyVcf) {
  const VcfLines input{
      "##fileformat=VCFv4.1\n", columnNames,
      breakend("MantaBND:1:0:1:0:0:0:0", "MantaBND:1:0:1:0:0:0:1", 100, 200, ']', ""),
      breakend("MantaBND:1:0:1:0:0:0:1", "MantaBND:1:0:1:0:0:0:0", 200, 100, ']', "")};
  // definitions end the header and records have no empty ninth column
  const std::string expected(
      "##fileformat=VCFv4.1\n" + inversionDefinitions + columnNames +
      "chr1\t100\tMantaINV:1:0:1:0:0:0\tN\t<INV>\t50\tPASS\tEND=200;SVTYPE=INV;SVLEN=100;INV3\n");
  const std::string output(convert(input));
  BOOST_REQUIRE_EQUAL(output, expected);
  // converting the result again changes nothing, definitions are not repeated
  VcfLines           again;
  std::istringstream lines(output);
  for (std::string line; std::getline(lines, line);) again.push_back(line + "\n");
  BOOST_REQUIRE_EQUAL(convert(again), expected);
}

BOOST_AUTO_TEST_CASE(test_convertEventIds) {
  // the record identifiers are longer than the event identifier
  const std::string event(";EVENT=MantaBND:7:0:1:0:0:0:0");
  const std::string output(convert(
      {columnNames, breakend("MantaBND:7:0:1:12:0:0:0", "MantaBND:7:0:1:12:0:0:1", 100, 200, ']', event),
       breakend("MantaBND:7:0:1:12:0:0:1", "MantaBND:7:0:1:12:0:0:0", 200, 100, ']', event)}));
  BOOST_REQUIRE(output.find(";EVENT=MantaINV:7:0:1:0:0:0;INV3\n") != std::string::npos);

  // an event which also has another kind of record keeps its identifier
  const std::string other(
      "chr1\t300\tMantaBND:7:0:1:1:0:0:0\tN\tN]chr2:400]\t50\tPASS\tSVTYPE=BND;MATEID=x" + event + "\n");
  const std::string mixed(convert(
      {columnNames, breakend("MantaBND:7:0:1:0:0:0:0", "MantaBND:7:0:1:0:0:0:1", 100, 200, ']', event),
       breakend("MantaBND:7:0:1:0:0:0:1", "MantaBND:7:0:1:0:0:0:0", 200, 100, ']', event), other}));
  BOOST_REQUIRE(mixed.find("<INV>\t50\tPASS\tEND=200;SVTYPE=INV;SVLEN=100" + event + ";INV3\n") !=
                std::string::npos);
  BOOST_REQUIRE(mixed.find(other) != std::string::npos);
}

BOOST_AUTO_TEST_CASE(test_unconvertiblePairs) {
  const std::string event(";EVENT=MantaBND:2:0:1:0:0:0:0");
  const std::string imprecise(";IMPRECISE;CIPOS=-5,5");
  const VcfLines    cases[] = {
      // an imprecise record without its mate
      {breakend("MantaBND:2:0:1:0:0:0:0", "MantaBND:2:0:1:0:0:0:1", 100, 200, ']', imprecise + event)},
      // the mate of an imprecise record has no confidence interval
      {breakend("MantaBND:2:0:1:0:0:0:0", "MantaBND:2:0:1:0:0:0:1", 100, 200, ']', imprecise),
       breakend("MantaBND:2:0:1:0:0:0:1", "MantaBND:2:0:1:0:0:0:0", 200, 100, ']', ";IMPRECISE")},
      // no base precedes the first breakend
      {breakend("MantaBND:2:0:1:0:0:0:0", "MantaBND:2:0:1:0:0:0:1", 1, 200, '[', event),
       breakend("MantaBND:2:0:1:0:0:0:1", "MantaBND:2:0:1:0:0:0:0", 200, 1, '[', event)}};
  for (const VcfLines& records : cases) {
    VcfLines input{columnNames};
    input.insert(input.end(), records.begin(), records.end());
    std::string expected(inversionDefinitions + columnNames);
    for (const std::string& record : records) expected += record;
    BOOST_REQUIRE_EQUAL(convert(input), expected);
  }
}

BOOST_AUTO_TEST_CASE(test_convertedRecordOrder) {
  // INV5 records move one base left, among records which stay where they are
  VcfLines input{columnNames};
  for (long pos(100); pos < 106; ++pos) {
    const std::string n(std::to_string(pos));
    input.push_back("chr1\t" + n + "\tdel" + n + "\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL\n");
    input.push_back(breakend("MantaBND:" + n + ":0:0", "MantaBND:" + n + ":0:1", pos, 500, '[', ""));
  }
  std::istringstream output(convert(input));
  std::string        line;
  long               last(0);
  unsigned           count(0);
  while (std::getline(output, line)) {
    if (line.empty() || line[0] == '#') continue;
    const long pos(std::stol(line.substr(line.find('\t') + 1)));
    BOOST_REQUIRE_GE(pos, last);
    last = pos;
    count++;
  }
  BOOST_REQUIRE_EQUAL(count, 12u);
}

BOOST_AUTO_TEST_CASE(test_sortVcfStepConvertsInversions) {
  const std::string dir(testCaseDirs("inversion").front());
  const std::string input(joinPath(dir, "in.vcf"));
  const TemporaryDir tmp;
  const std::string  list(joinPath(tmp.path, "list"));
  OutputFile         listFile(list);
  listFile.write(input + "\n");
  listFile.close();

  const std::string plain(joinPath(tmp.path, "plain.vcf.gz"));
  const std::string converted(joinPath(tmp.path, "converted.vcf.gz"));
  runStep({"sort-vcf", list, plain});
  runStep({"sort-vcf", list, converted, "--convert-inversions", joinPath(testDataDir(), "inversion/ref.fa")});

  const ReferenceFetcher fetch(makeFastaFetcher(joinPath(testDataDir(), "inversion/ref.fa")));
  std::ostringstream     expected;
  convertInversions(readCompressedLines(plain), fetch, expected);
  std::string result;
  for (const std::string& line : readCompressedLines(converted)) result += line;
  BOOST_REQUIRE_EQUAL(result, expected.str());
  BOOST_REQUIRE(result.find("<INV>") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(test_familyTools) {
  const std::vector<std::string> cases(testCaseDirs("family"));
  BOOST_REQUIRE(!cases.empty());
  for (const std::string& dir : cases) {
    BOOST_TEST_CONTEXT(dir) {
      const VcfLines     input(readLines(joinPath(dir, "in.vcf")));
      const DeNovoResult result(scoreDeNovo(input, "kid", "dad", "mum"));
      std::string        vcf;
      for (const std::string& line : result.vcf) vcf += line;
      BOOST_REQUIRE_EQUAL(vcf, readAll(joinPath(dir, "in.de_novo.vcf")));
      BOOST_REQUIRE_EQUAL(result.stats, readAll(joinPath(dir, "in.de_novo.stats.txt")));

      std::ostringstream filtered;
      updateSampleFilter(input, filtered);
      BOOST_REQUIRE_EQUAL(filtered.str(), readAll(joinPath(dir, "sampleFT.vcf")));
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
