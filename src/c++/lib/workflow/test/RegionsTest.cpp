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
#include "workflow/Py2Compat.hpp"
#include "workflow/Regions.hpp"

using namespace workflow;

BOOST_AUTO_TEST_SUITE(test_Regions)

BOOST_AUTO_TEST_CASE(test_parseGenomeRegion) {
  for (std::string line : readLines(joinPath(testDataDir(), "regionStrings.txt"))) {
    line.pop_back();
    const std::vector<std::string> columns(pySplit(line, '\t'));
    BOOST_TEST_CONTEXT(columns[0]) {
      if (columns.at(1) == "ERROR") {
        BOOST_REQUIRE_THROW(parseGenomeRegion(columns[0]), std::runtime_error);
        continue;
      }
      const GenomeRegion region(parseGenomeRegion(columns[0]));
      BOOST_REQUIRE_EQUAL(region.chrom, columns[1]);
      BOOST_REQUIRE_EQUAL(region.hasRange, columns.at(2) != "None");
      if (region.hasRange) {
        BOOST_REQUIRE_EQUAL(region.start, pyInt(columns[2]));
        BOOST_REQUIRE_EQUAL(region.end, pyInt(columns.at(3)));
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(test_segmentation) {
  const std::vector<std::string> cases(testCaseDirs("segments"));
  BOOST_REQUIRE(!cases.empty());
  for (const std::string& dir : cases) {
    ReferenceChroms           reference;
    std::vector<GenomeRegion> regions;
    std::string               bed;
    long                      scanSizeMb(0);
    for (std::string line : readLines(joinPath(dir, "case.txt"))) {
      line.pop_back();
      const std::vector<std::string> columns(pySplit(line, '\t'));
      if (columns[0] == "CHROM") {
        reference.order.push_back(columns[1]);
        reference.sizes[columns[1]] = pyInt(columns[2]);
      } else if (columns[0] == "SCAN") {
        scanSizeMb = pyInt(columns[1]);
      } else if (columns[0] == "BED") {
        bed = joinPath(dir, columns[1]);
      } else if (columns[0] == "REGION") {
        GenomeRegion region;
        region.chrom = columns[1];
        if (columns.size() > 2) {
          region.hasRange = true;
          region.start    = pyInt(columns[2]);
          region.end      = pyInt(columns[3]);
        }
        regions.push_back(region);
      }
    }

    const CallRegions callRegions(getCallRegions(reference, regions, bed));
    std::string       result;
    for (const std::string& chrom : callRegions.skippedChroms) result += "SKIP\t" + chrom + "\n";
    for (const auto& group :
         getGenomeSegmentGroups(getGenomeSegments(reference, callRegions, scanSizeMb * 1000000))) {
      result += "GROUP";
      for (const GenomeSegment& segment : group) result += "\t" + segment.id + "=" + segment.regionString();
      result += "\n";
    }
    for (const auto& group : getDepthChromGroups(reference, callRegions.skippedChroms)) {
      result += "DEPTH\t";
      for (size_t i(0); i < group.size(); ++i) result += (i ? " " : "") + std::to_string(group[i]);
      result += "\n";
    }

    std::string expected;
    for (const std::string& line : readLines(joinPath(dir, "expected.txt"))) expected += line;
    BOOST_TEST_CONTEXT(dir) { BOOST_REQUIRE_EQUAL(result, expected); }
  }
}

BOOST_AUTO_TEST_SUITE_END()
