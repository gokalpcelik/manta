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
#include "workflow/VcfProcessing.hpp"

#include <sstream>

using namespace workflow;

BOOST_AUTO_TEST_SUITE(test_VcfProcessing)

static std::string concat(const VcfLines& lines) {
  std::string result;
  for (const std::string& line : lines) result += line;
  return result;
}

BOOST_AUTO_TEST_CASE(test_matchesPythonScripts) {
  const std::vector<std::string> cases(testCaseDirs("vcf"));
  BOOST_REQUIRE(!cases.empty());
  for (const std::string& dir : cases) {
    BOOST_TEST_CONTEXT(dir) {
      std::vector<VcfLines> inputs;
      for (unsigned i(0); isFile(joinPath(dir, "in" + std::to_string(i) + ".vcf")); ++i) {
        inputs.push_back(readLines(joinPath(dir, "in" + std::to_string(i) + ".vcf")));
      }
      const VcfLines sorted(sortVcf(inputs, false));
      BOOST_REQUIRE_EQUAL(concat(sorted), concat(readLines(joinPath(dir, "sorted.vcf"))));
      const VcfLines sortedAll(sortVcf(inputs, true));
      BOOST_REQUIRE_EQUAL(concat(sortedAll), concat(readLines(joinPath(dir, "sortedAll.vcf"))));

      std::ostringstream log;
      BOOST_REQUIRE_EQUAL(concat(ploidyFilter(sorted, log)), concat(readLines(joinPath(dir, "ploidy.vcf"))));

      for (const long maxSize : {1, 3, 49, 100}) {
        const std::string path(joinPath(dir, "small." + std::to_string(maxSize) + ".vcf"));
        if (!isFile(path)) continue;
        std::string small;
        for (const std::string& line : sortedAll) {
          if (line[0] == '#' || isSmallIndelRecord(line, maxSize)) small += line;
        }
        BOOST_REQUIRE_EQUAL(small, concat(readLines(path)));
      }

      BOOST_REQUIRE_EQUAL(concat(replaceCmdline(inputs.at(0), "/bin/manta --bam a.bam")),
                          concat(readLines(joinPath(dir, "cmdline.vcf"))));
    }
  }
}

BOOST_AUTO_TEST_CASE(test_depthAndEdgeLogSteps) {
  const std::vector<std::string> cases(testCaseDirs("depth"));
  BOOST_REQUIRE(!cases.empty());
  const TemporaryDir tmp;
  for (const std::string& dir : cases) {
    BOOST_TEST_CONTEXT(dir) {
      const std::string        depth(joinPath(tmp.path, "depth.txt"));
      std::vector<std::string> arguments{"merge-chrom-depth", depth};
      for (unsigned i(0); isFile(joinPath(dir, "in" + std::to_string(i) + ".txt")); ++i) {
        arguments.push_back(joinPath(dir, "in" + std::to_string(i) + ".txt"));
      }
      runStep(arguments);
      BOOST_REQUIRE_EQUAL(concat(readLines(depth)), concat(readLines(joinPath(dir, "out.txt"))));

      const std::string list(joinPath(tmp.path, "logs.list"));
      OutputFile        listFile(list);
      listFile.write(joinPath(dir, "log0.txt") + "\n" + joinPath(dir, "log1.txt") + "\n");
      listFile.close();
      const std::string sorted(joinPath(tmp.path, "logs.sorted"));
      runStep({"sort-edge-logs", list, sorted});
      BOOST_REQUIRE_EQUAL(concat(readLines(sorted)), concat(readLines(joinPath(dir, "logs.sorted"))));
    }
  }
}

BOOST_AUTO_TEST_CASE(test_compressedLines) {
  const TemporaryDir tmp;
  const std::string  path(joinPath(tmp.path, "a.gz"));
  const VcfLines     lines{"first\n", std::string(200000, 'x') + "\n", "unterminated"};
  writeBgzfLines(path, lines);
  BOOST_REQUIRE(readCompressedLines(path) == lines);
}

BOOST_AUTO_TEST_SUITE_END()
