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

using namespace workflow;

BOOST_AUTO_TEST_SUITE(test_Py2Compat)

BOOST_AUTO_TEST_CASE(test_hash) {
  // values of hash() in 64-bit python 2.7
  BOOST_REQUIRE_EQUAL(py2StringHash(""), 0u);
  BOOST_REQUIRE_EQUAL(static_cast<int64_t>(py2StringHash("a")), 12416037344LL);
}

static std::string join(const std::vector<std::string>& words) {
  std::string result;
  for (const std::string& word : words) result += (result.empty() ? "" : " ") + word;
  return result;
}

BOOST_AUTO_TEST_CASE(test_containerOrder) {
  unsigned caseCount(0);
  for (std::string line : readLines(joinPath(testDataDir(), "py2order.txt"))) {
    line.pop_back();
    const std::vector<std::string> columns(pySplit(line, '\t'));
    BOOST_REQUIRE_EQUAL(columns.size(), 3u);

    Py2StringSet first;
    for (const std::string& key : pySplit(columns[0], ' ')) first.insert(key);
    BOOST_REQUIRE_EQUAL(join(first.keys()), columns[1]);

    // a dictionary filled from the iteration of another one
    Py2StringSet second;
    for (const std::string& key : first.keys()) second.insert(key);
    BOOST_REQUIRE_EQUAL(join(second.keys()), columns[2]);
    caseCount++;
  }
  BOOST_REQUIRE_GT(caseCount, 0u);
}

BOOST_AUTO_TEST_CASE(test_parsing) {
  BOOST_REQUIRE_EQUAL(pyStrip(" \t a b \r\n"), "a b");
  BOOST_REQUIRE_EQUAL(pySplitWhitespace(" a \t b \n").size(), 2u);
  BOOST_REQUIRE_EQUAL(pySplit("a\t\tb", '\t').size(), 3u);
  BOOST_REQUIRE_EQUAL(pyInt(" +12 "), 12);
  BOOST_REQUIRE_EQUAL(pyInt("-3"), -3);
  for (const char* bad : {"", "1.5", "a", "0x10", "1 2", "+"}) {
    BOOST_REQUIRE_THROW(pyInt(bad), std::runtime_error);
  }
  BOOST_REQUIRE_EQUAL(pyFloat(" 2e-1 "), 0.2);
  for (const char* bad : {"", "a", "0x1p3", "1.0x"}) {
    BOOST_REQUIRE_THROW(pyFloat(bad), std::runtime_error);
  }
}

BOOST_AUTO_TEST_SUITE_END()
