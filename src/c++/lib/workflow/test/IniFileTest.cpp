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
#include "workflow/IniFile.hpp"

using namespace workflow;

BOOST_AUTO_TEST_SUITE(test_IniFile)

BOOST_AUTO_TEST_CASE(test_matchesPythonParser) {
  unsigned count(0);
  for (; isFile(joinPath(testDataDir(), "ini/" + std::to_string(count) + ".ini")); ++count) {
    const std::string stem(joinPath(testDataDir(), "ini/" + std::to_string(count)));
    std::string       result;
    for (const auto& section : readIniFile(stem + ".ini")) {
      result += "[" + section.first + "]\n";
      for (const auto& option : section.second) {
        std::string value;
        for (const char c : option.second) value += (c == '\n') ? std::string("\\n") : std::string(1, c);
        result += option.first + "\t" + value + "\n";
      }
    }
    std::string expected;
    for (const std::string& line : readLines(stem + ".expected")) expected += line;
    BOOST_TEST_CONTEXT(stem) { BOOST_REQUIRE_EQUAL(result, expected); }
  }
  BOOST_REQUIRE_GT(count, 0u);
}

BOOST_AUTO_TEST_CASE(test_errors) {
  const TemporaryDir tmp;
  for (const char* text : {"a = 1\n", "[s]\nnovalue\n", "[s]\n  indented = 1\n", "[s]\na = %(missing)s\n",
                           "[s]\na = 50%\n"}) {
    const std::string path(joinPath(tmp.path, "bad.ini"));
    OutputFile        out(path);
    out.write(text);
    out.close();
    BOOST_TEST_CONTEXT(text) { BOOST_REQUIRE_THROW(readIniFile(path), UsageError); }
  }
}

BOOST_AUTO_TEST_SUITE_END()
