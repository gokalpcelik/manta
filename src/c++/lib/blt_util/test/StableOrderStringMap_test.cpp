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

#include "blt_util/StableOrderStringMap.hpp"

#include <functional>
#include <map>

BOOST_AUTO_TEST_SUITE(test_StableOrderStringMap)

static std::string makeKey(unsigned value) {
  std::string key;
  for (unsigned base(0); base < 3 + value % 40; ++base) {
    key += "ACGT"[(value + base * 7 + value / (base + 1)) % 4];
  }
  return key + std::to_string(value);
}

#ifdef __GLIBCXX__
BOOST_AUTO_TEST_CASE(test_hashMatchesGnuLibrary) {
  const std::hash<std::string> standardHash;
  for (unsigned value(0); value < 2000; ++value) {
    const std::string key(makeKey(value));
    BOOST_REQUIRE_EQUAL(StableOrderStringMap<int>::hashString(key), standardHash(key));
  }
  BOOST_REQUIRE_EQUAL(StableOrderStringMap<int>::hashString(""), standardHash(""));
}
#endif

BOOST_AUTO_TEST_CASE(test_insertAndLookup) {
  StableOrderStringMap<unsigned>  map;
  std::map<std::string, unsigned> expected;
  BOOST_REQUIRE(map.begin() == map.end());
  BOOST_REQUIRE_EQUAL(map.count("A"), 0u);

  for (unsigned value(0); value < 10000; ++value) {
    const std::string key(makeKey(value % 3000));
    map[key] += value;
    expected[key] += value;
  }
  BOOST_REQUIRE_EQUAL(map.size(), expected.size());

  std::map<std::string, unsigned> visited;
  for (const auto& entry : map) {
    BOOST_REQUIRE(visited.insert(entry).second);
  }
  BOOST_REQUIRE(visited == expected);

  for (const auto& entry : expected) {
    BOOST_REQUIRE_EQUAL(map.at(entry.first), entry.second);
    BOOST_REQUIRE(map.find(entry.first) != map.end());
  }
  BOOST_REQUIRE(map.find("missing") == map.end());
  BOOST_REQUIRE_THROW(map.at("missing"), std::out_of_range);

  map.clear();
  BOOST_REQUIRE(map.empty());
  map["A"] = 1;
  BOOST_REQUIRE_EQUAL(map.size(), 1u);
}

BOOST_AUTO_TEST_SUITE_END()
