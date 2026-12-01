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

/// \file
/// \brief Behaviours of the original python 2 workflow which affect results
///

#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace workflow {

/// Hash of a byte string, as computed by 64-bit CPython 2.7 without hash randomization
uint64_t py2StringHash(const std::string& str);

/// The keys of a python 2.7 set or dict of strings, in the order python iterates them.
///
/// Both containers use the same hashing, probing and growth rules as long as nothing is
/// deleted. The iteration order depends on the insertion sequence when keys collide.
class Py2StringSet {
public:
  Py2StringSet();

  /// \return true if the key was not already present
  bool insert(const std::string& key);

  bool contains(const std::string& key) const;

  size_t size() const { return _used; }

  /// keys in python iteration order
  std::vector<std::string> keys() const;

private:
  struct Slot {
    bool        isUsed = false;
    uint64_t    hash   = 0;
    std::string key;
  };

  size_t findSlot(const std::string& key, uint64_t hash) const;

  void resize(size_t minUsed);

  std::vector<Slot> _table;
  size_t            _used = 0;
};

/// python str.strip()
std::string pyStrip(const std::string& str);

/// python str.split() (runs of whitespace separate words, no empty words)
std::vector<std::string> pySplitWhitespace(const std::string& str);

/// python str.split(delimiter)
std::vector<std::string> pySplit(const std::string& str, char delimiter);

/// python int(str): surrounding whitespace and a sign are accepted, anything else throws
long pyInt(const std::string& str);

/// python float(str), throws if the whole string is not a number
double pyFloat(const std::string& str);

}  // namespace workflow
