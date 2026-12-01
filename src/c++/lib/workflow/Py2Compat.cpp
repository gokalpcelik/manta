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

#include "workflow/Py2Compat.hpp"

#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace workflow {

uint64_t py2StringHash(const std::string& str) {
  if (str.empty()) return 0;
  uint64_t x = static_cast<uint64_t>(static_cast<unsigned char>(str[0])) << 7;
  for (const char c : str) {
    x = (static_cast<uint64_t>(1000003) * x) ^ static_cast<uint64_t>(static_cast<unsigned char>(c));
  }
  x ^= static_cast<uint64_t>(str.size());
  // -1 is reserved as an error value
  if (x == static_cast<uint64_t>(-1)) x = static_cast<uint64_t>(-2);
  return x;
}

static const size_t PY2_MIN_TABLE_SIZE(8);

Py2StringSet::Py2StringSet() : _table(PY2_MIN_TABLE_SIZE) {}

/// \return the slot holding key, or the empty slot where it would be inserted
size_t Py2StringSet::findSlot(const std::string& key, const uint64_t hash) const {
  const uint64_t mask(_table.size() - 1);
  uint64_t       i(hash & mask);
  uint64_t       perturb(hash);
  size_t         slot(static_cast<size_t>(i));
  while (_table[slot].isUsed && !((_table[slot].hash == hash) && (_table[slot].key == key))) {
    i    = (i << 2) + i + perturb + 1;
    slot = static_cast<size_t>(i & mask);
    perturb >>= 5;
  }
  return slot;
}

void Py2StringSet::resize(const size_t minUsed) {
  size_t newSize(PY2_MIN_TABLE_SIZE);
  while (newSize <= minUsed) newSize <<= 1;

  std::vector<Slot> oldTable(newSize);
  oldTable.swap(_table);
  for (Slot& slot : oldTable) {
    if (!slot.isUsed) continue;
    _table[findSlot(slot.key, slot.hash)] = std::move(slot);
  }
}

bool Py2StringSet::insert(const std::string& key) {
  const uint64_t hash(py2StringHash(key));
  Slot&          slot(_table[findSlot(key, hash)]);
  if (slot.isUsed) return false;
  slot.isUsed = true;
  slot.hash   = hash;
  slot.key    = key;
  _used++;
  if (_used * 3 >= _table.size() * 2) {
    resize((_used > 50000 ? 2 : 4) * _used);
  }
  return true;
}

bool Py2StringSet::contains(const std::string& key) const {
  return _table[findSlot(key, py2StringHash(key))].isUsed;
}

std::vector<std::string> Py2StringSet::keys() const {
  std::vector<std::string> result;
  result.reserve(_used);
  for (const Slot& slot : _table) {
    if (slot.isUsed) result.push_back(slot.key);
  }
  return result;
}

static bool isPySpace(const char c) {
  return (c == ' ') || ((c >= '\t') && (c <= '\r'));
}

std::string pyStrip(const std::string& str) {
  size_t begin(0);
  size_t end(str.size());
  while ((begin < end) && isPySpace(str[begin])) ++begin;
  while ((end > begin) && isPySpace(str[end - 1])) --end;
  return str.substr(begin, end - begin);
}

std::vector<std::string> pySplitWhitespace(const std::string& str) {
  std::vector<std::string> words;
  size_t                   pos(0);
  while (pos < str.size()) {
    if (isPySpace(str[pos])) {
      ++pos;
      continue;
    }
    const size_t begin(pos);
    while ((pos < str.size()) && !isPySpace(str[pos])) ++pos;
    words.push_back(str.substr(begin, pos - begin));
  }
  return words;
}

std::vector<std::string> pySplit(const std::string& str, const char delimiter) {
  std::vector<std::string> words;
  size_t                   begin(0);
  while (true) {
    const size_t end(str.find(delimiter, begin));
    if (end == std::string::npos) {
      words.push_back(str.substr(begin));
      return words;
    }
    words.push_back(str.substr(begin, end - begin));
    begin = end + 1;
  }
}

long pyInt(const std::string& str) {
  const std::string value(pyStrip(str));
  const size_t      digits((!value.empty() && (value[0] == '+' || value[0] == '-')) ? 1 : 0);
  if ((value.size() == digits) || (value.find_first_not_of("0123456789", digits) != std::string::npos)) {
    throw std::runtime_error("Can't parse integer from string: '" + str + "'");
  }
  errno = 0;
  const long result(std::strtol(value.c_str(), nullptr, 10));
  if (errno != 0) throw std::runtime_error("Integer out of range: '" + str + "'");
  return result;
}

double pyFloat(const std::string& str) {
  const std::string value(pyStrip(str));
  // python 2 does not accept hexadecimal floating point values
  if (value.empty() || (value.find_first_of("xX") != std::string::npos) ||
      (std::strlen(value.c_str()) != value.size())) {
    throw std::runtime_error("Can't parse number from string: '" + str + "'");
  }
  char*        end(nullptr);
  const double result(std::strtod(value.c_str(), &end));
  if (*end != '\0') throw std::runtime_error("Can't parse number from string: '" + str + "'");
  return result;
}

}  // namespace workflow
