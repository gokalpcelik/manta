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
/// \brief A hash map of strings with an iteration order which does not depend on the compiler
///

#pragma once

#include <cstdint>
#include <cstring>
#include <deque>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/// A hash map from strings to values, supporting insertion and lookup.
///
/// The contigs produced by the assembler depend on the order in which it visits the words
/// of such a map. The standard library does not define that order, and it changes between
/// compiler releases. This class fixes it to the order of std::unordered_map in the GCC 6
/// standard library, which built the manta 1.6.0 release, so that results are
/// reproducible with any compiler.
///
/// Entries are kept in one linked list in which the entries of a bucket are adjacent. A
/// new entry goes to the front of its bucket, and the first entry of an empty bucket goes
/// to the front of the list.
template <typename Value>
class StableOrderStringMap {
  struct Node;

public:
  typedef std::pair<const std::string, Value> value_type;

  class const_iterator {
  public:
    explicit const_iterator(const Node* node = nullptr) : _node(node) {}

    const value_type& operator*() const { return _node->entry; }
    const value_type* operator->() const { return &_node->entry; }

    const_iterator& operator++() {
      _node = _node->next;
      return *this;
    }

    bool operator==(const const_iterator& rhs) const { return _node == rhs._node; }
    bool operator!=(const const_iterator& rhs) const { return _node != rhs._node; }

  private:
    const Node* _node;
  };

  StableOrderStringMap() = default;

  // nodes point to each other, so copying is not supported
  StableOrderStringMap(const StableOrderStringMap&) = delete;
  StableOrderStringMap& operator=(const StableOrderStringMap&) = delete;

  const_iterator begin() const { return const_iterator(_head.next); }
  const_iterator end() const { return const_iterator(nullptr); }
  const_iterator cbegin() const { return begin(); }
  const_iterator cend() const { return end(); }

  size_t size() const { return _nodes.size(); }

  bool empty() const { return _nodes.empty(); }

  void clear() {
    _nodes.clear();
    _buckets.clear();
    _head.next  = nullptr;
    _sizeIndex  = 0;
  }

  const_iterator find(const std::string& key) const { return const_iterator(findNode(key, hashString(key))); }

  size_t count(const std::string& key) const { return (findNode(key, hashString(key)) == nullptr) ? 0 : 1; }

  const Value& at(const std::string& key) const {
    const Node* node(findNode(key, hashString(key)));
    if (node == nullptr) throw std::out_of_range("StableOrderStringMap::at");
    return node->entry.second;
  }

  /// \return the value of key, after inserting a default value if the key is new
  ///
  /// References to values stay valid until the map is cleared or destroyed.
  Value& operator[](const std::string& key) {
    const uint64_t hash(hashString(key));
    Node*          node(findNode(key, hash));
    if (node != nullptr) return node->entry.second;

    // grow when the number of entries reaches the number of buckets
    if (_nodes.size() + 1 >= _buckets.size()) grow();

    _nodes.emplace_back(key, hash);
    node = &_nodes.back();
    insertAtBucketFront(node);
    return node->entry.second;
  }

  /// the string hash of the 64-bit GNU standard library (a variant of MurmurHash2)
  static uint64_t hashString(const std::string& str) {
    static const uint64_t multiplier((static_cast<uint64_t>(0xc6a4a793UL) << 32) + 0x5bd1e995UL);
    static const uint64_t seed(0xc70f6907UL);
    const auto            shiftMix = [](const uint64_t value) { return value ^ (value >> 47); };

    const size_t length(str.size());
    const size_t alignedLength(length & ~static_cast<size_t>(7));
    uint64_t     hash(seed ^ (length * multiplier));
    for (size_t pos(0); pos < alignedLength; pos += 8) {
      uint64_t data;
      std::memcpy(&data, str.data() + pos, sizeof(data));
      hash ^= shiftMix(data * multiplier) * multiplier;
      hash *= multiplier;
    }
    if (length != alignedLength) {
      uint64_t data(0);
      for (size_t pos(length); pos > alignedLength; --pos) {
        data = (data << 8) + static_cast<unsigned char>(str[pos - 1]);
      }
      hash ^= data;
      hash *= multiplier;
    }
    hash = shiftMix(hash) * multiplier;
    return shiftMix(hash);
  }

private:
  struct Link {
    Node* next = nullptr;
  };

  struct Node : public Link {
    Node(const std::string& key, const uint64_t initHash) : entry(key, Value()), hash(initHash) {}

    value_type entry;
    uint64_t   hash;
  };

  size_t bucketOf(const uint64_t hash) const { return static_cast<size_t>(hash % _buckets.size()); }

  Node* findNode(const std::string& key, const uint64_t hash) const {
    if (_buckets.empty()) return nullptr;
    const size_t bucket(bucketOf(hash));
    // each bucket records the link which precedes its first entry
    const Link* before(_buckets[bucket]);
    if (before == nullptr) return nullptr;
    for (Node* node(before->next); node != nullptr && bucketOf(node->hash) == bucket; node = node->next) {
      if (node->hash == hash && node->entry.first == key) return node;
    }
    return nullptr;
  }

  void insertAtBucketFront(Node* node) {
    const size_t bucket(bucketOf(node->hash));
    if (_buckets[bucket] != nullptr) {
      node->next             = _buckets[bucket]->next;
      _buckets[bucket]->next = node;
    } else {
      node->next = _head.next;
      _head.next = node;
      if (node->next != nullptr) _buckets[bucketOf(node->next->hash)] = node;
      _buckets[bucket] = &_head;
    }
  }

  void grow() {
    // bucket counts reached by a GNU standard library 6 table filled one entry at a time
    static const size_t bucketCounts[] = {
        2,        5,        11,       23,        47,        97,        199,       409,       823,
        1741,     3739,     7517,     15173,     30727,     62233,     126271,    256279,    520241,
        1056323,  2144977,  4355707,  8844859,   17961079,  36473443,  74066549,  150406843, 305431229,
        620239453, 1259520799};
    if (_sizeIndex >= sizeof(bucketCounts) / sizeof(bucketCounts[0])) {
      throw std::length_error("StableOrderStringMap is too large");
    }
    _buckets.assign(bucketCounts[_sizeIndex++], nullptr);

    // re-insert the entries in their current order
    Node* node(_head.next);
    _head.next = nullptr;
    while (node != nullptr) {
      Node* const next(node->next);
      insertAtBucketFront(node);
      node = next;
    }
  }

  std::deque<Node>   _nodes;
  std::vector<Link*> _buckets;
  Link               _head;
  size_t             _sizeIndex = 0;
};
