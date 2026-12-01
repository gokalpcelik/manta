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

#include "workflow/VcfProcessing.hpp"

#include "workflow/Py2Compat.hpp"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <ostream>
#include <set>
#include <stdexcept>
#include <tuple>
#include <unordered_map>

namespace workflow {

namespace {

enum VcfColumn { CHROM = 0, POS, ID, REF, ALT, QUAL, FILTER, INFO, FORMAT, SAMPLE };

std::vector<std::string> splitRecord(const std::string& line, const size_t minColumns) {
  std::vector<std::string> words(pySplit(pyStrip(line), '\t'));
  if (words.size() < minColumns) {
    throw std::runtime_error("Unexpected format in VCF record: " + line);
  }
  return words;
}

/// true if info holds the flag key as a complete entry
bool isInfoFlag(const std::string& info, const std::string& key) {
  size_t pos(0);
  while ((pos = info.find(key, pos)) != std::string::npos) {
    const size_t end(pos + key.size());
    if ((pos == 0 || info[pos - 1] == ';') && (end == info.size() || info[end] == ';')) return true;
    pos++;
  }
  return false;
}

struct SortRecord {
  std::string line;
  size_t      contigOrder = 0;
  std::string chrom;
  long        pos = 0;
  long        end = 0;
  std::string ref;
  std::string alt;
  std::string id;
  std::string qual;
  bool        isPass = false;
  int         inversionState = 0;
  bool        hasMate = false;
  std::string mateId;
};

SortRecord parseSortRecord(const std::string& line) {
  const std::vector<std::string> words(splitRecord(line, INFO + 1));
  SortRecord                     record;
  record.line   = line;
  record.chrom  = words[CHROM];
  record.pos    = pyInt(words[POS]);
  record.id     = words[ID];
  record.ref    = words[REF];
  record.alt    = words[ALT];
  record.qual   = words[QUAL];
  record.isPass = (words[FILTER] == "PASS");

  const std::string& info(words[INFO]);
  const bool         isInv3(isInfoFlag(info, "INV3"));
  const bool         isInv5(isInfoFlag(info, "INV5"));
  if (isInv3 && isInv5) throw std::runtime_error("Record has both INV3 and INV5: " + line);
  if (isInv3) record.inversionState = 3;
  if (isInv5) record.inversionState = 5;

  record.end = record.pos + static_cast<long>(record.ref.size()) - 1;
  std::string value;
  if (findKeyValue(info, "END", ";", value)) record.end = pyInt(value);
  record.hasMate = findKeyValue(info, "MATEID", ";", record.mateId);
  return record;
}

bool isLongInsertionSequence(const std::string& alt) {
  return !alt.empty() && alt[0] != '<' && alt.size() >= 80;
}

/// true if two records describe the same variant
bool isEqualRecord(const SortRecord& a, const SortRecord& b) {
  if (a.chrom != b.chrom || a.pos != b.pos || a.ref != b.ref || a.end != b.end ||
      a.inversionState != b.inversionState) {
    return false;
  }
  if (a.alt == b.alt) return true;
  // a symbolic insertion matches a long assembled insertion
  if (a.alt == "<INS>") return isLongInsertionSequence(b.alt);
  if (b.alt == "<INS>") return isLongInsertionSequence(a.alt);
  return false;
}

/// choose the record to keep from a set of equal records and note the mates of the others
void resolveRecords(
    const std::vector<const SortRecord*>& equalSet,
    std::vector<const SortRecord*>&       kept,
    std::set<std::string>&                removedMateIds) {
  if (equalSet.empty()) return;

  size_t bestIndex(0);
  double bestQual(0);
  bool   isBestPass(false);
  bool   isBestAssembled(false);
  for (size_t index(0); index < equalSet.size(); ++index) {
    const SortRecord& record(*equalSet[index]);
    double            qual(0);
    try {
      qual = pyFloat(record.qual);
    } catch (const std::exception&) {
    }
    if (!(qual >= 0)) throw std::runtime_error("Unexpected quality in VCF record: " + record.line);

    const bool isAssembled(!record.alt.empty() && record.alt[0] != '<');
    const bool isNewPass(!isBestPass && record.isPass);
    const bool isHigherQual((isBestPass == record.isPass) && (qual > bestQual));
    const bool isNewAssembled(!isBestAssembled && isAssembled);
    if (isNewPass || isHigherQual || isNewAssembled) {
      bestIndex       = index;
      bestQual        = qual;
      isBestPass      = record.isPass;
      isBestAssembled = isAssembled;
    }
  }

  kept.push_back(equalSet[bestIndex]);
  for (size_t index(0); index < equalSet.size(); ++index) {
    if (index != bestIndex && equalSet[index]->hasMate) removedMateIds.insert(equalSet[index]->mateId);
  }
}

static const char CONTIG_PREFIX[] = "##contig=<ID=";

}  // namespace

bool findKeyValue(
    const std::string& text, const std::string& key, const char* terminators, std::string& value) {
  const std::string pattern(key + "=");
  const size_t      pos(text.find(pattern));
  if (pos == std::string::npos) return false;
  const size_t begin(pos + pattern.size());
  const size_t end(text.find_first_of(terminators, begin));
  value = text.substr(begin, (end == std::string::npos) ? std::string::npos : end - begin);
  return true;
}

VcfLines sortVcf(const std::vector<VcfLines>& inputs, const bool isPrintAll) {
  VcfLines                                header;
  std::unordered_map<std::string, size_t> contigOrder;
  size_t                                  contigCount(0);
  std::vector<SortRecord>                 records;

  for (size_t input(0); input < inputs.size(); ++input) {
    for (const std::string& line : inputs[input]) {
      if (!line.empty() && line[0] == '#') {
        if (input != 0) continue;
        header.push_back(line);
        static const size_t prefixSize(sizeof(CONTIG_PREFIX) - 1);
        if (line.compare(0, prefixSize, CONTIG_PREFIX) == 0) {
          const size_t end(line.find_first_of(",>", prefixSize));
          if (end != std::string::npos) {
            contigOrder.emplace(line.substr(prefixSize, end - prefixSize), contigCount++);
          }
        }
      } else {
        records.push_back(parseSortRecord(line));
      }
    }
  }
  for (SortRecord& record : records) {
    const auto iter(contigOrder.find(record.chrom));
    record.contigOrder = (iter == contigOrder.end()) ? contigCount : iter->second;
  }

  std::vector<const SortRecord*> sorted;
  sorted.reserve(records.size());
  for (const SortRecord& record : records) sorted.push_back(&record);
  std::stable_sort(sorted.begin(), sorted.end(), [](const SortRecord* a, const SortRecord* b) {
    return std::tie(a->contigOrder, a->chrom, a->pos, a->end, a->ref, a->alt, a->id) <
           std::tie(b->contigOrder, b->chrom, b->pos, b->end, b->ref, b->alt, b->id);
  });

  std::set<std::string> removedIds;
  if (!isPrintAll) {
    std::vector<const SortRecord*> kept;
    std::vector<const SortRecord*> equalSet;
    const SortRecord*              last(nullptr);
    for (const SortRecord* record : sorted) {
      // skip a record whose mate has been removed, so that breakend pairs stay consistent
      if (removedIds.count(record->id)) continue;
      if (last == nullptr || !isEqualRecord(*record, *last)) {
        resolveRecords(equalSet, kept, removedIds);
        equalSet.clear();
      }
      equalSet.push_back(record);
      last = record;
    }
    resolveRecords(equalSet, kept, removedIds);
    sorted.swap(kept);
  }

  VcfLines output(header);
  for (const SortRecord* record : sorted) {
    if (removedIds.count(record->id)) continue;
    output.push_back(record->line);
  }
  return output;
}

namespace {

struct PloidyRecord {
  std::string       chrom;
  long              pos    = 0;
  long              end    = 0;
  bool              isPass = false;
  bool              hasSvLen = false;
  long              svLen    = 0;
  std::string       svType;
  std::vector<long> genotypeCopies;

  bool isDeletionOrDuplication() const { return svType == "DEL" || svType == "DUP"; }
};

PloidyRecord parsePloidyRecord(const std::string& line) {
  const std::vector<std::string> words(splitRecord(line, FORMAT + 1));
  PloidyRecord                   record;
  record.chrom  = words[CHROM];
  record.pos    = pyInt(words[POS]);
  record.isPass = (words[FILTER] == "PASS");
  record.end    = record.pos + static_cast<long>(words[REF].size()) - 1;

  std::string value;
  if (findKeyValue(words[INFO], "END", ";\t", value)) record.end = pyInt(value);
  if (findKeyValue(words[INFO], "SVLEN", ";\t", value)) {
    record.hasSvLen = true;
    record.svLen    = pyInt(value);
  }
  findKeyValue(words[INFO], "SVTYPE", ";\t", record.svType);

  const std::vector<std::string> format(pySplit(words[FORMAT], ':'));
  const auto                     genotype(std::find(format.begin(), format.end(), "GT"));
  if (genotype == format.end()) throw std::runtime_error("Record has no genotype: " + line);
  const size_t genotypeIndex(static_cast<size_t>(genotype - format.begin()));
  for (size_t column(SAMPLE); column < words.size(); ++column) {
    const std::vector<std::string> values(pySplit(words[column], ':'));
    if (genotypeIndex >= values.size()) throw std::runtime_error("Record has no genotype: " + line);
    const std::vector<std::string> alleles(pySplit(values[genotypeIndex], '/'));
    if (alleles.size() < 2) throw std::runtime_error("Unexpected genotype in record: " + line);
    record.genotypeCopies.push_back(pyInt(alleles[0]) + pyInt(alleles[1]));
  }
  return record;
}

typedef std::set<std::tuple<std::string, long, long>> FilteredSites;

/// evaluate and remove the leading records of the block which end at or before nextPos
void processBlock(std::deque<PloidyRecord>& block, const long nextPos, FilteredSites& filtered) {
  while (!block.empty()) {
    const PloidyRecord& target(block.front());
    // records which could overlap the target have not all been read yet
    if (target.end > nextPos) break;

    const long          targetLength(target.hasSvLen ? std::labs(target.svLen) : -1);
    std::vector<long>   ploidy(target.genotypeCopies);
    std::vector<size_t> overlaps{0};
    for (size_t index(1); index < block.size(); ++index) {
      const PloidyRecord& record(block[index]);
      if (record.pos >= target.end) break;
      const long length(record.hasSvLen ? std::labs(record.svLen) : -1);
      if (length < 2 * targetLength && length > 0.5 * targetLength) {
        if (record.genotypeCopies.size() > ploidy.size()) {
          throw std::runtime_error("Inconsistent sample counts in VCF records");
        }
        for (size_t sample(0); sample < record.genotypeCopies.size(); ++sample) {
          ploidy[sample] += record.genotypeCopies[sample];
        }
        overlaps.push_back(index);
      }
    }

    const bool isAnomalous(
        std::any_of(ploidy.begin(), ploidy.end(), [](const long copies) { return copies > 2; }));
    for (auto iter(overlaps.rbegin()); iter != overlaps.rend(); ++iter) {
      if (isAnomalous) {
        const PloidyRecord& site(block[*iter]);
        filtered.emplace(site.chrom, site.pos, site.end);
      }
      block.erase(block.begin() + static_cast<std::ptrdiff_t>(*iter));
    }
  }
}

FilteredSites findStackedVariants(const VcfLines& input, std::ostream& log) {
  FilteredSites            filtered;
  std::deque<PloidyRecord> block;
  long                     maxEnd(-1);
  unsigned long            count(0);

  for (const std::string& line : input) {
    if (!line.empty() && line[0] == '#') continue;
    const PloidyRecord record(parsePloidyRecord(line));
    count++;
    if (!record.isPass || !record.isDeletionOrDuplication()) continue;

    const std::string targetChrom(block.empty() ? record.chrom : block.front().chrom);
    const long        targetEnd(block.empty() ? record.end : block.front().end);

    // extend the block until a record starts beyond the target's end
    if (record.chrom == targetChrom && record.pos < targetEnd) {
      block.push_back(record);
      maxEnd = std::max(maxEnd, record.end);
    } else {
      long nextPos(record.pos);
      if (record.chrom != targetChrom) {
        nextPos = maxEnd + 1;
        maxEnd  = -1;
      }
      processBlock(block, nextPos, filtered);
      block.push_back(record);
      maxEnd = std::max(maxEnd, record.end);
    }
  }
  processBlock(block, maxEnd + 1, filtered);

  log << "Processed " << count << " sites in the vcf.\n";
  log << "Filtered " << filtered.size() << " sites due to ploidy.\n";
  return filtered;
}

}  // namespace

VcfLines ploidyFilter(const VcfLines& input, std::ostream& log) {
  static const char filterHeader[] =
      "##FILTER=<ID=Ploidy,Description=\"For DEL & DUP variants, the genotypes of overlapping variants "
      "(with similar size) are inconsistent with diploid expectation\">\n";

  const FilteredSites filtered(findStackedVariants(input, log));

  VcfLines output;
  bool     isHeaderAdded(false);
  for (const std::string& line : input) {
    if (line.empty() || line[0] != '#') {
      const PloidyRecord record(parsePloidyRecord(line));
      if (record.isPass && record.isDeletionOrDuplication() &&
          filtered.count(std::make_tuple(record.chrom, record.pos, record.end))) {
        std::vector<std::string> words(splitRecord(line, FORMAT + 1));
        words[FILTER] = "Ploidy";
        std::string edited(words[0]);
        for (size_t column(1); column < words.size(); ++column) edited += '\t' + words[column];
        output.push_back(edited + '\n');
        continue;
      }
    } else if (!isHeaderAdded && line.compare(0, 8, "##FILTER") == 0) {
      output.push_back(filterHeader);
      isHeaderAdded = true;
    }
    output.push_back(line);
  }
  return output;
}

bool isSmallIndelRecord(const std::string& line, const long maxSize) {
  const std::vector<std::string> words(splitRecord(line, ALT + 1));
  pyInt(words[POS]);
  const std::string& alt(words[ALT]);
  // symbolic alleles and translocations
  if (alt.find_first_of("<[]:") != std::string::npos) return false;
  if (alt.find(',') != std::string::npos) {
    throw std::runtime_error("Unexpected multiple alternate alleles in record: " + line);
  }
  const long maxLength(maxSize + 1);
  return static_cast<long>(words[REF].size()) <= maxLength && static_cast<long>(alt.size()) <= maxLength;
}

VcfLines replaceCmdline(const VcfLines& input, const std::string& cmdline) {
  static const std::string prefix("##cmdline=");
  const std::string        newLine(prefix + cmdline + "\n");

  VcfLines output;
  bool     isWritten(false);
  for (const std::string& line : input) {
    if (line.compare(0, 2, "##") == 0) {
      if (line.compare(0, prefix.size(), prefix) == 0) {
        output.push_back(newLine);
        isWritten = true;
        continue;
      }
    } else if (!isWritten) {
      output.push_back(newLine);
      isWritten = true;
    }
    output.push_back(line);
  }
  return output;
}

}  // namespace workflow
