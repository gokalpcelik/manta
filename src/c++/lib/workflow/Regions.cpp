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

#include "workflow/Regions.hpp"

#include "workflow/Py2Compat.hpp"
#include "workflow/Util.hpp"

#include "htslib/hts.h"
#include "htslib/kstring.h"
#include "htslib/tbx.h"

#include <algorithm>
#include <cstdlib>
#include <memory>

namespace workflow {

static const long MIN_GROUP_SIZE(200000);

ReferenceChroms readReferenceChroms(const std::string& faiPath) {
  ReferenceChroms result;
  for (const std::string& line : readLines(faiPath)) {
    const std::vector<std::string> words(pySplit(pyStrip(line), '\t'));
    if (words.size() < 2) throw std::runtime_error("Unexpected format in fasta index file: " + faiPath);
    result.order.push_back(words[0]);
    result.sizes[words[0]] = pyInt(words[1]);
  }
  return result;
}

GenomeRegion parseGenomeRegion(const std::string& regionString) {
  const auto error = [&regionString]() {
    return std::runtime_error("Unexpected format in genome region string: " + regionString);
  };

  const std::string stripped(pyStrip(regionString));
  const size_t      colon(stripped.rfind(':'));

  GenomeRegion region;
  region.chrom = stripped.substr(0, colon);
  if (region.chrom.empty()) throw error();
  if (colon == std::string::npos) return region;

  const std::string range(stripped.substr(colon + 1));
  if (range.empty()) throw error();
  const std::vector<std::string> words(pySplit(range, '-'));
  if (words.size() != 2) {
    // assume this is a chromosome name containing ':', such as an HLA allele
    region.chrom = stripped;
    return region;
  }
  try {
    region.start = pyInt(words[0]);
    region.end   = pyInt(words[1]);
  } catch (const std::exception&) {
    throw error();
  }
  if ((region.end < region.start) || (region.start < 1) || (region.end < 1)) throw error();
  region.hasRange = true;
  return region;
}

namespace {

struct TabixDeleter {
  void operator()(tbx_t* index) const { tbx_destroy(index); }
};
struct HtsFileDeleter {
  void operator()(htsFile* file) const { hts_close(file); }
};
struct IteratorDeleter {
  void operator()(hts_itr_t* iterator) const { tbx_itr_destroy(iterator); }
};

/// region queries against a tabix indexed BED file
class TabixBed {
public:
  explicit TabixBed(const std::string& path)
    : _path(path), _file(hts_open(path.c_str(), "r")), _index(tbx_index_load(path.c_str())) {
    if (!_file) throw std::runtime_error("Can't open BED file: " + path);
    if (!_index) throw std::runtime_error("Can't load the tabix index of BED file: " + path);
  }

  std::vector<std::string> chromNames() const {
    int                                    count(0);
    const std::unique_ptr<const char*, void (*)(const char**)> names(
        tbx_seqnames(_index.get(), &count), [](const char** ptr) { std::free(ptr); });
    if (!names && count != 0) throw std::runtime_error("Can't read chromosome names of: " + _path);
    return std::vector<std::string>(names.get(), names.get() + count);
  }

  /// lines overlapping [start, end], in file order
  std::vector<std::string> query(const std::string& chrom, const long start, const long end) {
    std::vector<std::string> lines;
    const int                tid(tbx_name2id(_index.get(), chrom.c_str()));
    if (tid < 0) return lines;
    const std::unique_ptr<hts_itr_t, IteratorDeleter> iterator(
        tbx_itr_queryi(_index.get(), tid, start - 1, end));
    if (!iterator) throw std::runtime_error("Can't query BED file: " + _path);
    kstring_t line = KS_INITIALIZE;
    int       status(0);
    while ((status = tbx_itr_next(_file.get(), _index.get(), iterator.get(), &line)) >= 0) {
      lines.emplace_back(line.s, line.l);
    }
    ks_free(&line);
    if (status < -1) throw std::runtime_error("Failed while reading BED file: " + _path);
    return lines;
  }

private:
  std::string                              _path;
  std::unique_ptr<htsFile, HtsFileDeleter> _file;
  std::unique_ptr<tbx_t, TabixDeleter>     _index;
};

}  // namespace

std::vector<std::string> getTabixChromNames(const std::string& path) {
  return TabixBed(path).chromNames();
}

/// \return the parts of the BED intervals which lie inside genomeRegion
static std::vector<GenomeRegion> getOverlapCallRegions(
    TabixBed& bed, const std::string& bedPath, const GenomeRegion& genomeRegion) {
  std::vector<GenomeRegion> result;
  for (const std::string& line : bed.query(genomeRegion.chrom, genomeRegion.start, genomeRegion.end)) {
    const auto error = [&]() {
      return std::runtime_error("Unexpected format in bed file: " + bedPath + "\n" + line);
    };
    const std::vector<std::string> words(pySplitWhitespace(line));
    if (words.size() < 3) throw error();
    const long callStart(pyInt(words[1]) + 1);
    const long callEnd(pyInt(words[2]));
    if (callEnd < callStart) throw error();

    GenomeRegion region;
    region.chrom    = genomeRegion.chrom;
    region.hasRange = true;
    region.start    = std::max(genomeRegion.start, callStart);
    region.end      = std::min(genomeRegion.end, callEnd);
    result.push_back(region);
  }
  return result;
}

CallRegions getCallRegions(
    const ReferenceChroms&           reference,
    const std::vector<GenomeRegion>& genomeRegions,
    const std::string&               callRegionsBed) {
  CallRegions result;
  if (genomeRegions.empty() && callRegionsBed.empty()) return result;

  std::set<std::string> skipped(reference.order.begin(), reference.order.end());
  for (const GenomeRegion& region : genomeRegions) {
    if (reference.sizes.count(region.chrom) == 0) {
      throw std::runtime_error(
          "Unexpected chromosome '" + region.chrom + "' in the argument of target regions (--region)");
    }
    skipped.erase(region.chrom);
  }

  if (callRegionsBed.empty()) {
    result.regions       = genomeRegions;
    result.skippedChroms = skipped;
    return result;
  }

  TabixBed bed(callRegionsBed);

  // The original workflow iterated a python set here, which determines the order of the
  // graph building tasks and therefore the order in which graphs are merged.
  Py2StringSet bedChroms;
  for (const std::string& chrom : bed.chromNames()) bedChroms.insert(pyStrip(chrom));

  std::set<std::string> bedSkipped(reference.order.begin(), reference.order.end());
  for (const std::string& chrom : bedChroms.keys()) {
    if (reference.sizes.count(chrom) == 0) {
      throw std::runtime_error(
          "Unexpected chromosome '" + chrom + "' in the bed file of call regions " + callRegionsBed);
    }
    bedSkipped.erase(chrom);
  }

  if (genomeRegions.empty()) {
    result.skippedChroms = bedSkipped;
    for (const std::string& chrom : bedChroms.keys()) {
      GenomeRegion chromRegion;
      chromRegion.chrom    = chrom;
      chromRegion.hasRange = true;
      chromRegion.start    = 1;
      chromRegion.end      = reference.sizes.at(chrom);
      const std::vector<GenomeRegion> overlaps(getOverlapCallRegions(bed, callRegionsBed, chromRegion));
      result.regions.insert(result.regions.end(), overlaps.begin(), overlaps.end());
    }
  } else {
    result.skippedChroms = skipped;
    result.skippedChroms.insert(bedSkipped.begin(), bedSkipped.end());
    for (GenomeRegion region : genomeRegions) {
      if (!region.hasRange) {
        region.hasRange = true;
        region.start    = 1;
        region.end      = reference.sizes.at(region.chrom);
      }
      const std::vector<GenomeRegion> overlaps(getOverlapCallRegions(bed, callRegionsBed, region));
      result.regions.insert(result.regions.end(), overlaps.begin(), overlaps.end());
    }
  }
  return result;
}

std::string getRobustChromId(const size_t chromIndex, const std::string& chrom) {
  std::string index(std::to_string(chromIndex));
  if (index.size() < 3) index.insert(0, 3 - index.size(), '0');

  std::string name(chrom);
  for (char& c : name) {
    const bool isSafe((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_' ||
                      c == '-');
    if (!isSafe) c = '_';
  }
  return index + "_" + name;
}

static void addChromSegments(
    std::vector<GenomeSegment>& segments,
    const size_t                chromIndex,
    const std::string&          chrom,
    const long                  chromSizeInReference,
    const long                  scanSize,
    const GenomeRegion*         region) {
  long       chromStart(1);
  long       chromEnd(chromSizeInReference);
  const bool hasRange(region != nullptr && region->hasRange);
  if (hasRange) {
    chromStart = region->start;
    chromEnd   = region->end;
  }

  const long chromSize(chromEnd - chromStart + 1);
  if (chromSize < 1) return;
  const long segmentCount(1 + ((chromSize - 1) / scanSize));
  const long segmentBaseSize(chromSize / segmentCount);
  const long largerSegmentCount(chromSize % segmentCount);

  std::string regionId(getRobustChromId(chromIndex, chrom));
  if (hasRange) regionId += "-" + std::to_string(region->start) + "-" + std::to_string(region->end);

  long start(chromStart);
  for (long binId(0); binId < segmentCount; ++binId) {
    const long segmentSize(segmentBaseSize + ((binId < largerSegmentCount) ? 1 : 0));
    std::string binString(std::to_string(binId));
    if (binString.size() < 4) binString.insert(0, 4 - binString.size(), '0');

    GenomeSegment segment;
    segment.chrom = chrom;
    segment.begin = start;
    segment.end   = std::min(start + (segmentSize - 1), chromStart + chromSize);
    segment.id    = "chromId_" + regionId + "_" + binString;
    segments.push_back(segment);
    start = segment.end + 1;
  }
}

std::vector<GenomeSegment> getGenomeSegments(
    const ReferenceChroms& reference, const CallRegions& callRegions, const long scanSize) {
  if (scanSize < 1) throw UsageError("The scan size must be at least 1 megabase");

  std::vector<GenomeSegment> segments;
  if (callRegions.regions.empty()) {
    for (size_t index(0); index < reference.order.size(); ++index) {
      const std::string& chrom(reference.order[index]);
      addChromSegments(segments, index, chrom, reference.sizes.at(chrom), scanSize, nullptr);
    }
    return segments;
  }

  std::map<std::string, size_t> chromIndex;
  for (size_t index(0); index < reference.order.size(); ++index) {
    chromIndex.emplace(reference.order[index], index);
  }
  for (const GenomeRegion& region : callRegions.regions) {
    const auto iter(chromIndex.find(region.chrom));
    if (iter == chromIndex.end()) continue;
    addChromSegments(
        segments, iter->second, region.chrom, reference.sizes.at(region.chrom), scanSize, &region);
  }
  return segments;
}

std::vector<std::vector<GenomeSegment>> getGenomeSegmentGroups(const std::vector<GenomeSegment>& segments) {
  std::vector<std::vector<GenomeSegment>> groups;
  std::vector<GenomeSegment>              group;
  long                                    headSize(0);
  for (const GenomeSegment& segment : segments) {
    if (headSize + segment.size() <= MIN_GROUP_SIZE) {
      group.push_back(segment);
      headSize += segment.size();
    } else {
      if (!group.empty()) groups.push_back(group);
      group    = {segment};
      headSize = segment.size();
    }
  }
  if (!group.empty()) groups.push_back(group);
  return groups;
}

std::vector<std::vector<size_t>> getDepthChromGroups(
    const ReferenceChroms& reference, const std::set<std::string>& skippedChroms) {
  std::vector<std::vector<size_t>> groups;
  std::vector<size_t>              group;
  long                             headSize(0);
  for (size_t index(0); index < reference.order.size(); ++index) {
    const std::string& chrom(reference.order[index]);
    if (skippedChroms.count(chrom)) continue;
    const long chromSize(reference.sizes.at(chrom));
    if (headSize + chromSize <= MIN_GROUP_SIZE) {
      group.push_back(index);
      headSize += chromSize;
    } else {
      if (!group.empty()) groups.push_back(group);
      group    = {index};
      headSize = chromSize;
    }
  }
  if (!group.empty()) groups.push_back(group);
  return groups;
}

}  // namespace workflow
