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
/// \brief Reference chromosomes, target regions and the division of the genome into tasks
///

#pragma once

#include <map>
#include <set>
#include <string>
#include <vector>

namespace workflow {

/// a region in samtools coordinates (1-based, closed)
struct GenomeRegion {
  std::string chrom;
  bool        hasRange = false;
  long        start    = 0;
  long        end      = 0;
};

struct ReferenceChroms {
  std::vector<std::string>    order;
  std::map<std::string, long> sizes;
};

/// chromosome order and sizes from a fasta index
ReferenceChroms readReferenceChroms(const std::string& faiPath);

/// parse "chrom" or "chrom:start-end"
GenomeRegion parseGenomeRegion(const std::string& regionString);

/// chromosome names of a tabix indexed file, in index order
std::vector<std::string> getTabixChromNames(const std::string& path);

struct CallRegions {
  /// regions to call, empty means the whole genome
  std::vector<GenomeRegion> regions;
  /// chromosomes without a single base requested for calling
  std::set<std::string>     skippedChroms;
};

/// combine the --region arguments with the call regions BED file (empty path if none)
CallRegions getCallRegions(
    const ReferenceChroms&           reference,
    const std::vector<GenomeRegion>& genomeRegions,
    const std::string&               callRegionsBed);

struct GenomeSegment {
  std::string chrom;
  long        begin = 0;
  long        end   = 0;
  std::string id;

  std::string regionString() const {
    return chrom + ':' + std::to_string(begin) + '-' + std::to_string(end);
  }

  long size() const { return (end - begin) + 1; }
};

/// cut the target regions into segments no larger than scanSize
std::vector<GenomeSegment> getGenomeSegments(
    const ReferenceChroms& reference, const CallRegions& callRegions, long scanSize);

/// clump consecutive small segments together
std::vector<std::vector<GenomeSegment>> getGenomeSegmentGroups(const std::vector<GenomeSegment>& segments);

/// index and filtered name of a chromosome, safe for use in task and file names
std::string getRobustChromId(size_t chromIndex, const std::string& chrom);

/// consecutive small chromosomes grouped for depth estimation, as indices into reference.order
std::vector<std::vector<size_t>> getDepthChromGroups(
    const ReferenceChroms& reference, const std::set<std::string>& skippedChroms);

}  // namespace workflow
