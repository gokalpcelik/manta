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

#include "workflow/Hardware.hpp"

#include "workflow/Py2Compat.hpp"
#include "workflow/Util.hpp"

namespace workflow {

unsigned getNodeCoreCount() {
  unsigned count(0);
  for (const std::string& line : readLines("/proc/cpuinfo")) {
    if (line.compare(0, 9, "processor") == 0) count++;
  }
  if (count == 0) {
    throw UsageError(
        "Failed to estimate cores on this node. Please provide job count argument (-j).");
  }
  return count;
}

long getNodeMemMb() {
  const std::vector<std::string> lines(readLines("/proc/meminfo"));
  if (!lines.empty()) {
    const std::vector<std::string> words(pySplitWhitespace(lines.front()));
    if (words.size() == 3) return 1 + ((pyInt(words[1]) - 1) / 1024);
  }
  throw UsageError(
      "Failed to estimate available memory on this node. Please provide available gigabyte argument (-g).");
}

}  // namespace workflow
