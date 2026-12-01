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
/// \brief Transformations of the VCF files written by candidate generation
///
/// Lines are passed around with their newline characters.

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

namespace workflow {

typedef std::vector<std::string> VcfLines;

/// \return the text following the first "key=" in the string, up to the next character of
///         terminators, or false if the key does not occur
bool findKeyValue(
    const std::string& text, const std::string& key, const char* terminators, std::string& value);

/// Sort the records of one or more VCF files.
///
/// The header is taken from the first file. Records are ordered by header contig order,
/// chromosome, position, end, REF, ALT and ID. Unless isPrintAll is set, only the best of
/// each set of equivalent records is kept, and breakends whose mates were removed are
/// removed too.
VcfLines sortVcf(const std::vector<VcfLines>& inputs, bool isPrintAll);

/// Apply the "Ploidy" filter to overlapping deletions and duplications of similar size
/// whose genotypes imply more than two haplotypes
VcfLines ploidyFilter(const VcfLines& input, std::ostream& log);

/// \return true if a candidate record is a plain insertion/deletion no longer than maxSize
bool isSmallIndelRecord(const std::string& line, long maxSize);

/// replace the "##cmdline=" header line, or add it at the end of the "##" header lines
VcfLines replaceCmdline(const VcfLines& input, const std::string& cmdline);

}  // namespace workflow
