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
/// \brief VCF post-processing tools which are run by users, not by the workflow
///

#pragma once

#include "workflow/VcfProcessing.hpp"

#include <functional>
#include <iosfwd>
#include <string>

namespace workflow {

/// \return the reference sequence of chrom from start to end (1-based, closed), in upper case
typedef std::function<std::string(const std::string& chrom, long start, long end)> ReferenceFetcher;

/// \return a fetcher reading an indexed FASTA file
ReferenceFetcher makeFastaFetcher(const std::string& fastaPath);

/// Rewrite the pairs of breakend records which describe inversions as single <INV>
/// records, the format of manta 1.4.0 and earlier
///
/// A pair stays as it is if it can't be described this way: the mate's confidence interval
/// of an imprecise pair is missing, or the converted position would precede the chromosome.
void convertInversions(const VcfLines& input, const ReferenceFetcher& reference, std::ostream& output);

struct DeNovoResult {
  VcfLines    vcf;    ///< input with a DQ value for every sample
  std::string stats;  ///< summary of the inheritance conflicts
};

/// Mark variants whose proband genotype can't be inherited from the parents' genotypes
DeNovoResult scoreDeNovo(
    const VcfLines&    input,
    const std::string& probandId,
    const std::string& fatherId,
    const std::string& motherId);

/// Add or remove the "SampleFT" filter of germline records according to whether any
/// sample passes its sample level filters
void updateSampleFilter(const VcfLines& input, std::ostream& output);

}  // namespace workflow
