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
/// \brief Report inversions as single <INV> records instead of breakend pairs
///

#include "workflow/Steps.hpp"
#include "workflow/UserTools.hpp"
#include "workflow/Util.hpp"

#include <iostream>

int main(int argc, char* argv[]) {
  // the script of manta 1.6.0 also took the path of samtools first, which is ignored
  if (argc != 3 && argc != 4) {
    std::cerr << "usage: convertInversion <reference fasta> <vcf file> > converted_vcf\n";
    return 1;
  }
  try {
    const std::string fasta(argv[argc - 2]);
    const std::string vcf(argv[argc - 1]);
    workflow::checkFile(fasta, "reference");
    workflow::checkFile(vcf, "vcf");
    workflow::convertInversions(
        workflow::readCompressedLines(vcf), workflow::makeFastaFetcher(fasta), std::cout);
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("Failed to write output");
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
