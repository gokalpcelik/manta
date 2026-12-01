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
/// \brief Add or refresh the "SampleFT" filter of a germline VCF
///

#include "workflow/UserTools.hpp"

#include <unistd.h>

#include <iostream>
#include <string>

int main(int argc, char*[]) {
  if (argc != 1 || isatty(STDIN_FILENO)) {
    std::cout << "usage: updateSampleFTFilter < vcf > vcf_with_updated_filters\n\n"
                 "Add or refresh the \"SampleFT\" FILTER on each record of a germline manta VCF which does\n"
                 "not include a passing FORMAT/FT in at least one sample.\n";
    return 2;
  }
  try {
    workflow::VcfLines lines;
    std::string        line;
    while (std::getline(std::cin, line)) {
      if (!std::cin.eof()) line += '\n';
      lines.push_back(line);
    }
    workflow::updateSampleFilter(lines, std::cout);
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("Failed to write output");
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
