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
/// \brief Find structural variants with inheritance conflicts in a family trio
///

#include "workflow/Steps.hpp"
#include "workflow/UserTools.hpp"
#include "workflow/Util.hpp"

#include <filesystem>
#include <iostream>

int main(int argc, char* argv[]) {
  if (argc != 5) {
    std::cerr << "usage: denovo_scoring <vcf file> <proband sample ID> <father sample ID> <mother sample ID>\n";
    return 1;
  }
  try {
    const std::string input(workflow::absolutePath(argv[1]));
    workflow::checkFile(input, "vcf");
    const std::filesystem::path path(input);
    const std::string           stem(workflow::joinPath(path.parent_path().string(), path.stem().string()));

    const workflow::DeNovoResult result(
        workflow::scoreDeNovo(workflow::readCompressedLines(input), argv[2], argv[3], argv[4]));

    workflow::OutputFile vcf(stem + ".de_novo.vcf");
    for (const std::string& line : result.vcf) vcf.write(line);
    vcf.close();
    workflow::OutputFile stats(stem + ".de_novo.stats.txt");
    stats.write(result.stats);
    stats.close();
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << '\n';
    return 1;
  }
  return 0;
}
