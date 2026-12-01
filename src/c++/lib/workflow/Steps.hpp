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
/// \brief Workflow steps implemented by the manta program itself
///

#pragma once

#include <string>
#include <vector>

namespace workflow {

/// Run one step. The first argument is the step name. Throws on failure.
void runStep(const std::vector<std::string>& arguments);

/// read all lines of a gzip, bgzip or plain text file, keeping newline characters
std::vector<std::string> readCompressedLines(const std::string& path);

void writeBgzfLines(const std::string& path, const std::vector<std::string>& lines);

/// run a program without a shell and wait for it, throws unless it exits successfully
void runProgram(const std::vector<std::string>& command);

}  // namespace workflow
