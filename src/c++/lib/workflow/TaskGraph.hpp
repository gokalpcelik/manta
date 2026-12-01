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
/// \brief Tasks of a workflow and their dependencies
///

#pragma once

#include <string>
#include <vector>

namespace workflow {

/// memory reserved by a task which does not request a specific amount
static const long DEFAULT_TASK_MEM_MB(2048);

struct Task {
  std::string label;

  /// program and arguments, run without a shell
  std::vector<std::string> command;

  /// if the command is empty, these lines are written to listFile instead
  std::string              listFile;
  std::vector<std::string> listItems;

  /// labels of the tasks which must complete first
  std::vector<std::string> dependencies;

  unsigned cores = 1;
  long     memMb = DEFAULT_TASK_MEM_MB;

  bool isListTask() const { return command.empty(); }
};

/// tasks in an order where every task follows its dependencies
typedef std::vector<Task> TaskGraph;

}  // namespace workflow
