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
/// \brief Runs a task graph on the local machine within core and memory limits
///
/// Failed tasks are retried, completed tasks are recorded so that an interrupted
/// analysis can be resumed.

#pragma once

#include "workflow/TaskGraph.hpp"

#include <limits>
#include <set>
#include <string>
#include <vector>

namespace workflow {

static const long     UNLIMITED_MEM_MB(std::numeric_limits<long>::max());
static const unsigned TASK_RETRY_COUNT(2);
static const unsigned TASK_RETRY_DELAY_SECONDS(90);

struct EngineOptions {
  std::string runDir;
  /// directory for logs and task state
  std::string dataDir;

  unsigned cores = 1;
  long     memMb = UNLIMITED_MEM_MB;

  bool isDryRun = false;
  bool isQuiet  = false;
  /// keep the record of completed tasks from an earlier execution
  bool isContinue = false;
  /// when continuing, run these tasks and everything depending on them again
  std::set<std::string> resetTasks;

  std::vector<std::string> mailTo;
  std::string              successMessage;

  unsigned retryDelaySeconds = TASK_RETRY_DELAY_SECONDS;
};

/// throws if any task needs more than the available cores or memory
void checkTaskResources(const TaskGraph& tasks, const EngineOptions& options);

/// Run all tasks. While running, <runDir>/workflow.exitcode.txt does not exist, it is
/// written when the workflow ends.
///
/// \return 0 if every task completed, otherwise 1
int runTaskGraph(const TaskGraph& tasks, const EngineOptions& options);

}  // namespace workflow
