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
/// \brief The SV discovery workflow: which programs run, with which arguments and order
///

#pragma once

#include "workflow/Config.hpp"
#include "workflow/Regions.hpp"
#include "workflow/TaskGraph.hpp"

#include <string>

namespace workflow {

/// locations of the programs run by the workflow
struct Programs {
  std::string manta;       ///< the workflow program itself, which runs the internal steps
  std::string libexecDir;  ///< directory of the C++ calling programs
  std::string samtools;    ///< only needed to sort evidence BAMs

  std::string get(const std::string& name) const { return libexecDir + "/" + name; }
};

/// first argument of the manta program which selects an internal step
static const char INTERNAL_STEP_COMMAND[] = "__step";

/// directories of a run
struct RunDirs {
  explicit RunDirs(const std::string& runDir);

  std::string run;
  std::string work;
  std::string results;
  std::string stats;
  std::string variants;
  std::string evidence;

  /// create all output directories
  void create() const;
};

/// check the reference and determine the target regions
CallRegions prepareCallRegions(const Settings& settings, const ReferenceChroms& reference);

/// Build the tasks of an analysis.
///
/// \param settings validated settings
/// \param cores number of cores given to candidate generation
TaskGraph buildMantaWorkflow(
    const Settings& settings, const Programs& programs, unsigned cores);

/// tasks which --rescore runs again, together with everything depending on them
static const char RESCORE_FIRST_TASK[] = "makeHyGenDir";

}  // namespace workflow
