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

#pragma once

#include "testConfig.h"
#include "workflow/Util.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

/// root of the test cases
inline std::string testDataDir() {
  const char* dir(std::getenv("MANTA_WORKFLOW_TEST_DATA"));
  return (dir != nullptr) ? dir : TEST_DATA_PATH;
}

/// subdirectories of a test data directory, sorted
inline std::vector<std::string> testCaseDirs(const std::string& name) {
  std::vector<std::string> result;
  for (const auto& entry : std::filesystem::directory_iterator(workflow::joinPath(testDataDir(), name))) {
    if (entry.is_directory()) result.push_back(entry.path().string());
  }
  std::sort(result.begin(), result.end());
  return result;
}

/// a directory for files written by a test, removed afterwards
struct TemporaryDir {
  TemporaryDir() {
    std::string pattern((std::filesystem::temp_directory_path() / "manta_test_XXXXXX").string());
    if (mkdtemp(&pattern[0]) == nullptr) throw std::runtime_error("Can't create temporary directory");
    path = pattern;
  }
  ~TemporaryDir() {
    std::error_code error;
    std::filesystem::remove_all(path, error);
  }
  std::string path;
};
