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
/// \brief Small utilities shared by the workflow code
///

#pragma once

#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace workflow {

/// a problem with the command line or settings, reported with usage information
struct UsageError : public std::runtime_error {
  using std::runtime_error::runtime_error;
};

/// inconsistent reference and alignment file chromosomes
struct ChromError : public std::runtime_error {
  using std::runtime_error::runtime_error;
};

/// absolute path with "." and ".." removed, symbolic links are not resolved
std::string absolutePath(const std::string& path);

std::string joinPath(const std::string& dir, const std::string& name);

std::string baseName(const std::string& path);

bool isFile(const std::string& path);

bool isDirectory(const std::string& path);

bool pathExists(const std::string& path);

/// create a directory and any missing parents, throws if something else is in the way
void ensureDir(const std::string& path);

void checkFile(const std::string& path, const std::string& label);

bool endsWith(const std::string& str, const std::string& suffix);

/// Reads a file line by line, keeping each line's newline character (when it has one)
class LineReader {
public:
  explicit LineReader(const std::string& path);

  /// \return false at the end of the file
  bool next(std::string& line);

private:
  std::string   _path;
  std::ifstream _stream;
};

/// all lines of a file, each keeping its newline character
std::vector<std::string> readLines(const std::string& path);

/// Output file which reports every write failure
class OutputFile {
public:
  explicit OutputFile(const std::string& path);

  void write(const std::string& data);

  /// must be called to detect errors when data is flushed
  void close();

private:
  std::string   _path;
  std::ofstream _stream;
};

}  // namespace workflow
