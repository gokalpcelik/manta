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

#include "workflow/Util.hpp"

#include <filesystem>

namespace fs = std::filesystem;

namespace workflow {

std::string absolutePath(const std::string& path) {
  std::string result(fs::absolute(fs::path(path.empty() ? "." : path)).lexically_normal().string());
  while ((result.size() > 1) && (result.back() == '/')) result.pop_back();
  return result;
}

std::string joinPath(const std::string& dir, const std::string& name) {
  if (dir.empty() || (!name.empty() && name[0] == '/')) return name;
  if (dir.back() == '/') return dir + name;
  return dir + "/" + name;
}

std::string baseName(const std::string& path) {
  const size_t pos(path.rfind('/'));
  return (pos == std::string::npos) ? path : path.substr(pos + 1);
}

bool isFile(const std::string& path) {
  std::error_code error;
  return fs::is_regular_file(path, error);
}

bool isDirectory(const std::string& path) {
  std::error_code error;
  return fs::is_directory(path, error);
}

bool pathExists(const std::string& path) {
  std::error_code error;
  return fs::exists(path, error);
}

void ensureDir(const std::string& path) {
  if (pathExists(path)) {
    if (!isDirectory(path)) throw std::runtime_error("Can't create directory: " + path);
    return;
  }
  std::error_code error;
  fs::create_directories(path, error);
  if (error) throw std::runtime_error("Can't create directory: " + path + ": " + error.message());
}

void checkFile(const std::string& path, const std::string& label) {
  if (isFile(path)) return;
  throw std::runtime_error("Can't find " + label + " file '" + path + "'");
}

bool endsWith(const std::string& str, const std::string& suffix) {
  return (str.size() >= suffix.size()) &&
         (str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0);
}

LineReader::LineReader(const std::string& path) : _path(path), _stream(path, std::ios::binary) {
  if (!_stream) throw std::runtime_error("Can't open input file: " + path);
}

bool LineReader::next(std::string& line) {
  if (!std::getline(_stream, line)) {
    if (_stream.bad()) throw std::runtime_error("Failed while reading file: " + _path);
    return false;
  }
  if (!_stream.eof()) line += '\n';
  return true;
}

std::vector<std::string> readLines(const std::string& path) {
  LineReader               reader(path);
  std::vector<std::string> lines;
  std::string              line;
  while (reader.next(line)) lines.push_back(line);
  return lines;
}

OutputFile::OutputFile(const std::string& path)
  : _path(path), _stream(path, std::ios::binary | std::ios::trunc) {
  if (!_stream) throw std::runtime_error("Can't open output file: " + path);
}

void OutputFile::write(const std::string& data) {
  _stream << data;
  if (!_stream) throw std::runtime_error("Failed to write file: " + _path);
}

void OutputFile::close() {
  _stream.close();
  if (!_stream) throw std::runtime_error("Failed to write file: " + _path);
}

}  // namespace workflow
