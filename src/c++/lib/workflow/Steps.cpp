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

#include "workflow/Steps.hpp"

#include "workflow/Py2Compat.hpp"
#include "workflow/UserTools.hpp"
#include "workflow/Util.hpp"
#include "workflow/VcfProcessing.hpp"

#include "htslib/bgzf.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"

#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>

namespace fs = std::filesystem;

namespace workflow {

namespace {

struct BgzfDeleter {
  void operator()(BGZF* file) const { bgzf_close(file); }
};

typedef std::unique_ptr<BGZF, BgzfDeleter> BgzfPtr;

/// compressed output written line by line
class BgzfWriter {
public:
  explicit BgzfWriter(const std::string& path) : _path(path), _file(bgzf_open(path.c_str(), "w")) {
    if (!_file) throw std::runtime_error("Can't open output file: " + path);
  }

  void write(const std::string& data) {
    if (bgzf_write(_file.get(), data.data(), data.size()) != static_cast<ssize_t>(data.size())) {
      throw std::runtime_error("Failed to write file: " + _path);
    }
  }

  void close() {
    if (bgzf_close(_file.release()) != 0) throw std::runtime_error("Failed to write file: " + _path);
  }

private:
  std::string _path;
  BgzfPtr     _file;
};

void writeLines(const std::string& path, const std::vector<std::string>& lines) {
  OutputFile out(path);
  for (const std::string& line : lines) out.write(line);
  out.close();
}

void renameFile(const std::string& from, const std::string& to) {
  if (std::rename(from.c_str(), to.c_str()) != 0) {
    throw std::runtime_error("Can't rename file '" + from + "' to '" + to + "'");
  }
}

/// paths listed in a file, one per line
std::vector<std::string> readList(const std::string& path) {
  std::vector<std::string> result;
  for (const std::string& line : readLines(path)) result.push_back(pyStrip(line));
  return result;
}

typedef std::vector<std::string> Arguments;

void requireCount(const Arguments& arguments, const size_t count) {
  if (arguments.size() < count) {
    throw std::runtime_error("Missing arguments for workflow step: " + arguments.at(0));
  }
}

void removeDirectory(const std::string& path) {
  std::error_code error;
  fs::remove_all(path, error);
  if (error) throw std::runtime_error("Can't remove directory: " + path + ": " + error.message());
}

void concatenate(const std::string& outputPath, const std::string& listPath) {
  const std::vector<std::string> inputs(readList(listPath));
  for (const std::string& input : inputs) checkFile(input, "input");
  OutputFile out(outputPath);
  for (const std::string& input : inputs) {
    for (const std::string& line : readLines(input)) out.write(line);
  }
  out.close();
}

void fixVcfHeader(const std::string& path, const std::string& cmdline) {
  const std::string tmpPath(path + ".reheader.tmp");
  writeLines(tmpPath, replaceCmdline(readLines(path), cmdline));
  renameFile(tmpPath, path);
}

void sortVcfStep(const Arguments& arguments) {
  const std::string listPath(arguments[1]);
  const std::string outputPath(arguments[2]);
  bool              isPrintAll(false);
  std::string       ploidyTmpPath;
  std::string       inversionFasta;
  for (size_t index(3); index < arguments.size(); ++index) {
    if (arguments[index] == "--all") {
      isPrintAll = true;
    } else if (arguments[index] == "--ploidy-filter" && index + 1 < arguments.size()) {
      ploidyTmpPath = arguments[++index];
    } else if (arguments[index] == "--convert-inversions" && index + 1 < arguments.size()) {
      inversionFasta = arguments[++index];
    } else {
      throw std::runtime_error("Unknown sort-vcf argument: " + arguments[index]);
    }
  }

  std::vector<VcfLines> inputs;
  for (const std::string& input : readList(listPath)) {
    checkFile(input, "input vcf");
    inputs.push_back(readLines(input));
  }
  VcfLines records(sortVcf(inputs, isPrintAll));
  if (!ploidyTmpPath.empty()) {
    writeLines(ploidyTmpPath, records);
    records = ploidyFilter(records, std::cerr);
  }
  if (!inversionFasta.empty()) {
    std::ostringstream converted;
    convertInversions(records, makeFastaFetcher(inversionFasta), converted);
    records = {converted.str()};
  }
  writeBgzfLines(outputPath, records);
  if (!ploidyTmpPath.empty()) std::remove(ploidyTmpPath.c_str());
}

void extractSmallIndels(const std::string& inputPath, const long maxSize, const std::string& outputPath) {
  if (maxSize < 1) throw std::runtime_error("Invalid maximum indel size");
  std::vector<std::string> output;
  for (const std::string& line : readCompressedLines(inputPath)) {
    if ((!line.empty() && line[0] == '#') || isSmallIndelRecord(line, maxSize)) output.push_back(line);
  }
  writeBgzfLines(outputPath, output);
}

void indexVcf(const std::string& path) {
  if (tbx_index_build(path.c_str(), 0, &tbx_conf_vcf) != 0) {
    throw std::runtime_error("Failed to build the tabix index of: " + path);
  }
}

/// sum the chromosome depths of all samples
void mergeChromDepth(const std::string& outputPath, const std::vector<std::string>& inputPaths) {
  // The original script wrote chromosomes in python dictionary order
  Py2StringSet                  totalOrder;
  std::map<std::string, double> total;
  for (size_t index(0); index < inputPaths.size(); ++index) {
    const std::string& path(inputPaths[index]);
    checkFile(path, "input depth");

    Py2StringSet                  order;
    std::map<std::string, double> depth;
    for (const std::string& line : readLines(path)) {
      const std::vector<std::string> words(pySplit(pyStrip(line), '\t'));
      if (words.size() < 2 || !order.insert(words[0])) {
        throw std::runtime_error("Unexpected format or repeated chromosome in depth file: " + path);
      }
      depth[words[0]] = pyFloat(words[1]);
    }
    if (index != 0 && depth.size() != total.size()) {
      throw std::runtime_error("Depth files list different chromosomes: " + path);
    }
    for (const std::string& chrom : order.keys()) {
      if (index == 0) {
        totalOrder.insert(chrom);
        total[chrom] = depth[chrom];
      } else {
        const auto iter(total.find(chrom));
        if (iter == total.end()) throw std::runtime_error("Depth files list different chromosomes: " + path);
        iter->second += depth[chrom];
      }
    }
  }

  OutputFile out(outputPath);
  for (const std::string& chrom : totalOrder.keys()) {
    char value[400];
    std::snprintf(value, sizeof(value), "%.3f", total[chrom]);
    out.write(chrom + '\t' + value + '\n');
  }
  out.close();
}

/// merge edge runtime logs, longest edges first
void sortEdgeLogs(const std::string& listPath, const std::string& outputPath) {
  std::vector<std::pair<double, std::string>> entries;
  for (const std::string& input : readList(listPath)) {
    checkFile(input, "input log");
    for (const std::string& line : readLines(input)) {
      const std::vector<std::string> words(pySplit(line, '\t'));
      if (words.size() < 2) throw std::runtime_error("Unexpected format in log file: " + input);
      entries.emplace_back(pyFloat(words[1]), line);
    }
  }
  std::sort(entries.rbegin(), entries.rend());
  OutputFile out(outputPath);
  for (const auto& entry : entries) out.write(entry.second);
  out.close();
}

void sortEvidenceBam(const std::string& samtools, const std::string& input, const std::string& output) {
  // candidate generation may not have written a file for this sample
  if (!isFile(input)) return;
  runProgram({samtools, "sort", input, "-o", output});
}

void mergeEvidenceBams(
    const std::string& samtools,
    const std::string& dir,
    const std::string& sampleIndex,
    const std::string& output,
    const std::string& listPath) {
  static const std::string prefix("evidence_");
  const std::string        suffix(".bam_" + sampleIndex + ".sorted.bam");

  std::vector<std::string> inputs;
  for (const fs::directory_entry& entry : fs::directory_iterator(dir)) {
    const std::string name(entry.path().filename().string());
    if (name.size() >= prefix.size() + suffix.size() && name.compare(0, prefix.size(), prefix) == 0 &&
        endsWith(name, suffix)) {
      inputs.push_back(joinPath(dir, name));
    }
  }
  std::sort(inputs.begin(), inputs.end());

  OutputFile list(listPath);
  for (const std::string& input : inputs) list.write(input + '\n');
  list.close();

  if (inputs.size() > 1) {
    runProgram({samtools, "merge", "-c", "-p", "-b", listPath, output});
  } else if (inputs.size() == 1) {
    fs::copy_file(inputs.front(), output, fs::copy_options::overwrite_existing);
  }
}

void indexBam(const std::string& path) {
  if (sam_index_build(path.c_str(), 0) < 0) {
    throw std::runtime_error("Failed to index alignment file: " + path);
  }
}

}  // namespace

std::vector<std::string> readCompressedLines(const std::string& path) {
  const BgzfPtr file(bgzf_open(path.c_str(), "r"));
  if (!file) throw std::runtime_error("Can't open input file: " + path);

  std::vector<std::string> lines;
  std::string              line;
  std::vector<char>        buffer(1 << 16);
  while (true) {
    const ssize_t count(bgzf_read(file.get(), buffer.data(), buffer.size()));
    if (count < 0) throw std::runtime_error("Failed while reading file: " + path);
    if (count == 0) break;
    const char*       begin(buffer.data());
    const char* const end(begin + count);
    while (begin != end) {
      const char* const newline(std::find(begin, end, '\n'));
      if (newline == end) {
        line.append(begin, end);
        break;
      }
      line.append(begin, newline + 1);
      lines.push_back(line);
      line.clear();
      begin = newline + 1;
    }
  }
  if (!line.empty()) lines.push_back(line);
  return lines;
}

void writeBgzfLines(const std::string& path, const std::vector<std::string>& lines) {
  BgzfWriter out(path);
  for (const std::string& line : lines) out.write(line);
  out.close();
}

void runProgram(const std::vector<std::string>& command) {
  std::vector<char*> argv;
  for (const std::string& word : command) argv.push_back(const_cast<char*>(word.c_str()));
  argv.push_back(nullptr);

  const pid_t pid(fork());
  if (pid < 0) throw std::runtime_error("Can't create process for: " + command.at(0));
  if (pid == 0) {
    execvp(argv[0], argv.data());
    std::perror(argv[0]);
    _exit(127);
  }
  int status(0);
  while (waitpid(pid, &status, 0) < 0) {
    if (errno != EINTR) throw std::runtime_error("Lost process of: " + command.at(0));
  }
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    throw std::runtime_error("Program failed: " + command.at(0) + " " + (command.size() > 1 ? command[1] : ""));
  }
}

void runStep(const std::vector<std::string>& a) {
  if (a.empty()) throw std::runtime_error("No workflow step specified");
  const std::string& name(a[0]);
  if (name == "mkdir") {
    requireCount(a, 2);
    ensureDir(a[1]);
  } else if (name == "rmdir") {
    requireCount(a, 2);
    removeDirectory(a[1]);
  } else if (name == "cat") {
    requireCount(a, 3);
    concatenate(a[1], a[2]);
  } else if (name == "fix-vcf-header") {
    requireCount(a, 3);
    fixVcfHeader(a[1], a[2]);
  } else if (name == "sort-vcf") {
    requireCount(a, 3);
    sortVcfStep(a);
  } else if (name == "extract-small-indels") {
    requireCount(a, 4);
    extractSmallIndels(a[1], pyInt(a[2]), a[3]);
  } else if (name == "tabix-vcf") {
    requireCount(a, 2);
    indexVcf(a[1]);
  } else if (name == "merge-chrom-depth") {
    requireCount(a, 3);
    mergeChromDepth(a[1], Arguments(a.begin() + 2, a.end()));
  } else if (name == "sort-edge-logs") {
    requireCount(a, 3);
    sortEdgeLogs(a[1], a[2]);
  } else if (name == "sort-evidence-bam") {
    requireCount(a, 4);
    sortEvidenceBam(a[1], a[2], a[3]);
  } else if (name == "merge-evidence-bam") {
    requireCount(a, 6);
    mergeEvidenceBams(a[1], a[2], a[3], a[4], a[5]);
  } else if (name == "index-bam") {
    requireCount(a, 2);
    indexBam(a[1]);
  } else {
    throw std::runtime_error("Unknown workflow step: " + name);
  }
}

}  // namespace workflow
