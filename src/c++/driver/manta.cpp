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
/// \brief The manta command: configure and run an analysis
///

#include "common/config.h"
#include "workflow/Config.hpp"
#include "workflow/Engine.hpp"
#include "workflow/Hardware.hpp"
#include "workflow/Mail.hpp"
#include "workflow/MantaWorkflow.hpp"
#include "workflow/Py2Compat.hpp"
#include "workflow/Steps.hpp"
#include "workflow/Util.hpp"

#include <unistd.h>

#include <climits>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>

using namespace workflow;

namespace {

static const char CONFIG_FILE_NAME[] = "manta.config.ini";

/// requests above this many cores are treated as this many
static const long MAX_CORE_COUNT(1000000);

struct Installation {
  Programs    programs;
  std::string iniPath;
};

/// locate the programs and data installed next to this executable
Installation findInstallation() {
  const std::string self(std::filesystem::read_symlink("/proc/self/exe").string());
  const std::string prefix(std::filesystem::path(self).parent_path().parent_path().string());

  Installation installation;
  installation.programs.manta      = self;
  installation.programs.libexecDir = joinPath(prefix, "libexec");
  installation.iniPath             = joinPath(prefix, "share/manta/manta.ini");

  // use samtools from the installation if present, otherwise from the PATH
  const std::string samtools(joinPath(installation.programs.libexecDir, "samtools"));
  installation.programs.samtools = isFile(samtools) ? samtools : "samtools";
  return installation;
}

void checkPrograms(const Programs& programs) {
  for (const char* name :
       {"GetAlignmentStats", "MergeAlignmentStats", "GetChromDepth", "EstimateSVLoci", "MergeSVLoci",
        "CheckSVLoci", "GenerateSVCandidates", "SummarizeSVLoci", "SummarizeAlignmentStats"}) {
    const std::string path(programs.get(name));
    if (access(path.c_str(), X_OK) != 0) {
      throw std::runtime_error("Incomplete installation, can't find program: " + path);
    }
  }
}

bool isOnPath(const std::string& program) {
  if (program.find('/') != std::string::npos) return access(program.c_str(), X_OK) == 0;
  const char* path(std::getenv("PATH"));
  for (const std::string& dir : pySplit(path ? path : "", ':')) {
    if (!dir.empty() && access(joinPath(dir, program).c_str(), X_OK) == 0) return true;
  }
  return false;
}

/// \return the value of a positive integer option, or 0 for "unlimited"
long parseLimit(const std::string& name, const std::string& value) {
  if (value == "unlimited") return 0;
  long result(0);
  try {
    result = pyInt(value);
  } catch (const std::exception&) {
  }
  if (result <= 0) throw UsageError(name + " must be 'unlimited' or an integer greater than 0");
  return result;
}

struct RunRequest {
  unsigned      threads = 1;  ///< threads used by candidate generation
  EngineOptions engine;
};

RunRequest parseRunOptions(const CommandLine& commandLine) {
  const auto value = [&commandLine](const char* key) {
    const auto iter(commandLine.values.find(key));
    return (iter == commandLine.values.end()) ? std::string() : iter->second;
  };

  if (commandLine.has("mode") && value("mode") != "local") {
    throw UsageError("Invalid mode. Available modes are: local");
  }

  RunRequest request;
  long       cores(commandLine.has("jobs") ? parseLimit("jobs", value("jobs"))
                                           : static_cast<long>(getNodeCoreCount()));
  if (cores == 0) {
    request.threads      = getNodeCoreCount();
    request.engine.cores = std::numeric_limits<unsigned>::max();
  } else {
    cores                = std::min(cores, MAX_CORE_COUNT);
    request.threads      = static_cast<unsigned>(cores);
    request.engine.cores = static_cast<unsigned>(cores);
  }

  if (commandLine.has("memGb")) {
    const long memGb(parseLimit("memGb", value("memGb")));
    request.engine.memMb = (memGb == 0 || memGb > LONG_MAX / 1024) ? UNLIMITED_MEM_MB : memGb * 1024;
  } else {
    request.engine.memMb = getNodeMemMb();
  }

  request.engine.isDryRun = commandLine.has("isDryRun");
  request.engine.isQuiet  = commandLine.has("isQuiet");
  const auto mail(commandLine.lists.find("mailTo"));
  if (mail != commandLine.lists.end()) {
    for (const std::string& address : mail->second) {
      if (!isValidMailAddress(address)) throw UsageError("Invalid email address: '" + address + "'");
    }
    request.engine.mailTo = mail->second;
  }
  // used by tests to avoid waiting between retries
  const char* retryDelay(std::getenv("MANTA_TASK_RETRY_DELAY_SECONDS"));
  if (retryDelay != nullptr) {
    request.engine.retryDelaySeconds = static_cast<unsigned>(std::max(0l, pyInt(retryDelay)));
  }
  request.engine.successMessage =
      std::string("Manta workflow successfully completed.\n\n\tworkflow version: ") + WORKFLOW_VERSION + "\n";
  return request;
}

const OptionSpec& getSpec(const std::string& key) {
  for (const OptionSpec& spec : getOptionSpecs()) {
    if (spec.key == key) return spec;
  }
  throw std::logic_error("Unknown option key: " + key);
}

/// settings of an earlier analysis, with the changes which --rescore permits
Settings loadSavedSettings(const CommandLine& commandLine, const bool isRescore) {
  const auto runDir(commandLine.values.find("runDir"));
  if (runDir == commandLine.values.end()) {
    throw UsageError("--runDir is required with --resume and --rescore");
  }
  const std::string configPath(joinPath(absolutePath(runDir->second), CONFIG_FILE_NAME));
  if (!isFile(configPath)) {
    throw UsageError("Can't find the settings of an earlier analysis: '" + configPath + "'");
  }
  Settings settings(Settings::load(configPath));
  // the run directory may have been moved
  settings.set("runDir", absolutePath(runDir->second));

  const auto reject = [isRescore](const OptionSpec& spec) {
    throw UsageError(
        spec.names.back() + " can't be changed with " + (isRescore ? "--rescore" : "--resume") +
        ", the saved settings are used");
  };
  for (const auto& value : commandLine.values) {
    const OptionSpec& spec(getSpec(value.first));
    if (spec.group == OptionGroup::RUN || value.first == "runDir") continue;
    if (!isRescore || !spec.isRescoreSetting) reject(spec);
    settings.set(value.first, value.second);
  }
  for (const auto& list : commandLine.lists) {
    const OptionSpec& spec(getSpec(list.first));
    if (spec.group != OptionGroup::RUN) reject(spec);
  }
  return settings;
}

int runManta(const std::vector<std::string>& arguments, const std::string& commandText) {
  const CommandLine commandLine(parseCommandLine(arguments));

  if (commandLine.has("help")) {
    std::cout << getHelpText(commandLine.has("isAllHelp"));
    return 0;
  }
  if (commandLine.has("version")) {
    std::cout << WORKFLOW_VERSION << '\n';
    return 0;
  }
  if (commandLine.has("isAllHelp")) {
    std::cout << getHelpText(true);
    return 2;
  }
  if (!commandLine.extraArguments.empty()) {
    std::string message(std::to_string(commandLine.extraArguments.size()) + " unrecognized argument" +
                        (commandLine.extraArguments.size() > 1 ? "s" : "") + ":");
    for (const std::string& argument : commandLine.extraArguments) message += "\n'" + argument + "'";
    throw UsageError(message);
  }

  const bool isRescore(commandLine.has("isRescore"));
  const bool isResume(commandLine.has("isResume"));
  if (isRescore && isResume) throw UsageError("--resume and --rescore can't be used together");
  const bool isContinue(isRescore || isResume);

  RunRequest         request(parseRunOptions(commandLine));
  const Installation installation(findInstallation());
  checkPrograms(installation.programs);

  Settings settings;
  if (isContinue) {
    settings = loadSavedSettings(commandLine, isRescore);
  } else {
    settings = buildSettings(commandLine, installation.iniPath);
    validateSettings(settings);
    settings.set("configCommandLine", commandText);
  }

  const RunDirs     dirs(settings.require("runDir"));
  const std::string configPath(joinPath(dirs.run, CONFIG_FILE_NAME));
  if (!isContinue && pathExists(configPath)) {
    throw UsageError("Run directory already contains an analysis ('" + configPath +
                     "'). Use --resume to continue it, or choose another --runDir.");
  }
  checkFile(settings.require("referenceFasta"), "reference fasta");
  checkFile(settings.require("referenceFasta") + ".fai", "reference fasta index");
  if (settings.getBool("isGenerateSupportBam") && !isOnPath(installation.programs.samtools)) {
    throw std::runtime_error("samtools is required to generate evidence BAM files but was not found");
  }

  const TaskGraph tasks(buildMantaWorkflow(settings, installation.programs, request.threads));

  request.engine.runDir     = dirs.run;
  request.engine.dataDir    = joinPath(dirs.work, "workflow.data");
  request.engine.isContinue = isContinue;
  if (isRescore) request.engine.resetTasks.insert(RESCORE_FIRST_TASK);
  checkTaskResources(tasks, request.engine);

  if (!request.engine.isDryRun) {
    dirs.create();
    settings.save(configPath);
    // child processes must behave the same in every locale
    setenv("LC_ALL", "C", 1);
  }
  return runTaskGraph(tasks, request.engine);
}

std::string joinArguments(int argc, char* argv[]) {
  std::string result;
  for (int index(0); index < argc; ++index) {
    if (index) result += ' ';
    result += argv[index];
  }
  // a VCF header line can't contain line breaks
  for (char& c : result) {
    if (c == '\n' || c == '\r') c = ' ';
  }
  return result;
}

}  // namespace

int main(int argc, char* argv[]) {
  const std::vector<std::string> arguments(argv + std::min(argc, 1), argv + argc);

  if (!arguments.empty() && arguments[0] == INTERNAL_STEP_COMMAND) {
    try {
      runStep(std::vector<std::string>(arguments.begin() + 1, arguments.end()));
    } catch (const std::exception& e) {
      std::cerr << "ERROR: " << e.what() << '\n';
      return 1;
    }
    return 0;
  }

  if (arguments.empty()) {
    std::cout << getHelpText(false);
    return 2;
  }
  try {
    return runManta(arguments, joinArguments(argc, argv));
  } catch (const UsageError& e) {
    std::cerr << "Usage: manta [options]\nRun 'manta --help' for the list of options.\n\n"
              << "manta: error: " << e.what() << '\n';
    return 2;
  } catch (const ChromError& e) {
    std::cerr << "\nCONFIGURATION ERROR:\n" << e.what() << "\n\n";
    return 1;
  } catch (const std::exception& e) {
    std::cerr << "manta: error: " << e.what() << '\n';
    return 1;
  }
}
