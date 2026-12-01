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

#include "workflow/Config.hpp"

#include "workflow/IniFile.hpp"
#include "workflow/Py2Compat.hpp"
#include "workflow/Util.hpp"

#include <algorithm>
#include <cctype>
#include <iostream>
#include <sstream>

namespace workflow {

static const char SECTION[]     = "manta";
static const char LIST_MARKER[] = ".";

const std::vector<OptionSpec>& getOptionSpecs() {
  typedef OptionType  T;
  typedef OptionGroup G;
  static const std::vector<OptionSpec> specs = {
      {{"-h", "--help"}, "help", T::FLAG, G::GENERAL, nullptr, "", "show this help message and exit", false},
      {{"--version"}, "version", T::FLAG, G::GENERAL, nullptr, "", "show the version number and exit", false},
      {{"--allHelp"}, "isAllHelp", T::FLAG, G::GENERAL, nullptr, "", "show all extended options", false},
      {{"--config"}, "userConfigPath", T::VALUE, G::GENERAL, nullptr, "FILE",
       "configuration file overriding the installed one (never required)", false},

      {{"--bam", "--normalBam"}, "normalBamList", T::LIST, G::INPUT, nullptr, "FILE",
       "normal sample BAM or CRAM file; may be given more than once, each file is a different sample", false},
      {{"--tumorBam", "--tumourBam"}, "tumorBamList", T::LIST, G::INPUT, nullptr, "FILE",
       "tumor sample BAM or CRAM file; at most one", false},
      {{"--exome"}, "isExome", T::FLAG, G::INPUT, nullptr, "",
       "settings for exome and targeted input: turn off depth filters", false},
      {{"--rna"}, "isRNA", T::FLAG, G::INPUT, nullptr, "",
       "settings for RNA-Seq input; exactly one alignment file", false},
      {{"--unstrandedRNA"}, "isUnstrandedRNA", T::FLAG, G::INPUT, nullptr, "",
       "RNA-Seq input is unstranded: allow splice junctions on either strand", false},
      {{"--referenceFasta"}, "referenceFasta", T::VALUE, G::INPUT, nullptr, "FILE",
       "samtools-indexed reference fasta file [required]", false},
      {{"--runDir"}, "runDir", T::VALUE, G::INPUT, "MantaWorkflow", "DIR",
       "directory to create for all output; one directory per analysis", false},
      {{"--callRegions"}, "callRegionsBed", T::VALUE, G::INPUT, nullptr, "FILE",
       "bgzip-compressed and tabix-indexed BED file of the regions to call (default: whole genome)", false},

      {{"--minCandidateVariantSize"}, "minCandidateVariantSize", T::INTEGER, G::SETTING, "8", "INT",
       "report candidates for all SVs and indels of at least this size", false},
      {{"--rnaMinCandidateVariantSize"}, "rnaMinCandidateVariantSize", T::INTEGER, G::SETTING, "1000", "INT",
       "replaces minCandidateVariantSize in RNA mode", false},
      {{"--minEdgeObservations"}, "minEdgeObservations", T::INTEGER, G::SETTING, "3", "INT",
       "remove SV graph edges with fewer observations", false},
      {{"--graphNodeMaxEdgeCount"}, "graphNodeMaxEdgeCount", T::INTEGER, G::SETTING, "10", "INT",
       "skip graph edges between two nodes which both have more edges than this", true},
      {{"--minCandidateSpanningCount"}, "minCandidateSpanningCount", T::INTEGER, G::SETTING, "3", "INT",
       "minimum spanning support observations for assembly and scoring", true},
      {{"--minScoredVariantSize"}, "minScoredVariantSize", T::INTEGER, G::SETTING, "50", "INT",
       "minimum size of scored and scored-output variants", true},
      {{"--minDiploidVariantScore"}, "minDiploidVariantScore", T::INTEGER, G::SETTING, "10", "INT",
       "minimum diploid quality to report a variant", true},
      {{"--minPassDiploidVariantScore"}, "minPassDiploidVariantScore", T::INTEGER, G::SETTING, "20", "INT",
       "filter diploid variants below this quality", true},
      {{"--minPassDiploidGTScore"}, "minPassDiploidGTScore", T::INTEGER, G::SETTING, "15", "INT",
       "filter diploid samples below this genotype quality", true},
      {{"--minSomaticScore"}, "minSomaticScore", T::INTEGER, G::SETTING, "10", "INT",
       "minimum somatic quality to report a variant", true},
      {{"--minPassSomaticScore"}, "minPassSomaticScore", T::INTEGER, G::SETTING, "30", "INT",
       "filter somatic variants below this quality", true},
      {{"--enableRemoteReadRetrievalForInsertionsInGermlineCallingModes"},
       "enableRemoteReadRetrievalForInsertionsInGermlineCallingModes", T::VALUE, G::SETTING, "1", "BOOL",
       "retrieve remote mate reads to assemble insertions in germline calling", true},
      {{"--enableRemoteReadRetrievalForInsertionsInCancerCallingModes"},
       "enableRemoteReadRetrievalForInsertionsInCancerCallingModes", T::VALUE, G::SETTING, "0", "BOOL",
       "retrieve remote mate reads to assemble insertions in tumor-normal and tumor-only calling", true},
      {{"--useOverlapPairEvidence"}, "useOverlapPairEvidence", T::VALUE, G::SETTING, "0", "BOOL",
       "use overlapping read pairs as evidence (always on for RNA)", true},
      {{"--enableEvidenceSignalFilter"}, "enableEvidenceSignalFilter", T::VALUE, G::SETTING, "1", "BOOL",
       "filter candidates whose evidence is not significant compared with noise", true},
      {{"--convertInversions"}, "convertInversions", T::VALUE, G::SETTING, "1", "BOOL",
       "report inversions as <INV> records instead of breakend pairs in the diploid, somatic and tumor VCFs",
       true},
      {{"--estimateMemMb"}, "estimateMemMb", T::VALUE, G::SETTING, "1536", "MB",
       "memory reserved for each depth estimation and graph building task", false},
      {{"--mergeMemMb"}, "mergeMemMb", T::VALUE, G::SETTING, "4096", "MB",
       "memory reserved for graph merging, checking and summary tasks", false},

      {{"--defaultAlignStatsFile", "--existingAlignStatsFile"}, "defaultAlignStatsFile", T::VALUE,
       G::EXTENDED, nullptr, "FILE",
       "default alignment statistics, used when direct estimation from a sample fails", false},
      {{"--useExistingChromDepths"}, "useExistingChromDepths", T::FLAG, G::EXTENDED, nullptr, "",
       "use pre-calculated chromosome depths from <runDir>/workspace/chromDepth.txt", false},
      {{"--retainTempFiles"}, "isRetainTempFiles", T::FLAG, G::EXTENDED, nullptr, "",
       "keep all temporary files", false},
      {{"--generateEvidenceBam"}, "isGenerateSupportBam", T::FLAG, G::EXTENDED, nullptr, "",
       "generate a bam of supporting reads for all SVs", false},
      {{"--outputContig"}, "isOutputContig", T::FLAG, G::EXTENDED, nullptr, "",
       "output assembled contig sequences in the VCF files", false},
      {{"--scanSizeMb"}, "scanSizeMb", T::INTEGER, G::EXTENDED, "12", "INT",
       "maximum region size (megabases) scanned by each graph building task", false},
      {{"--region"}, "regionStrList", T::LIST, G::EXTENDED, nullptr, "REGION",
       "limit the analysis to a region, e.g. chr20 or chr2:100-2000; may be repeated and is intersected "
       "with --callRegions", false},
      {{"--callMemMb"}, "callMemMbOverride", T::INTEGER, G::EXTENDED, nullptr, "INT",
       "memory (megabytes) for the graph building, depth and candidate generation tasks", false},

      {{"--resume"}, "isResume", T::FLAG, G::RUN, nullptr, "",
       "continue an interrupted or failed analysis in --runDir", false},
      {{"--rescore"}, "isRescore", T::FLAG, G::RUN, nullptr, "",
       "re-run candidate generation and scoring in --runDir without rebuilding the graph", false},
      {{"-j", "--jobs"}, "jobs", T::VALUE, G::RUN, nullptr, "INT",
       "number of cores, an integer or 'unlimited' (default: all cores of this node)", false},
      {{"-g", "--memGb"}, "memGb", T::VALUE, G::RUN, nullptr, "INT",
       "gigabytes of memory available, an integer or 'unlimited' (default: all memory of this node)", false},
      {{"-d", "--dryRun"}, "isDryRun", T::FLAG, G::RUN, nullptr, "",
       "list the tasks without running them", false},
      {{"--quiet"}, "isQuiet", T::FLAG, G::RUN, nullptr, "",
       "write no log output to stderr (the log file is still written)", false},
      {{"-e", "--mailTo"}, "mailTo", T::LIST, G::RUN, nullptr, "ADDRESS",
       "email job completion status to this address via the local mail server; may be repeated", false},
      {{"-m", "--mode"}, "mode", T::VALUE, G::RUN, nullptr, "MODE",
       "execution mode, only 'local' is available", false},
      {{"--maxTaskRuntime"}, "maxTaskRuntime", T::VALUE, G::RUN, nullptr, "hh:mm:ss",
       "accepted for compatibility and ignored", false},
  };
  return specs;
}

static const OptionSpec* findSpecByKey(const std::string& key) {
  for (const OptionSpec& spec : getOptionSpecs()) {
    if (spec.key == key) return &spec;
  }
  return nullptr;
}

static const OptionSpec& matchOption(const std::string& name) {
  std::vector<const OptionSpec*> prefixMatches;
  std::string                    candidates;
  for (const OptionSpec& spec : getOptionSpecs()) {
    for (const std::string& specName : spec.names) {
      if (specName == name) return spec;
      if ((name.compare(0, 2, "--") == 0) && (name.size() > 2) && (specName.compare(0, name.size(), name) == 0)) {
        if (prefixMatches.empty() || prefixMatches.back() != &spec) prefixMatches.push_back(&spec);
        candidates += (candidates.empty() ? "" : ", ") + specName;
      }
    }
  }
  if (prefixMatches.size() == 1) return *prefixMatches.front();
  if (prefixMatches.empty()) throw UsageError("no such option: " + name);
  throw UsageError("ambiguous option: " + name + " (" + candidates + "?)");
}

CommandLine parseCommandLine(const std::vector<std::string>& arguments) {
  CommandLine result;
  bool        isOptionsEnded(false);
  for (size_t index(0); index < arguments.size(); ++index) {
    const std::string& argument(arguments[index]);
    if (isOptionsEnded || argument.size() < 2 || argument[0] != '-') {
      result.extraArguments.push_back(argument);
      continue;
    }
    if (argument == "--") {
      isOptionsEnded = true;
      continue;
    }

    std::string name(argument);
    std::string value;
    bool        hasValue(false);
    if (argument.compare(0, 2, "--") == 0) {
      const size_t equals(argument.find('='));
      if (equals != std::string::npos) {
        name     = argument.substr(0, equals);
        value    = argument.substr(equals + 1);
        hasValue = true;
      }
    } else if (argument.size() > 2) {
      // short option with attached value, e.g. "-j8"
      name     = argument.substr(0, 2);
      value    = argument.substr(2);
      hasValue = true;
    }

    const OptionSpec& spec(matchOption(name));
    if (spec.type == OptionType::FLAG) {
      if (hasValue) throw UsageError(name + " option does not take a value");
      result.values[spec.key] = "1";
      continue;
    }
    if (!hasValue) {
      if (index + 1 >= arguments.size()) throw UsageError(name + " option requires an argument");
      value = arguments[++index];
    }
    if (spec.type == OptionType::LIST) {
      result.lists[spec.key].push_back(value);
    } else {
      if (spec.type == OptionType::INTEGER) {
        try {
          pyInt(value);
        } catch (const std::exception&) {
          throw UsageError("option " + name + ": invalid integer value: '" + value + "'");
        }
      }
      result.values[spec.key] = value;
    }
  }
  return result;
}

static void writeWrapped(std::ostream& os, const std::string& text, const size_t indent, size_t column) {
  static const size_t width(88);
  std::istringstream  words(text);
  std::string         word;
  bool                isLineStart(true);
  while (words >> word) {
    if (!isLineStart && column + 1 + word.size() > width) {
      os << '\n' << std::string(indent, ' ');
      column      = indent;
      isLineStart = true;
    }
    if (!isLineStart) {
      os << ' ';
      column++;
    }
    os << word;
    column += word.size();
    isLineStart = false;
  }
  os << '\n';
}

std::string getHelpText(const bool isAllHelp) {
  static const std::pair<OptionGroup, const char*> groups[] = {
      {OptionGroup::GENERAL, "Options"},
      {OptionGroup::INPUT, "Inputs"},
      {OptionGroup::SETTING, "Calling settings (every setting may also be given in a configuration file)"},
      {OptionGroup::EXTENDED, "Extended options"},
      {OptionGroup::RUN, "Execution"}};

  std::ostringstream os;
  os << "Usage: manta [options]\n"
        "       manta --resume  --runDir DIR [-j N] [-g GB]\n"
        "       manta --rescore --runDir DIR [-j N] [-g GB] [calling settings]\n\n"
        "Call structural variants and indels from BAM or CRAM files. At least one sample\n"
        "alignment file and a reference are required.\n";
  for (const auto& group : groups) {
    if (group.first == OptionGroup::EXTENDED && !isAllHelp) continue;
    os << '\n' << group.second << ":\n";
    for (const OptionSpec& spec : getOptionSpecs()) {
      if (spec.group != group.first) continue;
      std::string left("  ");
      for (size_t index(0); index < spec.names.size(); ++index) {
        if (index) left += ", ";
        left += spec.names[index];
        if (spec.type != OptionType::FLAG) left += " " + spec.metavar;
      }
      std::string help(spec.help);
      if (spec.defaultValue != nullptr) help += std::string(" (default: ") + spec.defaultValue + ")";
      static const size_t indent(28);
      os << left;
      if (left.size() + 1 >= indent) {
        os << '\n' << std::string(indent, ' ');
      } else {
        os << std::string(indent - left.size(), ' ');
      }
      writeWrapped(os, help, indent, indent);
    }
  }
  if (!isAllHelp) os << "\nUse --allHelp to list extended options.\n";
  return os.str();
}

std::string Settings::get(const std::string& key) const {
  const auto iter(_values.find(key));
  return (iter == _values.end()) ? std::string() : iter->second;
}

const std::string& Settings::require(const std::string& key) const {
  const auto iter(_values.find(key));
  if (iter == _values.end() || iter->second.empty()) {
    throw UsageError("No value specified for setting '" + key + "'");
  }
  return iter->second;
}

bool Settings::getBool(const std::string& key) const {
  std::string value(get(key));
  std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) { return std::tolower(c); });
  for (const char* falseValue : {"", "0", "false", "f", "no", "n", "off"}) {
    if (value == falseValue) return false;
  }
  return true;
}

long Settings::getInt(const std::string& key) const {
  try {
    return pyInt(require(key));
  } catch (const UsageError&) {
    throw;
  } catch (const std::exception&) {
    throw UsageError("Setting '" + key + "' is not an integer: '" + get(key) + "'");
  }
}

long Settings::getMemMb(const std::string& key) const {
  double value(0);
  try {
    value = pyFloat(require(key));
  } catch (const UsageError&) {
    throw;
  } catch (const std::exception&) {
    throw UsageError("Setting '" + key + "' is not a number: '" + get(key) + "'");
  }
  if (!(value >= 0 && value < 1e12)) throw UsageError("Setting '" + key + "' is out of range");
  return static_cast<long>(value);
}

const std::vector<std::string>& Settings::getList(const std::string& key) const {
  static const std::vector<std::string> empty;
  const auto                            iter(_lists.find(key));
  return (iter == _lists.end()) ? empty : iter->second;
}

// The saved file stores one value per line, so newlines and backslashes are escaped.
static std::string escapeValue(const std::string& value) {
  std::string result;
  for (const char c : value) {
    if (c == '\\') {
      result += "\\\\";
    } else if (c == '\n') {
      result += "\\n";
    } else if (c == '\r') {
      result += "\\r";
    } else {
      result += c;
    }
  }
  return result;
}

static std::string unescapeValue(const std::string& value) {
  std::string result;
  for (size_t pos(0); pos < value.size(); ++pos) {
    if (value[pos] != '\\' || pos + 1 >= value.size()) {
      result += value[pos];
      continue;
    }
    const char c(value[++pos]);
    result += (c == 'n') ? '\n' : (c == 'r') ? '\r' : c;
  }
  return result;
}

void Settings::save(const std::string& path) const {
  const std::string tmpPath(path + ".tmp");
  {
    OutputFile out(tmpPath);
    out.write("# Settings of this analysis, read back by manta --resume and --rescore.\n");
    out.write(std::string("[") + SECTION + "]\n");
    for (const auto& value : _values) {
      out.write(value.first + " = " + escapeValue(value.second) + "\n");
    }
    for (const auto& list : _lists) {
      unsigned index(0);
      for (const std::string& value : list.second) {
        out.write(list.first + LIST_MARKER + std::to_string(index++) + " = " + escapeValue(value) + "\n");
      }
    }
    out.close();
  }
  if (std::rename(tmpPath.c_str(), path.c_str()) != 0) {
    throw std::runtime_error("Can't write settings file: " + path);
  }
}

Settings Settings::load(const std::string& path) {
  // no comment or substitution processing: values may contain any character
  Settings                                                 result;
  std::map<std::string, std::map<unsigned long, std::string>> lists;
  for (const std::string& rawLine : readLines(path)) {
    std::string line(rawLine);
    if (!line.empty() && line.back() == '\n') line.pop_back();
    if (line.empty() || line[0] == '#' || line[0] == '[') continue;
    const size_t separator(line.find(" = "));
    if (separator == std::string::npos) throw std::runtime_error("Unexpected line in file: " + path);
    const std::string key(line.substr(0, separator));
    const std::string value(unescapeValue(line.substr(separator + 3)));
    const size_t      marker(key.find(LIST_MARKER));
    if (marker == std::string::npos) {
      result.set(key, value);
    } else {
      lists[key.substr(0, marker)][std::stoul(key.substr(marker + 1))] = value;
    }
  }
  for (const auto& list : lists) {
    std::vector<std::string> values;
    for (const auto& value : list.second) values.push_back(value.second);
    result.setList(list.first, values);
  }
  return result;
}

static void applyIniFile(Settings& settings, const std::string& path) {
  const IniSections sections(readIniFile(path));
  const auto        section(sections.find(SECTION));
  if (section == sections.end()) return;
  for (const auto& option : section->second) {
    const OptionSpec* spec(findSpecByKey(option.first));
    const bool        isMemorySetting(option.first == "hyGenLocalMemMb");
    if (!isMemorySetting && (spec == nullptr || spec->group == OptionGroup::RUN ||
                             spec->group == OptionGroup::GENERAL)) {
      std::cerr << "WARNING: ignoring unknown setting '" << option.first << "' in configuration file '" << path
                << "'\n";
      continue;
    }
    if (spec != nullptr && spec->type == OptionType::LIST) {
      throw UsageError("Setting '" + option.first + "' can only be given on the command line (file '" + path + "')");
    }
    if (option.second.empty()) {
      settings.unset(option.first);
      continue;
    }
    if (spec != nullptr && spec->type == OptionType::INTEGER) {
      try {
        pyInt(option.second);
      } catch (const std::exception&) {
        throw UsageError("Setting '" + option.first + "' in file '" + path + "' is not an integer: '" +
                         option.second + "'");
      }
    }
    settings.set(option.first, option.second);
    // manta 1.6.0 treated any non-empty value of an on/off input option as "on"
    if (spec != nullptr && spec->type == OptionType::FLAG) {
      if (!settings.getBool(option.first)) {
        std::cerr << "WARNING: '" << option.first << " = " << option.second << "' in '" << path
                  << "' turns this option ON. Remove the line to leave it off.\n";
      }
      settings.set(option.first, "1");
    }
  }
}

Settings buildSettings(const CommandLine& commandLine, const std::string& installedIniPath) {
  Settings settings;
  for (const OptionSpec& spec : getOptionSpecs()) {
    if (spec.defaultValue != nullptr) settings.set(spec.key, spec.defaultValue);
  }
  settings.set("hyGenLocalMemMb", "1536");

  if (isFile(installedIniPath)) applyIniFile(settings, installedIniPath);

  const auto userIni(commandLine.values.find("userConfigPath"));
  if (userIni != commandLine.values.end() && !userIni->second.empty()) {
    if (!isFile(userIni->second)) throw UsageError("Can't find config file: '" + userIni->second + "'");
    applyIniFile(settings, userIni->second);
  }

  for (const auto& value : commandLine.values) {
    const OptionSpec* spec(findSpecByKey(value.first));
    if (spec->group != OptionGroup::GENERAL && spec->group != OptionGroup::RUN) {
      settings.set(value.first, value.second);
    }
  }
  for (const auto& list : commandLine.lists) {
    const OptionSpec* spec(findSpecByKey(list.first));
    if (spec->group != OptionGroup::RUN) settings.setList(list.first, list.second);
  }
  return settings;
}

}  // namespace workflow
