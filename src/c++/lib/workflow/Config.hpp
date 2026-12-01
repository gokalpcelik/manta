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
/// \brief Analysis settings: command line, configuration files and the saved record
///

#pragma once

#include <map>
#include <set>
#include <string>
#include <vector>

namespace workflow {

/// where an option is listed in the help text
enum class OptionGroup {
  GENERAL,   ///< help, version, config
  INPUT,     ///< inputs which commonly change between runs
  SETTING,   ///< calling settings, also accepted in configuration files
  EXTENDED,  ///< development and debugging settings, only listed with --allHelp
  RUN        ///< execution control, never saved
};

enum class OptionType {
  FLAG,    ///< takes no argument on the command line
  VALUE,   ///< takes one argument
  INTEGER, ///< takes one integer argument
  LIST     ///< takes one argument and may be repeated
};

struct OptionSpec {
  std::vector<std::string> names;  ///< command line names, e.g. "--bam"
  std::string              key;    ///< name in configuration files and in Settings
  OptionType               type;
  OptionGroup              group;
  const char*              defaultValue;  ///< nullptr if unset by default
  std::string              metavar;
  std::string              help;
  bool                     isRescoreSetting;  ///< may be changed by --rescore
};

const std::vector<OptionSpec>& getOptionSpecs();

/// values given on a command line, keyed like Settings
struct CommandLine {
  std::map<std::string, std::string>              values;
  std::map<std::string, std::vector<std::string>> lists;
  std::vector<std::string>                        extraArguments;

  bool has(const std::string& key) const { return values.count(key) || lists.count(key); }
};

/// parse arguments, accepting "--name value", "--name=value" and unambiguous name prefixes
CommandLine parseCommandLine(const std::vector<std::string>& arguments);

std::string getHelpText(bool isAllHelp);

/// The complete set of values for one analysis
class Settings {
public:
  bool has(const std::string& key) const { return _values.count(key) != 0; }

  /// \return the value, or an empty string if unset
  std::string get(const std::string& key) const;

  /// \return the value, throws if unset or empty
  const std::string& require(const std::string& key) const;

  /// "", 0, false, f, no, n, off and unset are false, anything else is true
  bool getBool(const std::string& key) const;

  long getInt(const std::string& key) const;

  /// memory settings may be written as decimal fractions, which are truncated
  long getMemMb(const std::string& key) const;

  const std::vector<std::string>& getList(const std::string& key) const;

  void set(const std::string& key, const std::string& value) { _values[key] = value; }

  void unset(const std::string& key) { _values.erase(key); }

  void setList(const std::string& key, const std::vector<std::string>& values) { _lists[key] = values; }

  /// save as a configuration file
  void save(const std::string& path) const;

  static Settings load(const std::string& path);

private:
  std::map<std::string, std::string>              _values;
  std::map<std::string, std::vector<std::string>> _lists;
};

/// Combine, in increasing precedence: built-in defaults, the installed configuration
/// file (skipped if it does not exist), the --config file and the command line.
Settings buildSettings(const CommandLine& commandLine, const std::string& installedIniPath);

/// Check all inputs and convert paths to absolute paths.
void validateSettings(Settings& settings);

}  // namespace workflow
