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

#include "workflow/IniFile.hpp"

#include "workflow/Py2Compat.hpp"
#include "workflow/Util.hpp"

namespace workflow {

static const char DEFAULT_SECTION[] = "DEFAULT";

static std::string interpolate(
    const std::string&                        value,
    const std::map<std::string, std::string>& options,
    const std::string&                        context,
    const unsigned                            depth) {
  if (depth > 10) throw UsageError("Recursive value substitution in " + context);

  std::string result;
  for (size_t pos(0); pos < value.size(); ++pos) {
    if (value[pos] != '%') {
      result += value[pos];
      continue;
    }
    if ((pos + 1 < value.size()) && (value[pos + 1] == '%')) {
      result += '%';
      ++pos;
      continue;
    }
    const size_t end(value.find(")s", pos));
    if ((pos + 1 >= value.size()) || (value[pos + 1] != '(') || (end == std::string::npos)) {
      throw UsageError("'%' must be followed by '%' or '(name)s' in " + context);
    }
    const std::string name(value.substr(pos + 2, end - pos - 2));
    const auto        iter(options.find(name));
    if (iter == options.end()) {
      throw UsageError("Unknown option '" + name + "' substituted in " + context);
    }
    result += interpolate(iter->second, options, context, depth + 1);
    pos = end + 1;
  }
  return result;
}

IniSections readIniFile(const std::string& path) {
  IniSections raw;
  std::string section;
  std::string option;
  unsigned    lineNumber(0);

  LineReader  reader(path);
  std::string line;
  while (reader.next(line)) {
    lineNumber++;
    const std::string stripped(pyStrip(line));
    if (stripped.empty() || line[0] == '#' || line[0] == ';') continue;

    const std::string where("configuration file '" + path + "' line " + std::to_string(lineNumber));

    // continuation of the previous value
    if ((line[0] == ' ' || line[0] == '\t') && !section.empty() && !option.empty()) {
      raw[section][option] += "\n" + stripped;
      continue;
    }

    if (line[0] == '[') {
      const size_t end(line.find(']'));
      if (end != std::string::npos && end > 1) {
        section = line.substr(1, end - 1);
        raw[section];
        option.clear();
        continue;
      }
    }
    if (section.empty()) throw UsageError("Missing section header in " + where);

    const size_t separator(line.find_first_of("=:"));
    if (separator == std::string::npos || separator == 0 || line[0] == ' ' || line[0] == '\t') {
      throw UsageError("Can't parse " + where + ": " + stripped);
    }
    option = pyStrip(line.substr(0, separator));
    std::string  value(line.substr(separator + 1));
    const size_t comment(value.find(';'));
    if (comment != std::string::npos && comment > 0 &&
        (value[comment - 1] == ' ' || value[comment - 1] == '\t')) {
      value.resize(comment);
    }
    value = pyStrip(value);
    if (value == "\"\"") value.clear();
    raw[section][option] = value;
  }

  const std::map<std::string, std::string> defaults(raw[DEFAULT_SECTION]);
  raw.erase(DEFAULT_SECTION);

  IniSections result;
  for (const auto& sectionPair : raw) {
    std::map<std::string, std::string> options(defaults);
    for (const auto& optionPair : sectionPair.second) options[optionPair.first] = optionPair.second;
    for (const auto& optionPair : options) {
      result[sectionPair.first][optionPair.first] = interpolate(
          optionPair.second, options, "configuration file '" + path + "' option " + optionPair.first, 0);
    }
  }
  return result;
}

}  // namespace workflow
