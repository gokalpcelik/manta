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
/// \brief Configuration file parser following python 2's SafeConfigParser
///

#pragma once

#include <map>
#include <string>

namespace workflow {

/// section name -> option name -> value
typedef std::map<std::string, std::map<std::string, std::string>> IniSections;

/// Parse a configuration file.
///
/// Option names keep their case, "=" or ":" separate names from values, lines starting
/// with "#" or ";" are comments, " ;" starts a trailing comment, indented lines continue
/// the previous value, "%(name)s" is replaced by the value of another option and options
/// of the DEFAULT section apply to every section.
IniSections readIniFile(const std::string& path);

}  // namespace workflow
