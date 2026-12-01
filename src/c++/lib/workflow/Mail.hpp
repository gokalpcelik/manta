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
/// \brief Notification mail through the SMTP server of the local machine
///

#pragma once

#include <string>
#include <vector>

namespace workflow {

bool isValidMailAddress(const std::string& address);

/// \return an empty string on success, otherwise a description of the failure
std::string sendLocalMail(
    const std::vector<std::string>& recipients,
    const std::string&              subject,
    const std::string&              body);

}  // namespace workflow
