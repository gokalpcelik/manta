#
# Manta - Structural Variant and Indel Caller
# Copyright (c) 2013-2019 Illumina, Inc.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
#

cmake_minimum_required(VERSION 3.20)

project(manta LANGUAGES CXX)

set(MANTA_VERSION "1.6.0-native" CACHE STRING "Version string reported by manta")
option(MANTA_BUILD_TESTS "Build the unit tests" ON)
option(MANTA_WERROR "Treat compiler warnings as errors" OFF)
option(MANTA_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)

if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif ()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Asserts are part of the program's behaviour, so NDEBUG is never defined.
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -fomit-frame-pointer")
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O2 -g")
set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g")

# Variant scores depend on floating point results. Never fuse multiply-add, and do not
# add -ffast-math or architecture specific (-march) flags.
add_compile_options(-ffp-contract=off)
add_compile_options(-Wall -Wextra -Wno-unknown-pragmas -Wno-missing-braces)
if (MANTA_WERROR)
    add_compile_options(-Werror)
endif ()
if (MANTA_SANITIZE)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
endif ()

include(GNUInstallDirs)

# Installed programs find their libraries where they were found at build time, or in
# <prefix>/lib so that an installation can be bundled with them. The manta command finds
# the other programs relative to itself, so an installation can be moved.
set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

find_package(Threads REQUIRED)

find_package(Boost 1.74 CONFIG REQUIRED
             COMPONENTS date_time filesystem program_options serialization timer chrono)

find_package(PkgConfig REQUIRED)
pkg_check_modules(HTSLIB REQUIRED IMPORTED_TARGET htslib>=1.15)

enable_testing()

add_subdirectory(src/c++)
add_subdirectory(src/demo)
