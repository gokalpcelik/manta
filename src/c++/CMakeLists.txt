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

set(MANTA_LIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}/lib")
set(MANTA_GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")

string(TIMESTAMP MANTA_BUILD_TIME "%Y-%m-%dT%H:%M:%SZ" UTC)
configure_file("${MANTA_LIB_DIR}/common/config.h.in" "${MANTA_GENERATED_DIR}/common/config.h" @ONLY)

# All general purpose libraries are linked together: several of them depend on each other.
set(MANTA_CORE_DIRS alignment appstats assembly blt_util common format htsapi manta options svgraph workflow)
set(MANTA_CORE_SOURCES "")
foreach (DIR ${MANTA_CORE_DIRS})
    file(GLOB DIR_SOURCES CONFIGURE_DEPENDS "${MANTA_LIB_DIR}/${DIR}/*.cpp")
    list(APPEND MANTA_CORE_SOURCES ${DIR_SOURCES})
endforeach ()

add_library(manta_core STATIC ${MANTA_CORE_SOURCES})
target_include_directories(manta_core PUBLIC "${MANTA_LIB_DIR}" "${MANTA_GENERATED_DIR}")
target_include_directories(manta_core SYSTEM PUBLIC "${PROJECT_SOURCE_DIR}/redist/ctpl-0.0.2")
target_link_libraries(manta_core PUBLIC
                      PkgConfig::HTSLIB
                      Boost::date_time Boost::filesystem Boost::program_options
                      Boost::serialization Boost::timer Boost::chrono
                      Threads::Threads)

# One library plus one executable per program.
file(GLOB MANTA_PROGRAMS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/bin/*.cpp")
foreach (PROGRAM_SOURCE ${MANTA_PROGRAMS})
    get_filename_component(PROGRAM "${PROGRAM_SOURCE}" NAME_WE)
    file(GLOB APP_SOURCES CONFIGURE_DEPENDS "${MANTA_LIB_DIR}/applications/${PROGRAM}/*.cpp")
    add_library(manta_app_${PROGRAM} STATIC ${APP_SOURCES})
    target_link_libraries(manta_app_${PROGRAM} PUBLIC manta_core)

    add_executable(${PROGRAM} "${PROGRAM_SOURCE}")
    target_link_libraries(${PROGRAM} PRIVATE manta_app_${PROGRAM})
    set_target_properties(${PROGRAM} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/libexec")
    install(TARGETS ${PROGRAM} RUNTIME DESTINATION ${CMAKE_INSTALL_LIBEXECDIR})
endforeach ()

# the manta command, which runs the programs above
add_executable(manta_command driver/manta.cpp)
target_link_libraries(manta_command PRIVATE manta_core)
set_target_properties(manta_command PROPERTIES
                      OUTPUT_NAME manta
                      RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/bin")
install(TARGETS manta_command RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# VCF post-processing tools for users
foreach (TOOL convertInversion denovo_scoring updateSampleFTFilter)
    add_executable(${TOOL} "tools/${TOOL}.cpp")
    target_link_libraries(${TOOL} PRIVATE manta_core)
    set_target_properties(${TOOL} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}/bin")
    install(TARGETS ${TOOL} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endforeach ()

# the installed configuration file is optional: all of its settings have the same defaults
configure_file("driver/manta.ini" "${PROJECT_BINARY_DIR}/share/manta/manta.ini" COPYONLY)
install(FILES "driver/manta.ini" DESTINATION ${CMAKE_INSTALL_DATADIR}/manta)

if (MANTA_BUILD_TESTS)
    add_subdirectory(lib/test)
endif ()
