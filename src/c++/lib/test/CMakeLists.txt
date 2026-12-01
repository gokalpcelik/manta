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

find_package(Boost 1.74 CONFIG REQUIRED COMPONENTS unit_test_framework)

# support code shared by the unit tests
configure_file(testConfig.h.in "${CMAKE_CURRENT_BINARY_DIR}/testConfig.h" @ONLY)
file(GLOB SUPPORT_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
add_library(manta_test_support STATIC ${SUPPORT_SOURCES})
target_include_directories(manta_test_support PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_link_libraries(manta_test_support PUBLIC manta_core Boost::unit_test_framework Boost::filesystem)

# one test program for every library or application directory with a test/ subdirectory
file(GLOB TEST_DIRS CONFIGURE_DEPENDS LIST_DIRECTORIES true
     "${MANTA_LIB_DIR}/*/test" "${MANTA_LIB_DIR}/applications/*/test")

foreach (TEST_DIR ${TEST_DIRS})
    get_filename_component(PARENT_DIR "${TEST_DIR}" DIRECTORY)
    get_filename_component(NAME "${PARENT_DIR}" NAME)
    file(GLOB TEST_SOURCES CONFIGURE_DEPENDS "${TEST_DIR}/*.cpp")
    set(TARGET manta_unit_test_${NAME})
    add_executable(${TARGET} ${TEST_SOURCES})
    # tests include headers (and some sources) of the code under test without a path
    target_include_directories(${TARGET} PRIVATE "${PARENT_DIR}")
    if (TARGET manta_app_${NAME})
        target_link_libraries(${TARGET} PRIVATE manta_app_${NAME})
    endif ()
    target_link_libraries(${TARGET} PRIVATE manta_test_support manta_core)
    if (EXISTS "${TEST_DIR}/testConfig.h.in")
        configure_file("${TEST_DIR}/testConfig.h.in" "${CMAKE_CURRENT_BINARY_DIR}/${NAME}/testConfig.h" @ONLY)
        target_include_directories(${TARGET} PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/${NAME}")
    endif ()
    add_test(NAME ${TARGET} COMMAND ${TARGET} --log_level=test_suite)
endforeach ()
