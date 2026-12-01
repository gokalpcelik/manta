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

# demo data: the reference is stored compressed
set(DEMO_BUILD_DIR "${PROJECT_BINARY_DIR}/share/manta/demo")
set(FA_FILE "Homo_sapiens_assembly19.COST16011_region.fa")
file(ARCHIVE_EXTRACT INPUT "${CMAKE_CURRENT_SOURCE_DIR}/data/${FA_FILE}.tar.bz2" DESTINATION "${DEMO_BUILD_DIR}/data")
file(GLOB DEMO_DATA "${CMAKE_CURRENT_SOURCE_DIR}/data/*.bam*" "${CMAKE_CURRENT_SOURCE_DIR}/data/*.fai")
file(COPY ${DEMO_DATA} DESTINATION "${DEMO_BUILD_DIR}/data")
file(COPY expectedResults DESTINATION "${DEMO_BUILD_DIR}")

file(COPY runDemo.sh DESTINATION "${DEMO_BUILD_DIR}")

install(DIRECTORY "${DEMO_BUILD_DIR}/" DESTINATION ${CMAKE_INSTALL_DATADIR}/manta/demo
        USE_SOURCE_PERMISSIONS)

if (MANTA_BUILD_TESTS)
    add_test(NAME manta_demo
             COMMAND bash -c "rm -rf demo_run && '${DEMO_BUILD_DIR}/runDemo.sh' '$<TARGET_FILE:manta_command>' demo_run"
             WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    # needs samtools on the PATH
    add_test(NAME manta_workflow
             COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/testWorkflow.sh" "${PROJECT_BINARY_DIR}")
    set_tests_properties(manta_demo manta_workflow PROPERTIES TIMEOUT 900)
endif ()
