#
# Copyright 2020 Adobe. All rights reserved.
# This file is licensed to you under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License. You may obtain a copy
# of the License at http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software distributed under
# the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR REPRESENTATIONS
# OF ANY KIND, either express or implied. See the License for the specific language
# governing permissions and limitations under the License.
#
if(TARGET CLI11::CLI11)
    return()
endif()

message(STATUS "Third-party: creating target 'CLI11::CLI11'")

# CLI11 v2.0.0 predates CMP0127, so its cmake_dependent_option() call warns under
# newer CMake. We can't patch the fetched source, so we push the NEW behavior into
# CLI11's scope by setting the policy default before it is configured.
set(CMAKE_POLICY_DEFAULT_CMP0127 NEW)

include(CPM)
CPMAddPackage("gh:CLIUtils/CLI11@2.0.0")