# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

if(OISEAU_USE_SYSTEM_DEPS)
    find_package(GTest 1.14 CONFIG QUIET GLOBAL)
    if(TARGET GTest::gtest)
        return()
    endif()
endif()

FetchContent_Declare(
    GTest
    EXCLUDE_FROM_ALL
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG ${GOOGLETEST_VERSION}
    GIT_SHALLOW 1
    GIT_PROGRESS 1
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(GTest)
