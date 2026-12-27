# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

if(OISEAU_USE_SYSTEM_DEPS)
    find_package(benchmark 1.8 CONFIG QUIET GLOBAL)
    if(TARGET benchmark::benchmark)
        return()
    endif()
endif()

set(BENCHMARK_ENABLE_TESTING OFF)

FetchContent_Declare(
    benchmark
    EXCLUDE_FROM_ALL
    GIT_REPOSITORY https://github.com/google/benchmark.git
    GIT_TAG ${BENCHMARK_VERSION}
    GIT_SHALLOW 1
    GIT_PROGRESS 1
)

FetchContent_MakeAvailable(benchmark)
