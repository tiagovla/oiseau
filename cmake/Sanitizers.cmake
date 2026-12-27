# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    message(FATAL_ERROR "OISEAU_SANITIZERS requires GCC or Clang")
endif()

target_compile_options(
    oiseau
    PUBLIC
        "$<BUILD_INTERFACE:-fsanitize=address,undefined;-fno-sanitize-recover=all;-fno-omit-frame-pointer>"
)
target_link_options(
    oiseau
    PUBLIC "$<BUILD_INTERFACE:-fsanitize=address,undefined>"
)
