# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

find_package(Doxygen REQUIRED)

FetchContent_Declare(
    doxygen-awesome-css
    EXCLUDE_FROM_ALL
    GIT_REPOSITORY https://github.com/jothepro/doxygen-awesome-css.git
    GIT_TAG v2.5.0
    GIT_SHALLOW
)
FetchContent_MakeAvailable(doxygen-awesome-css)
