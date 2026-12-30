# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

if(NOT OISEAU_OPENBLAS_ROOT)
    FetchContent_Declare(
        wasm_openblas
        URL
            https://repo.prefix.dev/emscripten-forge-dev/emscripten-wasm32/openblas-0.3.26-he2bab3c_9.tar.bz2
        URL_HASH
            SHA256=013f7860d406e6999b614c77e95d8c3ce65da6a148b937b1c875212b91320332
    )
    FetchContent_MakeAvailable(wasm_openblas)
    set(OISEAU_OPENBLAS_ROOT "${wasm_openblas_SOURCE_DIR}")
endif()

# WebAssembly checks return types. Use the provider's CBLAS declarations
# instead of the void-returning prototypes bundled with xtensor-blas.
target_compile_definitions(xtensor_stack INTERFACE CXXBLAS_DRIVERS_CBLAS_H)
target_compile_options(xtensor_stack INTERFACE "SHELL:-include cblas.h")

# The Emscripten OpenBLAS package uses f2c's int return type for LAPACK
# subroutines. Override only the affected declarations in the build tree.
set(lapack_header xflens/cxxlapack/netlib/interface/lapack.in.h)
file(READ "${xtensor-blas_SOURCE_DIR}/include/${lapack_header}" lapack)
foreach(
    routine
    IN
    ITEMS dgeev dgesdd dgesv dgetrf dgetri dsyevd
)
    string(
        REPLACE "void\nLAPACK_IMPL(${routine})"
        "int\nLAPACK_IMPL(${routine})"
        lapack
        "${lapack}"
    )
endforeach()
file(
    CONFIGURE
    OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/${lapack_header}"
    CONTENT "${lapack}"
    @ONLY
)
target_include_directories(
    xtensor_stack
    INTERFACE "${CMAKE_CURRENT_BINARY_DIR}"
)
