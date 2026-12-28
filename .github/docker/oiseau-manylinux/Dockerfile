# Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

FROM quay.io/pypa/manylinux_2_34_x86_64@sha256:834a2a31de5eabacd4411417b3bbc9fcb6ff9f959972711ab3b73355e7b0928d AS openblas-build

COPY vendor/CMakeLists.txt /tmp/oiseau-vendor-CMakeLists.txt

RUN set -eux; \
    openblas_version="$(sed -n 's/^set(OPENBLAS_VERSION \([^)]*\)).*/\1/p' /tmp/oiseau-vendor-CMakeLists.txt)"; \
    test -n "$openblas_version"; \
    yum install -y cmake gcc gcc-c++ git make; \
    git clone --depth 1 --branch "$openblas_version" https://github.com/OpenMathLib/OpenBLAS.git /tmp/OpenBLAS; \
    cmake -S /tmp/OpenBLAS -B /tmp/OpenBLAS-build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/oiseau-openblas \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
        -DBUILD_STATIC_LIBS=ON \
        -DBUILD_SHARED_LIBS=OFF \
        -DBUILD_TESTING=OFF \
        -DBUILD_WITHOUT_LAPACK=OFF \
        -DBUILD_WITHOUT_LAPACKE=ON \
        -DC_LAPACK=ON \
        -DNOFORTRAN=ON \
        -DTARGET=NEHALEM \
        -DDYNAMIC_ARCH=ON \
        -DINTERFACE64=OFF; \
    cmake --build /tmp/OpenBLAS-build --parallel 2; \
    cmake --install /tmp/OpenBLAS-build; \
    cp /tmp/OpenBLAS/LICENSE /opt/oiseau-openblas/LICENSE; \
    mkdir -p /opt/oiseau-openblas/lapack-netlib; \
    cp /tmp/OpenBLAS/lapack-netlib/LICENSE /opt/oiseau-openblas/lapack-netlib/LICENSE; \
    test -f /opt/oiseau-openblas/lib/libopenblas.a; \
    rm -rf /tmp/OpenBLAS /tmp/OpenBLAS-build /tmp/oiseau-vendor-CMakeLists.txt; \
    yum clean all; \
    rm -rf /var/cache/yum

FROM quay.io/pypa/manylinux_2_34_x86_64@sha256:834a2a31de5eabacd4411417b3bbc9fcb6ff9f959972711ab3b73355e7b0928d

COPY --from=openblas-build /opt/oiseau-openblas /opt/oiseau-openblas

ENV OISEAU_OPENBLAS_ROOT=/opt/oiseau-openblas
