# Copyright (C) 2025 Tiago V. L. Amorim (@tiagovla)
#
# This file is part of oiseau (https://github.com/tiagovla/oiseau)
#
# SPDX-License-Identifier: GPL-3.0-or-later

FROM ubuntu:26.04

ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=America/Sao_Paulo
ENV CC=gcc-16 CXX=g++-16

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    ca-certificates \
    ccache \
    clang \
    clang-tidy \
    cmake \
    cppcheck \
    curl \
    doxygen \
    g++-16 \
    gcc-16 \
    git \
    gnupg \
    liblapack-dev \
    libomp-dev \
    libopenblas-dev \
    libspdlog-dev \
    ninja-build \
    nodejs \
    pkg-config \
    python3 \
    python3-dev \
    python3-matplotlib \
    python3-pyqt6 \
    python3-venv \
    software-properties-common \
    unzip \
    zip \
    && ln -sf /usr/bin/g++-16 /usr/local/bin/g++ \
    && python3 -m venv --system-site-packages /opt/gcovr \
    && /opt/gcovr/bin/pip install --no-cache-dir gcovr==8.9 \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

ENV PATH="/opt/gcovr/bin:${PATH}"
