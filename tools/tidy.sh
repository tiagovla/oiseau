#!/bin/bash

# SPDX-License-Identifier: GPL-3

exec make -C "$(dirname "$0")/.." tidy "$@"
