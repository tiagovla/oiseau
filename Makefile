.DEFAULT_GOAL := build
SHELL := /bin/sh

# Build configuration
PRESET ?= dev
BUILD_DIR = build/$(if $(filter coverage,$(PRESET)),cov,$(PRESET))
CMAKE_MESSAGE_LOG_LEVEL ?= NOTICE
CMAKE_CONFIGURE_QUIET ?= ON
JOBS ?= $(shell getconf _NPROCESSORS_ONLN)

ifeq ($(CMAKE_CONFIGURE_QUIET),ON)
CMAKE_CONFIGURE_REDIRECT := > /dev/null
endif

# Tool commands
CMAKE ?= cmake
CTEST ?= ctest
PRE_COMMIT ?= pre-commit
CPPCHECK ?= cppcheck
CLANG_TIDY ?= clang-tidy
SCAN_BUILD ?= scan-build
SCAN_BUILD_DIR ?= $(BUILD_DIR)/scan-build
SCAN_BUILD_OUTPUT ?= $(BUILD_DIR)/scan-build-reports
CLANG ?= clang
CLANGXX ?= clang++
PYTHON ?= python3
OPEN_BROWSER ?= xdg-open
DOCKER ?= docker
DOCKER_QUIET ?= --quiet
ACT ?= act
ACT_QUIET ?= --quiet
ACT_EVENT ?= pull_request
ACT_WORKFLOW ?= .github/workflows/cmake.yml
ACT_PLATFORM ?= catthehacker/ubuntu:act-24.04
ACT_REPOSITORY_OWNER ?= tiagovla
ACT_REPOSITORY ?= $(ACT_REPOSITORY_OWNER)/oiseau
ACT_REV ?= $(shell git rev-parse HEAD)
ACT_LOCAL_REPOSITORY ?= $(ACT_REPOSITORY)@$(ACT_REV)=$(CURDIR)
ACT_IMAGE_CONTEXT ?= .github/docker/oiseau-baseline-builder
ACT_IMAGE ?= ghcr.io/$(ACT_REPOSITORY_OWNER)/oiseau-baseline-builder:latest
ACT_ARGS ?=

# Website serving
HTTP_PORT ?= 8080
BROWSER_OPEN_DELAY ?= 1

# Optional overrides for local experiments.
CMAKE_EXTRA_ARGS ?=
# Only explicit make arguments override the preset, including in direnv shells.
BUILD_OPTIONS := $(foreach opt,$(filter OISEAU_% BUILD_SHARED_LIBS,$(.VARIABLES)),\
    $(if $(filter command,$(origin $(opt))),$(opt)))
CMAKE_ARGS ?= $(foreach opt,$(BUILD_OPTIONS),-D$(opt)=$($(opt))) \
    $(if $(filter command,$(origin BUILD_TYPE)),-DCMAKE_BUILD_TYPE=$(BUILD_TYPE))

# Tool options
CTEST_FLAGS ?= --parallel --progress --stop-on-failure --output-on-failure
CTEST_COLOR ?= 1
CPPCHECK_FLAGS ?= \
	--enable=all \
	--std=c++23 \
	--suppress=checkersReport \
	--suppress=missingInclude \
	--suppress=unmatchedSuppression \
	--suppress=missingIncludeSystem \
	--suppress=unusedFunction \
	--suppress=returnByReference \
	--error-exitcode=2 \
	--check-level=exhaustive

.PHONY: all check release asan coverage configure build test precommit cppcheck scan-build website serve tidy benchmark act act-image clean

all: check

check: test precommit cppcheck
	@$(MAKE) tidy

configure:
	@$(CMAKE) --preset "$(PRESET)" -B "$(BUILD_DIR)" -DCMAKE_MESSAGE_LOG_LEVEL=$(CMAKE_MESSAGE_LOG_LEVEL) $(CMAKE_ARGS) $(CMAKE_EXTRA_ARGS) $(CMAKE_CONFIGURE_REDIRECT)

build: configure
	@echo "Building project..."
	@$(CMAKE) --build "$(BUILD_DIR)" --parallel "$(JOBS)"

test: build
	@echo "Running tests..."
	@NO_COLOR= CLICOLOR_FORCE=$(CTEST_COLOR) $(CTEST) --test-dir "$(BUILD_DIR)" --no-tests=error $(CTEST_FLAGS)

precommit:
	@echo "Running pre-commit hooks..."
	@$(PRE_COMMIT) run --all-files

cppcheck:
	@echo "Running cppcheck..."
	@$(CPPCHECK) $(CPPCHECK_FLAGS) src -I src -I include

scan-build:
	@$(SCAN_BUILD) --status-bugs --use-cc="$(CLANG)" --use-c++="$(CLANGXX)" --exclude "_deps" \
		-o "$(SCAN_BUILD_OUTPUT)" \
		sh -c '$(CMAKE) --preset tidy -B "$(SCAN_BUILD_DIR)" $(CMAKE_ARGS) -DOISEAU_BUILD_DEMO=OFF -DOISEAU_BUILD_TEST=OFF -DOISEAU_BUILD_DOCS=OFF -DOISEAU_BUILD_BENCHMARK=OFF -DOISEAU_PRECOMPILE_HEADERS=OFF $(CMAKE_EXTRA_ARGS) $(CMAKE_CONFIGURE_REDIRECT) && $(CMAKE) --build "$(SCAN_BUILD_DIR)" --target oiseau --parallel "$(JOBS)"'

release: PRESET=release
benchmark: PRESET=benchmark
release benchmark: build

asan:
	@$(MAKE) test PRESET=asan

coverage: PRESET=coverage
coverage: build
	@$(CMAKE) --build "$(BUILD_DIR)" --target coverage --parallel "$(JOBS)"

website: PRESET=website
website: build
	@echo "Generating website..."
	@$(CMAKE) --build "$(BUILD_DIR)" --target website --parallel "$(JOBS)"

serve: PRESET=website
serve: website
	@sleep "$(BROWSER_OPEN_DELAY)" && $(OPEN_BROWSER) "http://localhost:$(HTTP_PORT)" &
	@$(PYTHON) -m http.server --directory "$(BUILD_DIR)/web" "$(HTTP_PORT)"

tidy: PRESET=tidy
tidy: configure
	@find src -name '*.cpp' -print0 | xargs -0 -r -n 1 -P "$(JOBS)" $(CLANG_TIDY) -p "$(BUILD_DIR)" $(CLANG_TIDY_FLAGS)

act-image:
	@$(DOCKER) build $(DOCKER_QUIET) --tag "$(ACT_IMAGE)" "$(ACT_IMAGE_CONTEXT)"

act: act-image
	@$(DOCKER) pull $(DOCKER_QUIET) "$(ACT_PLATFORM)"
	@$(ACT) $(ACT_EVENT) -W "$(ACT_WORKFLOW)" -P "ubuntu-26.04=$(ACT_PLATFORM)" --no-cache-server --pull=false $(ACT_QUIET) --var "OISEAU_IMAGE_OWNER=$(ACT_REPOSITORY_OWNER)" --var "OISEAU_REPOSITORY=$(ACT_REPOSITORY)" --local-repository "$(ACT_LOCAL_REPOSITORY)" $(ACT_ARGS)

clean:
	@echo "Removing generated build files..."
	@$(CMAKE) --build "$(BUILD_DIR)" --target clean
