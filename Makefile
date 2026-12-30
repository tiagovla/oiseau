.DEFAULT_GOAL := build
.PHONY: all build configure test clean release asan coverage benchmark website serve website-dev
.PHONY: check precommit cppcheck tidy scan-build

PRESET ?= dev
JOBS ?= $(shell nproc)
CTEST_COLOR ?= 1
HTTP_PORT ?= 8080
DEV_PORT ?= 4321
OPEN_BROWSER ?= xdg-open
export CMAKE_BUILD_PARALLEL_LEVEL := $(JOBS)

# Only explicit Make arguments override a preset, even in a direnv shell.
BUILD_DIR = build/$(if $(filter coverage,$(PRESET)),cov,$(PRESET))
OPTIONS = $(filter OISEAU_% BUILD_SHARED_LIBS=%,$(MAKEOVERRIDES))
CMAKE_ARGS ?= $(addprefix -D,$(OPTIONS)) \
    $(patsubst BUILD_TYPE=%,-DCMAKE_BUILD_TYPE=%,$(filter BUILD_TYPE=%,$(MAKEOVERRIDES)))

configure:
	@cmake --preset "$(PRESET)" -B "$(BUILD_DIR)" --log-level=NOTICE \
		$(CMAKE_ARGS) $(CMAKE_EXTRA_ARGS)

build: configure
	@cmake --build "$(BUILD_DIR)" $(if $(TARGET),--target "$(TARGET)")

test: build
	@NO_COLOR= CLICOLOR_FORCE=$(CTEST_COLOR) ctest --preset "$(PRESET)" \
		--test-dir "$(BUILD_DIR)" --progress --stop-on-failure $(CTEST_FLAGS)

clean:
	@cmake --build "$(BUILD_DIR)" --target clean

release benchmark:
	@$(MAKE) build PRESET=$@

asan:
	@$(MAKE) test PRESET=asan

coverage website:
	@$(MAKE) build PRESET=$@ TARGET=$@

website-dev: PRESET=website
website-dev: export OISEAU_DOCS_DIR = $(abspath $(BUILD_DIR)/docs/xml)
website-dev: export OISEAU_COVERAGE_DIR = $(abspath $(BUILD_DIR)/coverage)
website-dev: configure
	@cmake --build "$(BUILD_DIR)" --target playground
	@if [ ! -s "$$OISEAU_DOCS_DIR/index.xml" ] || [ ! -s "$$OISEAU_COVERAGE_DIR/summary.json" ]; then \
		cmake --build "$(BUILD_DIR)" --target docs coverage; \
	fi
	@npm run dev --prefix website -- --port "$(DEV_PORT)"

serve: PRESET=website
serve: website
	@sleep 1 && $(OPEN_BROWSER) "http://localhost:$(HTTP_PORT)" &
	@python3 -m http.server --directory "$(BUILD_DIR)/web" "$(HTTP_PORT)"

all: check
check: test precommit cppcheck tidy

precommit:
	@pre-commit run --all-files

cppcheck: CPPCHECK_SOURCES = -I src -I include src
cppcheck:
	@cppcheck --enable=all --std=c++23 --check-level=exhaustive --error-exitcode=2 \
		--suppress=checkersReport --suppress=missingInclude --suppress=missingIncludeSystem \
		--suppress=unmatchedSuppression --suppress=unusedFunction --suppress=returnByReference \
		$(CPPCHECK_FLAGS) $(CPPCHECK_SOURCES)

tidy: PRESET=tidy
tidy:
	@$(MAKE) configure PRESET="$(PRESET)"
	@run-clang-tidy -p "$(BUILD_DIR)" -j "$(JOBS)" -quiet \
		$(CLANG_TIDY_FLAGS) '/src/oiseau/.*\.cpp$$'

scan-build:
	@scan-build --status-bugs --use-cc=clang --use-c++=clang++ --exclude _deps \
		-o build/scan-build-reports $(MAKE) build PRESET=scan-build TARGET=oiseau
