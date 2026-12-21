#============================================================================================
#
# CosmoTherm - convenience wrapper around the CMake build.
#
# Building commands:
#
#     make            build everything
#     make clean      throw away the compiled files
#     make tidy       throw away everything, including the settings
#
#
# The actual build lives in CMakeLists.txt. This file just passes your command
# on to it. It is a wrapper, NOT a second build system.
#
#   >>> WHEN YOU ADD A NEW .cpp FILE, ADD IT TO CMakeLists.txt <<<
#
# CMake does not replace make: it writes a makefile for your machine inside
# build/, and make then runs that.
#
# Makefile.old and Makefile.in are archived copies kept for reference only.
# They are not maintained or supported as an alternative build system.
# Use this wrapper or CMake directly for all builds.
#
#============================================================================================

#============================================================================================
# definitions
#============================================================================================
BUILD_DIR = build

# How many files to compile at the same time - one per core, which makes a full
# build several times faster. nproc answers on Linux, sysctl on macOS, 4 if
# neither exists.
NPROC := $(shell nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)

#============================================================================================
# rules
#============================================================================================
# Building happens in two steps, and plain "make" does both.
#
#   STEP 1 - CONFIGURE, the FIRST time only
#            Looks at your machine: picks the compiler, finds GSL / Boost /
#            OpenMP / grace, writes the build instructions into build/.
#            It repeats by itself if CMakeLists.txt changes. It does NOT repeat
#            on ordinary builds, and "make clean" does not redo it.
#            Two things cannot be changed once build/ exists: the compiler, and
#            the location of the source folder. For those, run "make tidy"
#            first - that deletes build/ so step 1 starts over.
#
#   STEP 2 - COMPILE, EVERY time
#            Turns the .cpp files into the CosmoTherm program, recompiling only
#            the files you actually changed.
#============================================================================================

all: configure
	cmake --build $(BUILD_DIR) -j$(NPROC)

configure: $(BUILD_DIR)/CMakeCache.txt

$(BUILD_DIR)/CMakeCache.txt:
	cmake -B $(BUILD_DIR)

# --target builds one piece instead of everything.
lib: configure
	cmake --build $(BUILD_DIR) -j$(NPROC) --target cosmotherm_lib

bin: configure
	cmake --build $(BUILD_DIR) -j$(NPROC) --target CosmoTherm

# Run the same CMake script without requiring a configured CosmoTherm build.
SCATTERING_TARGETS = CSpack CSpack-version update-CSpack DCpack DCpack-version update-DCpack
.PHONY: $(SCATTERING_TARGETS)
$(SCATTERING_TARGETS):
	cmake -DPACKAGE_ACTION=$@ -P cmake/ScatteringPackage.cmake

#============================================================================================
# rules to clean up
#============================================================================================
#
#   make clean   compiled files go, settings stay -> quick rebuild
#   make tidy    everything goes, settings included
#
# Use tidy after you MOVE OR RENAME the source folder. The data file locations
# are fixed when the program is compiled, so a moved folder leaves an
# already-built CosmoTherm pointing somewhere that no longer exists.
#
# The old names (cleanall, cleanPDE, ...) still work.
#============================================================================================

clean:
	@if [ -d $(BUILD_DIR) ]; then cmake --build $(BUILD_DIR) --target clean; \
	else echo "nothing to clean - no build folder"; fi

# Also removes the CosmoTherm program
tidy:
	rm -rf $(BUILD_DIR)
	rm -f ./CosmoTherm
	@echo "clean. run 'make' to build again."

cleanall cleanallDEV: tidy

cleanPDE cleanFH:
	@echo "Not needed any more - cmake works out by itself which files have to"
	@echo "be recompiled. Use 'make clean' to remove everything compiled, or"
	@echo "just 'make', which only rebuilds what actually changed."

wipeDS:
	find . -type f -name \.DS_Store -print | xargs rm

#============================================================================================
# help
#============================================================================================
help:
	@echo "CosmoTherm build"
	@echo ""
	@echo "  make            build everything"
	@echo "  make lib        build only the CosmoTherm library"
	@echo "  make bin        build only the CosmoTherm program"
	@echo ""
	@echo "  make CSpack DCpack    initialize both scattering submodules at the recorded revisions"
	@echo "  make CSpack           get Tools/CSpack (automatic at configure)"
	@echo "  make CSpack-version   show pinned and local versions"
	@echo "  make update-CSpack    pin the latest CSpack master"
	@echo "  make update-CSpack CSPACK_VERSION=v1.2.1   select a tag or full commit ID"
	@echo ""
	@echo "  make DCpack           get Tools/DCpack (automatic at configure)"
	@echo "  make DCpack-version   show pinned and local versions"
	@echo "  make update-DCpack    pin the latest DCpack master"
	@echo "  make update-DCpack DCPACK_VERSION=v2.0   select a tag or full commit ID"
	@echo ""
	@echo "  make clean      remove compiled files, keep the settings"
	@echo "  make tidy       remove everything, settings included"
	@echo "  make wipeDS     delete .DS_Store files"
	@echo ""
	@echo "  Add new .cpp files to CMakeLists.txt."
	@echo "  Never put paths for your own machine in a file that git tracks."

.PHONY: all configure lib bin clean tidy cleanall cleanallDEV cleanPDE cleanFH wipeDS help
