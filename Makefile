CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
BUILD_DIR ?= build-plot
OPEN ?= open -a Safari
PYTHON ?= python3

# The macOS 27 SDK stubs require a newer linker than the one in this setup.
ifeq ($(shell uname -s),Darwin)
DEFAULT_SDK := $(shell xcrun --sdk macosx --show-sdk-path)
ifneq ($(findstring MacOSX27,$(DEFAULT_SDK)),)
COMPATIBLE_SDK := $(dir $(DEFAULT_SDK))MacOSX15.4.sdk
ifneq ($(wildcard $(COMPATIBLE_SDK)),)
SDKROOT ?= $(COMPATIBLE_SDK)
endif
endif
endif
SDK_FLAGS = $(if $(SDKROOT),-isysroot "$(SDKROOT)")

.PHONY: plot help
ifeq ($(strip $(PLOT)),)
plot: $(BUILD_DIR)/plots.html $(BUILD_DIR)/math_engine_calculate
	$(PYTHON) examples/serve_demo.py "$(BUILD_DIR)" $(OPEN)
else
plot: $(BUILD_DIR)/math_engine_plot
	"$<" "$(BUILD_DIR)/$(PLOT).svg" --plot "$(PLOT)"
	$(OPEN) "$(BUILD_DIR)/$(PLOT).svg"
endif

$(BUILD_DIR)/plots.html: examples/plots.html
	mkdir -p "$(BUILD_DIR)"
	cp "$<" "$@"

help: $(BUILD_DIR)/math_engine_plot
	"$<" --help

$(BUILD_DIR)/math_engine_plot: src/graphics.cpp examples/plot.cpp include/graphics.hpp Makefile
	mkdir -p "$(BUILD_DIR)"
	$(CXX) $(SDK_FLAGS) $(CPPFLAGS) $(CXXFLAGS) -std=c++20 -Iinclude src/graphics.cpp examples/plot.cpp $(LDFLAGS) $(LDLIBS) -o "$@"

CALCULATOR_SOURCES := examples/calculator.cpp src/linear_algebra.cpp src/number_theory.cpp src/probability.cpp

$(BUILD_DIR)/math_engine_calculate: $(CALCULATOR_SOURCES) $(wildcard include/*.hpp) Makefile
	mkdir -p "$(BUILD_DIR)"
	$(CXX) $(SDK_FLAGS) $(CPPFLAGS) $(CXXFLAGS) -std=c++20 -Iinclude $(CALCULATOR_SOURCES) $(LDFLAGS) $(LDLIBS) -o "$@"
