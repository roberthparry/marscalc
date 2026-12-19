# Standalone root Makefile used by the calculator-only source distribution.
.DEFAULT_GOAL := all
DEBUG ?= 0
C_STANDARD := gnu17
RELEASE_OPT_FLAGS ?= -O2
BUILD_DIR ?= build/$(if $(filter 1,$(DEBUG)),debug,release)
TMPDIR ?= $(abspath $(BUILD_DIR)/tmp)
export TMPDIR
CC := gcc
AR := ar rcs
INSTALL ?= install
PREFIX ?= /usr/local
DATADIR ?= $(PREFIX)/share
ENABLE_UNISTRING ?= 1
INCLUDES := -I. -Iinclude -Isrc -Itools/common

# Library adapters share the exact-rational format facade without exposing private implementation headers.
$(BUILD_DIR)/format/format_mask_fraction.o $(BUILD_DIR)/number/number_format_adapter.o: private INCLUDES += -Isrc/internal
$(BUILD_DIR)/number/number_zeta_index.o $(BUILD_DIR)/number/number_zeta_inverse.o: private INCLUDES += -Isrc/internal
CFLAGS := -Wall -Wextra -Werror -fPIC -std=$(C_STANDARD) -D_GNU_SOURCE -pthread \
    $(if $(filter 1,$(DEBUG)),-g -O0 -DDEBUG,$(RELEASE_OPT_FLAGS))
UNISTRING_CFLAGS := $(shell pkg-config --cflags libunistring 2>/dev/null)
UNISTRING_LIBS := $(shell pkg-config --libs libunistring 2>/dev/null)
SODIUM_CFLAGS := $(shell pkg-config --cflags libsodium 2>/dev/null)
SODIUM_LIBS := $(shell pkg-config --libs libsodium 2>/dev/null)
ifeq ($(ENABLE_UNISTRING),1)
CFLAGS += $(UNISTRING_CFLAGS) -DHAVE_UNISTRING
endif
CFLAGS += $(SODIUM_CFLAGS)
MARSCALC_MODULES := array computation diagnostic dictionary format number qcomplex qfloat string
MARSCALC_SUPPORT_SRCS := src/file/file_directory.c src/file/file_info.c src/file/file_ops.c \
    src/file/file_stream.c src/file/file_text.c
MARSCALC_SRCS := $(sort $(foreach module,$(MARSCALC_MODULES),$(wildcard src/$(module)/*.c)) $(MARSCALC_SUPPORT_SRCS))
MARSCALC_STYLE_OBJ := $(BUILD_DIR)/marscalc/format_numeric_style.o
MARSCALC_OBJS := $(filter-out $(BUILD_DIR)/format/format_numeric_style.o,$(MARSCALC_SRCS:src/%.c=$(BUILD_DIR)/%.o)) \
    $(MARSCALC_STYLE_OBJ)
MARSCALC_STATIC_LIB := $(BUILD_DIR)/libmarscalc.a
MARSCALC_LDLIBS := $(if $(filter 1,$(ENABLE_UNISTRING)),$(if $(strip $(UNISTRING_LIBS)),$(UNISTRING_LIBS),-lunistring)) \
    -lm -pthread -lmpfr -lmpc -lgmp $(if $(strip $(SODIUM_LIBS)),$(SODIUM_LIBS),-lsodium)
CALC_SOURCE_ID := $(strip $(shell cat SOURCE-REVISION 2>/dev/null))
export CALC_SOURCE_ID
DEPFLAGS = -MT $@ -MMD -MP -MF $(dir $@).deps/$(subst /,_,$*).d

.PHONY: all build-temporary check-calculator-native-deps test
all: calculator
build-temporary:
	@mkdir -p "$(TMPDIR)"

check-calculator-native-deps: | build-temporary
	@pkg-config --exists libsodium || { echo 'Install libsodium-dev and pkg-config.' >&2; exit 1; }

$(BUILD_DIR)/%.o: src/%.c Makefile | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/tools/mars_precision.o: tools/common/mars_precision.c tools/common/mars_precision.h | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(MARSCALC_STYLE_OBJ): src/format/format_numeric_style.c Makefile | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DMARS_FORMAT_NUMERIC_ONLY -c $< -o $@

$(MARSCALC_STATIC_LIB): $(MARSCALC_OBJS)
	@mkdir -p $(@D)
	$(RM) $@.tmp
	$(AR) $@.tmp $(MARSCALC_OBJS)
	mv -f $@.tmp $@

$(BUILD_DIR)/tools/generate_format_colours: tools/generate_format_colours.c $(MARSCALC_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(MARSCALC_STATIC_LIB) $(MARSCALC_LDLIBS) -o $@

.PHONY: regenerate-format-colours
regenerate-format-colours: $(BUILD_DIR)/tools/generate_format_colours
	"$<" src/format/format_colour_names.csv src/format/format_colour_table.c

include tools/mars_calc/Makefile

test: test_calculator_gui
-include $(shell find $(BUILD_DIR) -path '*/.deps/*.d' -type f 2>/dev/null)
