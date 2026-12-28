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
LIBDIR ?= $(PREFIX)/lib
DATADIR ?= $(PREFIX)/share
# Downloadable installers embed their numerical runtime; local full-tree builds default to shared linking.
CALC_LINK ?= static
# Downloadable source and installer builds never include the private server launcher.
override CALC_PHONE_SERVER := 0
ENABLE_UNISTRING ?= 1
INCLUDES := -I. -Iinclude -Isrc -Isrc/internal -Itools/common

# Library adapters share the exact-rational format facade without exposing private implementation headers.
$(BUILD_DIR)/format/format_mask_fraction.o: private INCLUDES += -Isrc/internal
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
include packaging/number.mk
MARSNUM_MODULES := array computation diagnostic dictionary format qcomplex qfloat string
MARSNUM_SUPPORT_SRCS := src/file/file_directory.c src/file/file_info.c src/file/file_ops.c \
    src/file/file_stream.c src/file/file_text.c
MARSNUM_SRCS := $(filter-out src/qfloat/qfloat_basic.c src/qfloat/qfloat_tables.c src/format/format_currency.c,$(sort $(foreach module,$(MARSNUM_MODULES),$(wildcard src/$(module)/*.c)) $(MARSNUM_SUPPORT_SRCS)))
MARSNUM_STYLE_OBJ := $(BUILD_DIR)/marsnum/format_numeric_style.o
MARSNUM_OBJS := $(filter-out $(BUILD_DIR)/format/format_numeric_style.o,$(MARSNUM_SRCS:src/%.c=$(BUILD_DIR)/%.o)) \
    $(MARSNUM_STYLE_OBJ) $(NUMBER_OBJECTS)
MARSNUM_STATIC_LIB := $(BUILD_DIR)/libmarsnum.a
MARSNUM_SHARED_LIB := $(BUILD_DIR)/libmarsnum.so
MARSNUM_SONAME := libmarsnum.so.0
MARSNUM_RUNTIME_LIB := $(BUILD_DIR)/$(MARSNUM_SONAME)
MARSNUM_LDLIBS := $(if $(filter 1,$(ENABLE_UNISTRING)),$(if $(strip $(UNISTRING_LIBS)),$(UNISTRING_LIBS),-lunistring)) \
    -lm -pthread $(if $(strip $(SODIUM_LIBS)),$(SODIUM_LIBS),-lsodium)
CALC_SOURCE_ID := $(strip $(shell cat SOURCE-REVISION 2>/dev/null))
export CALC_SOURCE_ID
DEPFLAGS = -MT $@ -MMD -MP -MF $(dir $@).deps/$(subst /,_,$*).d

.PHONY: all build-temporary check-marsnum-native-deps test marsnum-libs
all: calculator
marsnum-libs: $(MARSNUM_STATIC_LIB) $(MARSNUM_SHARED_LIB)
build-temporary:
	@mkdir -p "$(TMPDIR)"

check-marsnum-native-deps: | build-temporary
	@pkg-config --exists libsodium || { echo 'Install libsodium-dev and pkg-config.' >&2; exit 1; }

$(BUILD_DIR)/%.o: src/%.c Makefile | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(BUILD_DIR)/tools/mars_precision.o: tools/common/mars_precision.c tools/common/mars_precision.h | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(MARSNUM_STYLE_OBJ): src/format/format_numeric_style.c Makefile | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) -DMARS_FORMAT_NUMERIC_ONLY -c $< -o $@

$(MARSNUM_STATIC_LIB): Makefile $(NUMBER_LINK_SELECTION) $(MARSNUM_OBJS)
	@mkdir -p $(@D)
	$(RM) $@.tmp
	$(AR) $@.tmp $(MARSNUM_OBJS)
	mv -f $@.tmp $@

$(MARSNUM_SHARED_LIB): $(MARSNUM_RUNTIME_LIB)
	ln -sfn $(MARSNUM_SONAME) $@.tmp
	mv -Tf $@.tmp $@

$(MARSNUM_RUNTIME_LIB): Makefile $(NUMBER_LINK_SELECTION) $(MARSNUM_OBJS)
	@mkdir -p $(@D)
	$(CC) $(LDFLAGS) -shared -Wl,-z,defs -Wl,-soname,$(MARSNUM_SONAME) -o $@.tmp $(MARSNUM_OBJS) $(MARSNUM_LDLIBS)
	mv -f $@.tmp $@

$(BUILD_DIR)/tools/generate_format_colours: tools/generate_format_colours.c $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: regenerate-format-colours
regenerate-format-colours: $(BUILD_DIR)/tools/generate_format_colours
	"$<" src/format/format_colour_names.csv src/format/format_colour_table.c

include tools/mars_calc/Makefile

test: test_calculator_gui
-include $(shell find $(BUILD_DIR) -path '*/.deps/*.d' -type f 2>/dev/null)
