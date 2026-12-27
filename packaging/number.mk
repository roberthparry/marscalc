# Native numerical source selection shared by the main and calculator-only builds.
# These objects use the caller's ordinary dependency tracking and library link rules.
NUMBER_TARGET_MACHINE := $(shell $(CC) -dumpmachine)
NUMBER_X86_TARGET := $(if $(findstring linux,$(NUMBER_TARGET_MACHINE)),$(filter x86_64-%,$(NUMBER_TARGET_MACHINE)))
NUMBER_BACKEND ?= $(if $(NUMBER_X86_TARGET),x86_64,c)
NUMBER_BUILD_DIR ?= $(BUILD_DIR)/number/$(NUMBER_BACKEND)
NUMBER_ARCHIVE := $(abspath $(NUMBER_BUILD_DIR)/libnumber.a)
NUMBER_LINK_SELECTION := $(BUILD_DIR)/number/.link-selection
NUMBER_BUILD_RULES := $(firstword $(MAKEFILE_LIST)) packaging/number.mk
ASFLAGS ?= -g

ifeq ($(filter $(NUMBER_BACKEND),c x86_64),)
$(error NUMBER_BACKEND must be c or x86_64)
endif
ifeq ($(NUMBER_BACKEND),x86_64)
ifeq ($(NUMBER_X86_TARGET),)
$(error The numerical assembly backend requires Linux x86_64; use NUMBER_BACKEND=c)
endif
endif

NUMBER_ALL_C_SOURCES := $(wildcard src/number/*.c src/number/numz/*.c src/number/numq/*.c \
    src/number/numf/*.c src/number/numr/*.c src/number/numc/*.c)
NUMBER_C_SOURCES := $(filter-out %_x86_64.c %_c.c src/number/numz/numz_shift.c,$(NUMBER_ALL_C_SOURCES))
ifeq ($(NUMBER_BACKEND),x86_64)
NUMBER_C_SOURCES += $(filter %_x86_64.c,$(NUMBER_ALL_C_SOURCES))
NUMBER_ASM_SOURCES := $(wildcard src/number/*_x86_64.s src/number/numz/*_x86_64.s src/number/numf/*_x86_64.s)
else
NUMBER_C_SOURCES += $(filter %_c.c,$(NUMBER_ALL_C_SOURCES)) src/number/numz/numz_shift.c
NUMBER_ASM_SOURCES :=
endif
NUMBER_QFLOAT_SOURCES := src/qfloat/qfloat_basic.c src/qfloat/qfloat_tables.c
NUMBER_QFLOAT_OBJECTS := $(NUMBER_QFLOAT_SOURCES:src/%.c=$(NUMBER_BUILD_DIR)/%.o)
NUMBER_OBJECTS := $(patsubst src/number/%.c,$(NUMBER_BUILD_DIR)/%.o,$(NUMBER_C_SOURCES)) \
    $(patsubst src/number/%.s,$(NUMBER_BUILD_DIR)/%.o,$(NUMBER_ASM_SOURCES)) $(NUMBER_QFLOAT_OBJECTS)
NUMBER_CPPFLAGS := -Iinclude -Isrc -Isrc/internal -Isrc/number/internal -Isrc/number/numz/internal \
    -Isrc/number/numq/internal -Isrc/number/numf/internal -Isrc/number/numc/internal
NUMBER_CFLAGS := $(if $(filter 1,$(DEBUG)),$(CFLAGS),$(filter-out -O0 -O1 -O2 -Og,$(CFLAGS)) -O3)

# Preserve the native entry points and algorithm choices of the numerical kernels.
ifeq ($(NUMBER_BACKEND),x86_64)
$(NUMBER_BUILD_DIR)/number.o $(NUMBER_BUILD_DIR)/number_division.o $(NUMBER_BUILD_DIR)/number_sequences.o \
$(NUMBER_BUILD_DIR)/number_rational.o $(NUMBER_BUILD_DIR)/number_maths.o $(NUMBER_BUILD_DIR)/number_powers.o \
$(NUMBER_BUILD_DIR)/number_numeric.o: private NUMBER_CPPFLAGS += -DMARS_NUMBER_OWNED_ENTRY_NATIVE
$(NUMBER_BUILD_DIR)/number_bits.o: private NUMBER_CPPFLAGS += -DMARS_NUMBER_PUBLIC_SHIFT_NATIVE
$(NUMBER_BUILD_DIR)/number_integer.o $(NUMBER_BUILD_DIR)/number_conversion.o: private NUMBER_CPPFLAGS += \
    -DMARS_NUMBER_PRIMITIVE_CONVERSION_NATIVE
$(NUMBER_BUILD_DIR)/number_division.o: private NUMBER_CPPFLAGS += -DMARS_NUMBER_SHIFT_NATIVE
$(NUMBER_BUILD_DIR)/number_number_theory.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_SYMBOLS_NATIVE
$(NUMBER_BUILD_DIR)/number_probability.o: private NUMBER_CPPFLAGS += -DMARS_NUMBER_NORMAL_ENTRY_NATIVE
$(NUMBER_BUILD_DIR)/number_primitive.o $(NUMBER_BUILD_DIR)/number_primitive_kernels.o: private NUMBER_CPPFLAGS += -DMARS_NUMBER_PRIMITIVE_NATIVE
$(NUMBER_BUILD_DIR)/numf/numf.o: private NUMBER_CPPFLAGS += -DMARS_NUMF_PAIR_ROUND_NATIVE -DMARS_NUMF_INTEGRAL_NATIVE \
    -DMARS_NUMF_COPY_NATIVE
$(NUMBER_BUILD_DIR)/numf/numf_arithmetic.o: private NUMBER_CPPFLAGS += -DMARS_NUMF_PAIR_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_SHIFT_VALUE_NATIVE \
    -DMARS_NUMZ_BITS_VALUE_NATIVE -DMARS_NUMZ_SIGN_NATIVE -DMARS_NUMZ_PAIR_NATIVE -DMARS_NUMZ_EXACT_VALUE_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz_divide.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_EXACT_VALUE_NATIVE -DMARS_NUMZ_SHORT_DIVIDE_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz_bits.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_BITS_SIGNED_NATIVE -DMARS_NUMZ_BITS_POSITIVE_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz_multiply.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_UPPER_PRODUCT_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz_multiply_fft.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_MULTIPLY_FFT_NATIVE
$(NUMBER_BUILD_DIR)/numz/numz_root.o: private NUMBER_CPPFLAGS += -DMARS_NUMZ_QUAD_ESTIMATE_NATIVE
else
ifneq ($(NUMBER_X86_TARGET),)
$(NUMBER_BUILD_DIR)/numz/numz_bits.o: private NUMBER_CFLAGS += -falign-functions=64
endif
endif

$(NUMBER_BUILD_DIR)/%.o: src/number/%.c $(NUMBER_BUILD_RULES) | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CPPFLAGS) $(NUMBER_CPPFLAGS) $(NUMBER_CFLAGS) $(DEPFLAGS) -c $< -o $@

$(NUMBER_BUILD_DIR)/qfloat/%.o: src/qfloat/%.c $(NUMBER_BUILD_RULES) | build-temporary
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CPPFLAGS) $(NUMBER_CPPFLAGS) $(NUMBER_CFLAGS) $(DEPFLAGS) -c $< -o $@

$(NUMBER_BUILD_DIR)/%.o: src/number/%.s $(NUMBER_BUILD_RULES) | build-temporary
	@mkdir -p $(@D)
	$(CC) $(ASFLAGS) -c $< -o $@

# Changing back to an already compiled backend must still relink the public libraries.
.PHONY: number-link-selection
$(NUMBER_LINK_SELECTION): number-link-selection | build-temporary
	@mkdir -p $(@D)
	@printf '%s\n' '$(NUMBER_BACKEND)' '$(abspath $(NUMBER_BUILD_DIR))' > $@.tmp
	@if cmp -s $@.tmp $@; then $(RM) $@.tmp; else mv -f $@.tmp $@; fi

# Developer tests can request the numerical subset without rebuilding a separate implementation.
$(NUMBER_ARCHIVE): $(NUMBER_OBJECTS) $(NUMBER_BUILD_RULES)
	@mkdir -p $(@D)
	$(RM) $@.tmp
	$(AR) $@.tmp $(NUMBER_OBJECTS)
	mv -f $@.tmp $@
