# Standalone calculator commands delegate to the root library/build graph.
ifeq ($(abspath $(firstword $(MAKEFILE_LIST))),$(abspath $(lastword $(MAKEFILE_LIST))))
.DEFAULT_GOAL := all
MARS_ROOT := $(abspath $(dir $(lastword $(MAKEFILE_LIST)))/../..)
DEBUG ?= 0
.PHONY: all test run clean install-marscalc uninstall-marscalc package-marscalc release-marscalc check-marscalc-release \
    snap-marscalc check-marscalc-snap
all:
	+$(MAKE) --no-print-directory -C "$(MARS_ROOT)" DEBUG=$(DEBUG) calculator
test:
	+$(MAKE) --no-print-directory -j1 -C "$(MARS_ROOT)" DEBUG=$(DEBUG) test_calculator
run:
	+$(MAKE) --no-print-directory -C "$(MARS_ROOT)" DEBUG=$(DEBUG) calculator-run
clean:
	+$(MAKE) --no-print-directory -C "$(MARS_ROOT)" clean-calculator
install-marscalc uninstall-marscalc package-marscalc release-marscalc check-marscalc-release snap-marscalc check-marscalc-snap:
	+$(MAKE) --no-print-directory -C "$(MARS_ROOT)" DEBUG=$(DEBUG) $@
else
CALC_BUILD_DIR := tools/mars_calc/build/$(notdir $(BUILD_DIR))
CALC_SANITIZER_FLAGS ?=
CALC_MEMORY_BUILD_DIR := tools/mars_calc/build/asan
CALC_MEMORY_FLAGS := -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined
CALC_MEMORY_FONTCONFIG_DEBUG ?=
CALC_BIN := $(CALC_BUILD_DIR)/marscalc
CALC_LINK ?= shared
CALC_PHONE_SERVER ?= 1
ifneq ($(CALC_PHONE_SERVER),0)
ifneq ($(CALC_PHONE_SERVER),1)
$(error CALC_PHONE_SERVER must be 0 or 1)
endif
endif
CALC_FEATURE_SELECTION := $(CALC_BUILD_DIR)/.features
CALC_LINK_SELECTION := $(CALC_BUILD_DIR)/.runtime-link
ifeq ($(CALC_LINK),shared)
CALC_RUNTIME_LIB := $(MARSNUM_SHARED_LIB)
CALC_RUNTIME_LOCAL := $(CALC_BUILD_DIR)/$(MARSNUM_SONAME)
CALC_INSTALL_LIBDIR := $(shell realpath -m -s --relative-to="$(PREFIX)/bin" "$(LIBDIR)")
CALC_RUNTIME_RPATH := $$ORIGIN:$$ORIGIN/$(CALC_INSTALL_LIBDIR)
CALC_RUNTIME_FLAGS := -Wl,-rpath,'$(CALC_RUNTIME_RPATH)'
else ifeq ($(CALC_LINK),static)
CALC_RUNTIME_LIB := $(MARSNUM_STATIC_LIB)
else
$(error CALC_LINK must be shared or static)
endif
CALC_CORE_SRCS := tools/mars_calc/src/calc_angles.c tools/mars_calc/src/calc_annotations.c \
    tools/mars_calc/src/calc_catalog.c tools/mars_calc/src/calc_constants.c \
    tools/mars_calc/src/calc_engine.c tools/mars_calc/src/calc_history.c \
    tools/mars_calc/src/calc_format.c tools/mars_calc/src/calc_key_families.c \
    tools/mars_calc/src/calc_keypad.c tools/mars_calc/src/calc_layout.c \
    tools/mars_calc/src/calc_math.c tools/mars_calc/src/calc_practice.c tools/mars_calc/src/calc_practice_groups.c \
    tools/mars_calc/src/calc_tutorial.c \
    tools/mars_calc/src/calc_infix_tutorial.c \
    tools/mars_calc/src/calc_operations.c \
    tools/mars_calc/src/calc_parse.c tools/mars_calc/src/calc_preferences.c \
    tools/mars_calc/src/calc_session.c tools/mars_calc/src/calc_storage.c \
    tools/mars_calc/src/calc_replay.c \
    tools/mars_calc/src/calc_replay_storage.c tools/mars_calc/src/calc_values.c
CALC_GUI_SRCS := tools/mars_calc/src/calc_chooser.c tools/mars_calc/src/calc_desktop.c tools/mars_calc/src/calc_entry.c \
    tools/mars_calc/src/calc_fraction_entry.c \
    tools/mars_calc/src/calc_text_view.c \
    tools/mars_calc/src/calc_header.c \
    tools/mars_calc/src/calc_stack_grid.c tools/mars_calc/src/calc_display_scroll.c \
    tools/mars_calc/src/calc_display.c tools/mars_calc/src/calc_help.c tools/mars_calc/src/calc_help_credits.c \
    tools/mars_calc/src/calc_help_reference.c \
    tools/mars_calc/src/calc_help_topics.c tools/mars_calc/src/calc_help_sequence.c tools/mars_calc/src/calc_help_usage.c \
    tools/mars_calc/src/calc_help_formula.c tools/mars_calc/src/calc_icon.c \
    tools/mars_calc/src/calc_key_groups.c \
    tools/mars_calc/src/calc_main.c \
    tools/mars_calc/src/calc_smoke_entry.c \
    tools/mars_calc/src/calc_runtime.c tools/mars_calc/src/calc_settings.c tools/mars_calc/src/calc_shortcuts.c \
    tools/mars_calc/src/calc_skin.c tools/mars_calc/src/calc_sound.c tools/mars_calc/src/calc_sound_output.c \
    tools/mars_calc/src/calc_window.c
ifeq ($(CALC_PHONE_SERVER),1)
CALC_GUI_SRCS += tools/mars_calc/src/calc_remote.c
CALC_GUI_CPPFLAGS := -DMARS_CALC_PHONE_SERVER
CALC_GUI_REMOTE_CHECK := test_calculator_gui_remote
CALC_GUI_TOUCH_CHECK := test_calculator_gui_touch
endif
CALC_CORE_OBJS := $(patsubst tools/mars_calc/src/%.c,$(CALC_BUILD_DIR)/%.o,$(CALC_CORE_SRCS))
CALC_GUI_OBJS := $(patsubst tools/mars_calc/src/%.c,$(CALC_BUILD_DIR)/%.o,$(CALC_GUI_SRCS))
CALC_PRECISION_OBJ := $(BUILD_DIR)/tools/mars_precision.o
CALC_GTK_PKG_CONFIG ?= pkg-config
CALC_GTK_CFLAGS ?= $(shell $(CALC_GTK_PKG_CONFIG) --cflags gtk4 gio-unix-2.0 2>/dev/null)
CALC_GTK_LIBS ?= $(shell $(CALC_GTK_PKG_CONFIG) --libs gtk4 2>/dev/null)
CALC_ASSETS := $(CALC_BUILD_DIR)/assets
CALC_BUILD_ASSETS ?= $(abspath $(CALC_ASSETS))
CALC_INSTALLED_ASSETS := $(DATADIR)/mars/calculator
CALC_SHARED_ART := $(wildcard tools/mars_lab/assets/skins/*.svg)
CALC_PALETTES := tools/mars_lab/assets/css/theme.css tools/mars_lab/assets/css/skins.css
CALC_ICON := tools/mars_calc/assets/org.mars.marscalc.svg
CALC_DESKTOP := tools/mars_calc/assets/org.mars.marscalc.desktop
CALC_HEADERS := $(wildcard tools/mars_calc/include/*.h tools/mars_calc/src/*.h tools/mars_calc/internal/*.h) tools/common/mars_precision.h
CALC_TEST_DIR := $(if $(filter 1,$(BENCH_REFERENCE_TESTS)),$(BUILD_DIR)/bench/reference-tests/calculator,$(CALC_BUILD_DIR)/tests)
CALC_TEST_BIN := $(CALC_TEST_DIR)/test_calculator
CALC_TEST_SRCS := $(sort $(wildcard tools/mars_calc/tests/*.c))
CALC_TEST_OBJS := $(patsubst tools/mars_calc/tests/%.c,$(CALC_TEST_DIR)/%.o,$(CALC_TEST_SRCS))
CALC_TEST_SUPPORT_OBJ := $(CALC_BUILD_DIR)/calc_test_support.o
CALC_INCLUDES := -Itools/mars_calc/include -Itools/mars_calc/internal
CALC_TEST_HEADERS := $(wildcard tools/mars_calc/tests/*.h)
CALC_GUI_INPUT_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_settings_input
CALC_GUI_APPLICATION_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_application
CALC_GUI_RUNTIME_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_runtime
CALC_GUI_PANEL_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_panels
CALC_GUI_HELP_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_help
CALC_GUI_TOUCH_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_touch
CALC_GUI_SOUND_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_sound
CALC_GUI_SOUND_OUTPUT_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_sound_output
CALC_GUI_DISPLAY_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_display
CALC_GUI_REMOTE_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_remote
CALC_GUI_PHONE_COPY_TEST := $(CALC_BUILD_DIR)/tests/gui/test_calc_phone_copy
CALC_GUIDE_CAPTURE := $(CALC_BUILD_DIR)/tests/gui/capture_calc_guide
CALC_HELP_CAPTURE := $(CALC_BUILD_DIR)/tools/capture_calc_help
CALC_HELP_IMAGE := tools/mars_calc/assets/help-usage.png
CALC_CLICK_SOUND := tools/mars_calc/assets/button-tap.wav
CALC_HELP_OBJS := $(addprefix $(CALC_BUILD_DIR)/,calc_help.o calc_help_credits.o calc_help_reference.o calc_help_topics.o calc_fraction_entry.o \
    calc_help_sequence.o calc_help_usage.o calc_help_formula.o calc_header.o calc_icon.o calc_skin.o calc_settings.o)
CALC_SCREENSHOT_DIR ?= docs/images/marscalc
CALC_XVFB_RUN ?= xvfb-run
# Exercise the native desktop libraries rather than inherited editor Snap module and locale paths.
# Local fixtures need no remote-volume service; keep its asynchronous metadata writers out of temporary data.
CALC_VERIFY_ENV := env -u LOCPATH -u GIO_MODULE_DIR -u GIO_EXTRA_MODULES -u GTK_PATH -u GTK_EXE_PREFIX \
    -u GTK_DATA_PREFIX -u GDK_PIXBUF_MODULE_FILE -u GDK_PIXBUF_MODULEDIR -u GSK_RENDERER -u GDK_DISABLE

$(CALC_BUILD_DIR)/generate_calc_functions: tools/mars_calc/tools/generate_calc_functions.c \
    tools/mars_calc/internal/calc_keypad_internal.h tools/mars_calc/Makefile $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $< $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: regenerate-calculator-functions
regenerate-calculator-functions: $(CALC_BUILD_DIR)/generate_calc_functions
	$< tools/mars_calc/data/functions.txt tools/mars_calc/src/calc_catalog.c \
	    tools/mars_calc/data/keypad.txt tools/mars_calc/src/calc_keypad.c

# The calculator owns its headless example dependencies; the README runner consumes this manifest directly.
.PHONY: calculator-readme-inputs
calculator-readme-inputs: $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) $(MARSNUM_STATIC_LIB)
	@$(if $(strip $(CALC_README_INPUTS)),$(file >$(CALC_README_INPUTS),$(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS)),$(error CALC_README_INPUTS is required))

$(CALC_CORE_OBJS) $(CALC_GUI_OBJS) $(CALC_PRECISION_OBJ) $(CALC_TEST_OBJS) $(CALC_TEST_SUPPORT_OBJ): | build-temporary

.PHONY: marscalc calculator calculator-run check-calculator-deps check-marsnum-native-deps test_calculator clean-calculator \
    install-calculator uninstall-calculator install-marscalc uninstall-marscalc test_calculator_gui calculator-screenshots
marscalc: calculator
calculator: $(CALC_BIN)
calculator-run: calculator
	"$(CALC_BIN)"

# Development phone access is installed separately; ordinary builds and packages never depend on this host.
.PHONY: calculator-phone-server setup-marscalc-phone
ifeq ($(CALC_PHONE_SERVER),1)
CALC_PHONE_SERVER_BIN := $(CALC_BUILD_DIR)/marscalc-phone-server
CALC_PHONE_SERVER_SRCS := tools/mars_calc/development/calc_phone_control.c \
    tools/mars_calc/development/calc_phone_server.c
CALC_PHONE_CALCULATOR ?= $(HOME)/.local/bin/marscalc

$(CALC_PHONE_SERVER_BIN): $(CALC_PHONE_SERVER_SRCS) tools/mars_calc/development/calc_phone_internal.h \
    tools/mars_calc/Makefile $(STATIC_LIB) $(MARSNUM_SHARED_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) -Itools/mars_calc/development \
	    $(shell pkg-config --cflags gio-unix-2.0 gdk-pixbuf-2.0) $(CALC_PHONE_SERVER_SRCS) \
	    -L$(BUILD_DIR) -lmarsnum $(STATIC_LIB) $(MARSNUM_LDLIBS) \
	    $(shell pkg-config --libs gio-unix-2.0 gdk-pixbuf-2.0) \
	    -Wl,-rpath,'$$ORIGIN:$$ORIGIN/../lib:$(abspath $(BUILD_DIR))' -o $@

calculator-phone-server: $(CALC_PHONE_SERVER_BIN)

setup-marscalc-phone: $(CALC_PHONE_SERVER_BIN)
	"$(CALC_PHONE_SERVER_BIN)" install "$(abspath tools/mars_calc/web/calc_remote.html)" \
	    "$(abspath $(CALC_ICON))" "$(CALC_PHONE_CALCULATOR)"
else
calculator-phone-server setup-marscalc-phone:
	@printf '%s\n' 'Phone-server installation is unavailable in distribution builds.' >&2
	@exit 1
endif

.PHONY: package-marscalc
package-marscalc:
	+$(MAKE) --no-print-directory -f packaging/marscalc/Makefile package

SOURCE_VERSION ?= 0.1.0
SOURCE_PACKAGE_DIR ?= $(abspath build/packages/marscalc)

# Keep unpublished rebuilds under the same version and filenames; change only for an explicitly requested release.
CALC_SNAP_VERSION ?= 0.1.0-snap
CALC_SNAP_DIR ?= $(abspath build/packages/marscalc-snap)
CALC_SNAP_ROOT ?= $(abspath third_party/marscalc-release-work.tmp/ubuntu24)
CALC_SNAP_BASE ?= /snap/core24/current
CALC_SNAP_EXPORTER := $(abspath $(BUILD_DIR)/tools/package_marscalc_source)
CALC_SNAP_SRCS := tools/mars_calc/tools/package_marscalc_snap.c tools/mars_calc/tools/package_marscalc_snap_stage.c \
    tools/mars_calc/tools/release_marscalc_process.c
CALC_SNAP_TOOL := $(BUILD_DIR)/tools/package_marscalc_snap
CALC_PROCESS_SRC := src/process/process.c
export CALC_SNAP_VERSION CALC_SNAP_DIR CALC_SNAP_ROOT CALC_SNAP_BASE CALC_SNAP_EXPORTER

$(CALC_SNAP_TOOL): $(CALC_SNAP_SRCS) tools/mars_calc/internal/package_marscalc_snap_internal.h \
    tools/mars_calc/internal/release_marscalc_internal.h \
    src/file/file_hash.c $(CALC_PROCESS_SRC) include/process-t.h $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_SNAP_SRCS) src/file/file_hash.c $(CALC_PROCESS_SRC) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: snap-marscalc check-marscalc-snap
snap-marscalc: $(CALC_SNAP_TOOL) $(BUILD_DIR)/tools/package_marscalc_source test_marscalc_release
	"$(CALC_SNAP_TOOL)"

check-marscalc-snap: $(CALC_SNAP_TOOL)
	"$(CALC_SNAP_TOOL)" --check

CALC_RELEASE_VERSION ?= $(SOURCE_VERSION)
CALC_RELEASE_REVISION ?= 1
CALC_RELEASE_DIR ?= $(abspath build/releases/marscalc-$(CALC_RELEASE_VERSION))
CALC_RELEASE_WORK ?= $(abspath third_party/marscalc-release-work.tmp/automated)
CALC_RELEASE_24_ROOT ?= $(abspath third_party/marscalc-release-work.tmp/ubuntu24)
CALC_RELEASE_26_ROOT ?= $(abspath third_party/marscalc-release-work.tmp/ubuntu26)
CALC_RELEASE_26_BUILD_ROOT ?=
CALC_RELEASE_JOBS ?= 2
CALC_RELEASE_EPOCH ?= $(if $(SOURCE_DATE_EPOCH),$(SOURCE_DATE_EPOCH),$(shell git log -1 --format=%ct 2>/dev/null || printf 0))
CALC_RELEASE_EXPORTER := $(abspath $(BUILD_DIR)/tools/package_marscalc_source)
CALC_RELEASE_SRCS := tools/mars_calc/tools/release_marscalc.c tools/mars_calc/tools/release_marscalc_process.c
CALC_RELEASE_TOOL := $(BUILD_DIR)/tools/release_marscalc
export CALC_RELEASE_VERSION CALC_RELEASE_REVISION CALC_RELEASE_DIR CALC_RELEASE_WORK CALC_RELEASE_24_ROOT
export CALC_RELEASE_26_ROOT CALC_RELEASE_26_BUILD_ROOT CALC_RELEASE_JOBS CALC_RELEASE_EPOCH CALC_RELEASE_EXPORTER

$(CALC_RELEASE_TOOL): $(CALC_RELEASE_SRCS) tools/mars_calc/internal/release_marscalc_internal.h \
    src/file/file_hash.c $(CALC_PROCESS_SRC) include/process-t.h $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_RELEASE_SRCS) src/file/file_hash.c $(CALC_PROCESS_SRC) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: release-marscalc check-marscalc-release
release-marscalc: $(CALC_RELEASE_TOOL) $(BUILD_DIR)/tools/package_marscalc_source test_marscalc_release
	"$(CALC_RELEASE_TOOL)"

check-marscalc-release: $(CALC_RELEASE_TOOL)
	"$(CALC_RELEASE_TOOL)" --check

$(BUILD_DIR)/tools/test_release_marscalc: tools/mars_calc/tests/packaging/test_release_marscalc.c \
    tools/mars_calc/tools/release_marscalc_process.c tools/mars_calc/internal/release_marscalc_internal.h \
    $(CALC_PROCESS_SRC) include/process-t.h $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $< tools/mars_calc/tools/release_marscalc_process.c \
	    $(CALC_PROCESS_SRC) $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: test_marscalc_release
test_marscalc_release: $(BUILD_DIR)/tools/test_release_marscalc $(CALC_RELEASE_TOOL)
	"$(BUILD_DIR)/tools/test_release_marscalc" "$(abspath $(CALC_RELEASE_TOOL))"

$(BUILD_DIR)/tools/package_marscalc_source: tools/mars_calc/tools/package_marscalc_source.c \
    src/file/file_hash.c $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $< src/file/file_hash.c $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: source-marscalc
source-marscalc: $(BUILD_DIR)/tools/package_marscalc_source
	@set -eu; mkdir -p "$(SOURCE_PACKAGE_DIR)"; \
	    source_work=$$(mktemp -d "$(SOURCE_PACKAGE_DIR)/.source.XXXXXX"); \
	    trap 'rm -rf "$$source_work"' EXIT; \
	    source_name="marscalc-$(SOURCE_VERSION)"; \
	    "$<" "$$source_work/$$source_name" "$(SOURCE_VERSION)"; \
	    source_epoch=$${SOURCE_DATE_EPOCH:-$$(git log -1 --format=%ct 2>/dev/null || printf 0)}; \
	    tar --sort=name --mtime="@$$source_epoch" --owner=0 --group=0 --numeric-owner \
	        --mode='u+rwX,go+rX,go-w' -cJf "$$source_work/$$source_name.tar.xz" -C "$$source_work" "$$source_name"; \
	    mv -f "$$source_work/$$source_name.tar.xz" "$(SOURCE_PACKAGE_DIR)/$$source_name.tar.xz"; \
	    printf 'Source archive: %s/%s.tar.xz\n' "$(SOURCE_PACKAGE_DIR)" "$$source_name"

# Check development files only when compiling or linking the GUI, never when installing an up-to-date build.
check-calculator-deps:
	@if ! $(CALC_GTK_PKG_CONFIG) --atleast-version=4.12 gtk4; then \
	    printf '%s\n' 'The native calculator requires GTK 4.12 or newer development files.' \
	        'On Ubuntu: sudo apt install libgtk-4-dev' >&2; exit 1; \
	fi

$(CALC_CORE_OBJS) $(CALC_TEST_SUPPORT_OBJ): $(CALC_BUILD_DIR)/%.o: tools/mars_calc/src/%.c $(CALC_HEADERS) tools/mars_calc/Makefile
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(CALC_SANITIZER_FLAGS) $(DEPFLAGS) $(INCLUDES) $(CALC_INCLUDES) -c $< -o $@

$(CALC_GUI_OBJS): $(CALC_BUILD_DIR)/%.o: tools/mars_calc/src/%.c $(CALC_HEADERS) tools/mars_calc/Makefile $(CALC_FEATURE_SELECTION)
	+@$(MAKE) --no-print-directory check-calculator-deps
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(CALC_GUI_CPPFLAGS) $(CALC_SANITIZER_FLAGS) $(DEPFLAGS) $(INCLUDES) $(CALC_GTK_CFLAGS) $(CALC_INCLUDES) \
	    -DCALC_BUILD_ASSETS='"$(CALC_BUILD_ASSETS)"' \
    -DCALC_INSTALLED_ASSETS='"$(CALC_INSTALLED_ASSETS)"' -I$(CALC_BUILD_DIR) -c $< -o $@

.PHONY: calculator-build-id
calculator-build-id:

# A source distribution supplies its manifest-derived identity without relying on a parent Git checkout.
export CALC_SOURCE_ID

# Keep the compiled identity current without rebuilding unchanged objects on every Make invocation.
$(CALC_BUILD_DIR)/calc_build.h: calculator-build-id
	@mkdir -p $(@D)
	@set -eu; calc_revision="$${CALC_SOURCE_ID:-}"; \
	    if [ -n "$$calc_revision" ]; then \
	        case "$$calc_revision" in *[!A-Za-z0-9._+~-]*) echo 'Invalid calculator source identity.' >&2; exit 1 ;; esac; \
	    else \
	        calc_revision=$$(git rev-parse --short=12 HEAD 2>/dev/null || printf development); \
	        case "$$calc_revision" in ''|*[!0-9a-f]*) calc_revision=development ;; esac; \
	        if ! git diff --quiet HEAD -- 2>/dev/null; then calc_revision="$$calc_revision-modified"; fi; \
	    fi; \
	    { printf '%s\n' '/** @file calc_build.h @brief Generated calculator build identity. */' \
	        '#ifndef MARS_CALC_INTERNAL_ACCESS' '#error "Calculator implementation access required"' '#endif' \
	        '#ifndef MARS_CALC_BUILD_H' '#define MARS_CALC_BUILD_H'; \
	      printf '%s\n' '/** @brief Git revision or manifest-derived release snapshot identity. */'; \
	      printf '#define CALC_BUILD_ID "%s"\n' "$$calc_revision"; printf '%s\n' '#endif'; } > "$@.tmp"; \
	    if cmp -s "$@.tmp" "$@"; then rm "$@.tmp"; else mv "$@.tmp" "$@"; fi

$(CALC_BUILD_DIR)/calc_help.o: $(CALC_BUILD_DIR)/calc_build.h

$(CALC_PRECISION_OBJ): tools/common/mars_precision.h

$(CALC_BUILD_DIR)/tools/generate_calc_click: tools/mars_calc/tools/generate_calc_click.c $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@

.PHONY: calculator-click-sound
calculator-click-sound: $(CALC_BUILD_DIR)/tools/generate_calc_click
	"$<" "$(CALC_CLICK_SOUND)"

$(CALC_ASSETS)/.ready: $(CALC_SHARED_ART) $(CALC_PALETTES) $(CALC_ICON) $(CALC_DESKTOP) $(CALC_HELP_IMAGE) $(CALC_CLICK_SOUND) tools/mars_calc/assets/calculator.css tools/mars_calc/Makefile
	@mkdir -p $(CALC_ASSETS)/css $(CALC_ASSETS)/skins
	$(INSTALL) -m 644 $(CALC_PALETTES) $(CALC_ASSETS)/css/
	$(INSTALL) -m 644 $(CALC_SHARED_ART) $(CALC_ASSETS)/skins/
	$(INSTALL) -m 644 tools/mars_calc/assets/calculator.css $(CALC_ASSETS)/
	$(INSTALL) -m 644 $(CALC_HELP_IMAGE) $(CALC_ASSETS)/
	$(INSTALL) -m 644 $(CALC_CLICK_SOUND) $(CALC_ASSETS)/
	$(INSTALL) -m 644 $(CALC_ICON) $(CALC_ASSETS)/
	$(INSTALL) -m 644 $(CALC_DESKTOP) $(CALC_ASSETS)/
	@touch $@

.PHONY: calculator-link-selection
calculator-link-selection:

.PHONY: calculator-feature-selection
calculator-feature-selection:

$(CALC_FEATURE_SELECTION): calculator-feature-selection
	@mkdir -p $(@D)
	@printf '%s\n' 'phone_server=$(CALC_PHONE_SERVER)' > $@.tmp
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else mv -f $@.tmp $@; fi

$(CALC_LINK_SELECTION): calculator-link-selection
	@mkdir -p $(@D)
	@printf '%s\n' '$(CALC_LINK)' '$(CALC_RUNTIME_RPATH)' > $@.tmp
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else mv -f $@.tmp $@; fi

ifeq ($(CALC_LINK),shared)
$(CALC_RUNTIME_LOCAL): $(MARSNUM_RUNTIME_LIB)
	@mkdir -p $(@D)
	ln -sfr "$(MARSNUM_RUNTIME_LIB)" "$@.tmp"
	mv -Tf "$@.tmp" "$@"
endif

$(CALC_BIN): $(CALC_CORE_OBJS) $(CALC_GUI_OBJS) $(CALC_PRECISION_OBJ) $(CALC_RUNTIME_LIB) $(CALC_RUNTIME_LOCAL) $(CALC_LINK_SELECTION) $(CALC_ASSETS)/.ready tools/mars_calc/Makefile
	+@$(MAKE) --no-print-directory check-calculator-deps
	$(CC) $(LDFLAGS) $(CALC_SANITIZER_FLAGS) $(CALC_RUNTIME_FLAGS) -o $@.tmp $(CALC_CORE_OBJS) $(CALC_GUI_OBJS) $(CALC_PRECISION_OBJ) $(CALC_RUNTIME_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -ldl
	mv -f $@.tmp $@

$(CALC_TEST_DIR)/%.o: tools/mars_calc/tests/%.c $(CALC_HEADERS) $(CALC_TEST_HEADERS) $(TEST_SHARED_HEADERS) tools/mars_calc/Makefile
	@mkdir -p $(@D) $(@D)/.deps
	$(CC) $(CFLAGS) $(DEPFLAGS) $(INCLUDES) $(CALC_INCLUDES) -Itools/mars_calc/tests -c $< -o $@

# The shared harness uses full file/database support; the GUI itself links only libmarsnum.
$(CALC_TEST_BIN): $(CALC_TEST_OBJS) $(CALC_TEST_SUPPORT_OBJ) $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) $(TEST_COMMON_HELPER_OBJS) $(STATIC_LIB)
	$(CC) $(LDFLAGS) -Wl,--wrap=fsync,--wrap=rename,--wrap=fwrite,--wrap=fclose,--wrap=fchmodat -o $@ \
	    $(CALC_TEST_OBJS) $(CALC_TEST_SUPPORT_OBJ) $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) $(TEST_COMMON_HELPER_OBJS) $(STATIC_LIB) $(LDLIBS) $(if $(filter 1,$(BENCH_REFERENCE_TESTS)),$(REFERENCE_LDLIBS))

$(CALC_GUI_INPUT_TEST): tools/mars_calc/tests/gui/test_calc_settings_input.c $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) \
    $(MARSNUM_STATIC_LIB) $(CALC_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(shell pkg-config --cflags x11 gio-unix-2.0) $< \
	    $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) -o $@ \
	    $(shell pkg-config --libs x11 gio-unix-2.0) -ldl

$(CALC_GUI_APPLICATION_TEST): tools/mars_calc/tests/gui/test_calc_application.c $(CALC_CORE_OBJS) \
    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
    $(MARSNUM_STATIC_LIB) $(CALC_HEADERS) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< $(CALC_CORE_OBJS) \
	    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) $(shell pkg-config --libs x11) -o $@

$(CALC_GUI_PHONE_COPY_TEST): tools/mars_calc/tests/gui/test_calc_phone_copy.c $(CALC_CORE_OBJS) \
    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
    $(MARSNUM_STATIC_LIB) $(CALC_HEADERS) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< $(CALC_CORE_OBJS) \
	    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -o $@

.PHONY: test_calculator_gui_phone_copy
test_calculator_gui_phone_copy: $(CALC_GUI_PHONE_COPY_TEST)
	@set -eu; calc_copy_dir=$$(mktemp -d); trap 'rm -rf "$$calc_copy_dir"' EXIT; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    MARS_CALCULATOR_LAYOUT=phone MARS_CALCULATOR_PHONE_ID=org.mars.marscalc.CopyFixture \
	    XDG_DATA_HOME="$$calc_copy_dir/share" XDG_CACHE_HOME="$$calc_copy_dir/cache" \
	    MARS_CALCULATOR_CONFIG="$$calc_copy_dir/preferences.conf" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x1000x24 -nolisten tcp' "$(CALC_GUI_PHONE_COPY_TEST)"

$(CALC_GUI_RUNTIME_TEST): tools/mars_calc/tests/gui/test_calc_runtime.c $(CALC_BUILD_DIR)/calc_runtime.o \
    tools/mars_calc/internal/calc_application_internal.h
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< $(CALC_BUILD_DIR)/calc_runtime.o \
	    $(CALC_GTK_LIBS) -o $@

.PHONY: test_calculator_gui_runtime
test_calculator_gui_runtime: $(CALC_GUI_RUNTIME_TEST)
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_RUNTIME_TEST)"

$(CALC_GUI_PANEL_TEST): tools/mars_calc/tests/gui/test_calc_panels.c $(CALC_CORE_OBJS) \
    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
    $(MARSNUM_STATIC_LIB) $(CALC_HEADERS) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< $(CALC_CORE_OBJS) \
	    $(filter-out $(CALC_BUILD_DIR)/calc_main.o,$(CALC_GUI_OBJS)) $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -ldl -o $@

ifeq ($(CALC_PHONE_SERVER),1)
$(CALC_GUI_REMOTE_TEST): tools/mars_calc/tests/gui/test_calc_remote.c $(CALC_BUILD_DIR)/calc_remote.o \
    $(CALC_BUILD_DIR)/calc_header.o $(MARSNUM_STATIC_LIB) $(CALC_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< \
	    $(CALC_BUILD_DIR)/calc_remote.o $(CALC_BUILD_DIR)/calc_header.o \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -o $@

.PHONY: test_calculator_gui_remote
test_calculator_gui_remote: $(CALC_GUI_REMOTE_TEST)
	@set -eu; calc_remote_dir=$$(mktemp -d); \
	    trap 'rm -rf "$$calc_remote_dir"' EXIT; \
	    mkdir -p "$$calc_remote_dir/marscalc"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none G_DEBUG=fatal-warnings \
	    GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan MARS_CALCULATOR_PHONE_START="$$calc_remote_dir/launcher ; literal" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 800x600x24 -nolisten tcp' \
	    "$(CALC_GUI_REMOTE_TEST)" "$$calc_remote_dir/launcher ; literal"; \
	    $(CALC_VERIFY_ENV) -u MARS_CALCULATOR_PHONE_START GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none \
	    G_DEBUG=fatal-warnings GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan XDG_CONFIG_HOME="$$calc_remote_dir" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 800x600x24 -nolisten tcp' \
	    "$(CALC_GUI_REMOTE_TEST)" "$$calc_remote_dir/marscalc/phone-server-start"
else
.PHONY: test_calculator_gui_remote
test_calculator_gui_remote:
	@printf '%s\n' 'Phone server launcher is excluded from this build.'
endif

# This optional real-input fixture owns one virtual display and never changes the user's preferences.
$(CALC_GUI_HELP_TEST): tools/mars_calc/tests/gui/test_calc_help.c $(CALC_CORE_OBJS) $(CALC_HELP_OBJS) \
    $(CALC_HEADERS) $(MARSNUM_STATIC_LIB) $(CALC_PRECISION_OBJ) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< \
	    $(CALC_CORE_OBJS) $(CALC_HELP_OBJS) \
	    $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -o $@

ifeq ($(CALC_PHONE_SERVER),1)
$(CALC_GUI_TOUCH_TEST): tools/mars_calc/tests/gui/test_calc_touch.c $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_GTK_CFLAGS) $< $(MARSNUM_STATIC_LIB) \
	    $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -ldl -o $@

.PHONY: test_calculator_gui_touch
test_calculator_gui_touch: $(CALC_GUI_TOUCH_TEST)
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_touch_fixture.js; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_viewport_fixture.js --viewport; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_version_fixture.js --version; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_layout_fixture.js --layout; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_transport_fixture.js --transport; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_clipboard_fixture.js --clipboard; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_keyboard_fixture.js --keyboard; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
	@$(CALC_VERIFY_ENV) "$(CALC_GUI_TOUCH_TEST)" tools/mars_calc/web/calc_remote.html \
	    tools/mars_calc/tests/gui/calc_theme_fixture.js --theme; result=$$?; \
	if [ "$$result" -ne 77 ]; then exit "$$result"; fi
else
.PHONY: test_calculator_gui_touch
test_calculator_gui_touch:
	@printf '%s\n' 'Served touch viewer checks are excluded from this build.'
endif

$(CALC_HELP_CAPTURE): tools/mars_calc/tools/capture_calc_help.c $(CALC_CORE_OBJS) $(CALC_HELP_OBJS) \
    $(CALC_HEADERS) $(MARSNUM_STATIC_LIB) $(CALC_PRECISION_OBJ) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $< \
	    $(CALC_CORE_OBJS) $(CALC_HELP_OBJS) $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -o $@

$(CALC_GUI_SOUND_TEST): tools/mars_calc/tests/gui/test_calc_sound.c $(CALC_BUILD_DIR)/calc_sound.o \
    $(CALC_HEADERS) $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) -Itools/mars_calc/src $(CALC_GTK_CFLAGS) $< $(CALC_BUILD_DIR)/calc_sound.o \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) -o $@

$(CALC_GUI_SOUND_OUTPUT_TEST): tools/mars_calc/tests/gui/test_calc_sound_output.c \
    $(CALC_BUILD_DIR)/calc_sound_output.o $(CALC_HEADERS)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(CALC_INCLUDES) -Itools/mars_calc/src $(CALC_GTK_CFLAGS) $< \
	    $(CALC_BUILD_DIR)/calc_sound_output.o -Wl,--wrap=dlopen,--wrap=dlsym,--wrap=dlclose \
	    -Wl,--wrap=g_timeout_add,--wrap=g_timeout_add_seconds,--wrap=g_source_remove $(CALC_GTK_LIBS) -o $@

$(CALC_GUI_DISPLAY_TEST): tools/mars_calc/tests/gui/test_calc_display.c $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) \
    $(addprefix $(CALC_BUILD_DIR)/,calc_display.o calc_display_scroll.o calc_text_view.o calc_stack_grid.o calc_entry.o calc_fraction_entry.o calc_skin.o calc_header.o) \
    $(CALC_HEADERS) $(MARSNUM_STATIC_LIB) $(CALC_ASSETS)/.ready
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) -Itools/mars_calc/src $(CALC_GTK_CFLAGS) $< \
	    $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) \
    $(addprefix $(CALC_BUILD_DIR)/,calc_display.o calc_display_scroll.o calc_text_view.o calc_stack_grid.o calc_entry.o calc_fraction_entry.o calc_skin.o calc_header.o) \
	    -Wl,--wrap=gtk_event_controller_get_current_event_state \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) $(shell pkg-config --libs x11) -ldl -o $@

.PHONY: calculator-help-image
calculator-help-image: $(CALC_HELP_CAPTURE)
	@env -u LOCPATH -u GIO_MODULE_DIR -u GIO_EXTRA_MODULES -u GTK_PATH -u GTK_EXE_PREFIX -u GTK_DATA_PREFIX \
	    -u GDK_PIXBUF_MODULE_FILE -u GDK_PIXBUF_MODULEDIR \
	    GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' \
	    "$(CALC_HELP_CAPTURE)" "$(abspath $(CALC_ASSETS))" "$(abspath $(CALC_HELP_IMAGE))"
	$(INSTALL) -m 644 $(CALC_HELP_IMAGE) $(CALC_ASSETS)/
	$(INSTALL) -m 644 $(CALC_HELP_IMAGE) docs/images/marscalc/help.png

.PHONY: calculator-shortcuts-image
calculator-shortcuts-image: $(CALC_HELP_CAPTURE)
	@env -u LOCPATH -u GIO_MODULE_DIR -u GIO_EXTRA_MODULES -u GTK_PATH -u GTK_EXE_PREFIX -u GTK_DATA_PREFIX \
	    -u GDK_PIXBUF_MODULE_FILE -u GDK_PIXBUF_MODULEDIR \
	    GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x1800x24 -nolisten tcp' \
	    "$(CALC_HELP_CAPTURE)" "$(abspath $(CALC_ASSETS))" "$(abspath $(CALC_SCREENSHOT_DIR))/shortcuts.png" shortcuts

.PHONY: calculator-about-image
calculator-about-image: $(CALC_HELP_CAPTURE)
	@env -u LOCPATH -u GIO_MODULE_DIR -u GIO_EXTRA_MODULES -u GTK_PATH -u GTK_EXE_PREFIX -u GTK_DATA_PREFIX \
	    -u GDK_PIXBUF_MODULE_FILE -u GDK_PIXBUF_MODULEDIR \
	    GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' \
	    "$(CALC_HELP_CAPTURE)" "$(abspath $(CALC_ASSETS))" "$(abspath $(CALC_SCREENSHOT_DIR))/about.png" about

.PHONY: calculator-infix-image calculator-infix-square-image
calculator-infix-image calculator-infix-square-image: $(CALC_HELP_CAPTURE)
	@env -u LOCPATH -u GIO_MODULE_DIR -u GIO_EXTRA_MODULES -u GTK_PATH -u GTK_EXE_PREFIX -u GTK_DATA_PREFIX \
	    -u GDK_PIXBUF_MODULE_FILE -u GDK_PIXBUF_MODULEDIR \
	    GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x1300x24 -nolisten tcp' \
	    "$(CALC_HELP_CAPTURE)" "$(abspath $(CALC_ASSETS))" \
	    "$(abspath $(CALC_SCREENSHOT_DIR))/$(if $(filter calculator-infix-square-image,$@),infix_square,infix-entry).png" \
	    $(if $(filter calculator-infix-square-image,$@),entry-square,entry)

# A private D-Bus session also needs a private runtime directory to isolate activated desktop portals.
test_calculator_gui: calculator $(CALC_GUI_INPUT_TEST) $(CALC_GUI_APPLICATION_TEST) $(CALC_GUI_HELP_TEST) $(CALC_GUI_SOUND_TEST) \
    $(CALC_GUI_SOUND_OUTPUT_TEST) $(CALC_GUI_DISPLAY_TEST) $(CALC_GUI_REMOTE_CHECK) $(CALC_GUI_TOUCH_CHECK) \
    $(CALC_GUI_RUNTIME_TEST) $(CALC_GUI_PANEL_TEST) test_calculator_gui_phone_copy
	@set -eu; calc_gui_dir=$$(mktemp -d); \
	    trap 'rm -rf "$$calc_gui_dir"' EXIT; \
	    $(INSTALL) -d "$$calc_gui_dir/share/applications"; \
	    $(INSTALL) -d -m 700 "$$calc_gui_dir/runtime"; \
	    $(INSTALL) -m 644 $(CALC_DESKTOP) "$$calc_gui_dir/share/applications/"; \
	    $(CALC_VERIFY_ENV) "$(CALC_GUI_RUNTIME_TEST)"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    MARS_CALCULATOR_CONFIG="$$calc_gui_dir/panels.conf" \
	    XDG_DATA_HOME="$$calc_gui_dir/share" XDG_CACHE_HOME="$$calc_gui_dir/cache" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' "$(CALC_GUI_PANEL_TEST)"; \
	    "$(CALC_GUI_SOUND_OUTPUT_TEST)"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 400x300x24 -nolisten tcp' "$(CALC_GUI_SOUND_TEST)" "$(abspath $(CALC_ASSETS))"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' "$(CALC_GUI_DISPLAY_TEST)" "$(abspath $(CALC_ASSETS))"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' "$(CALC_GUI_HELP_TEST)" "$(abspath $(CALC_ASSETS))"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GDK_SCALE=1 GDK_DPI_SCALE=1 \
	    XDG_DATA_HOME="$$calc_gui_dir/share" \
	    PATH="$(abspath $(CALC_BUILD_DIR)):$$PATH" \
	    MARS_CALCULATOR_CONFIG="$$calc_gui_dir/preferences.conf" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1024x1200x24 -nolisten tcp' \
	    "$(CALC_GUI_INPUT_TEST)" "$(abspath $(CALC_GUI_APPLICATION_TEST))"; \
	    $(CALC_VERIFY_ENV) -u MARS_CALCULATOR_CONFIG GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none \
	    XDG_RUNTIME_DIR="$$calc_gui_dir/runtime" XDG_CACHE_HOME="$$calc_gui_dir/cache" \
	    XDG_CONFIG_HOME="$$calc_gui_dir/single-instance" \
	    XDG_DATA_HOME="$$calc_gui_dir/share" PATH="$(abspath $(CALC_BUILD_DIR)):$$PATH" \
	    dbus-run-session --config-file tools/mars_calc/tests/gui/session-bus.conf -- \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1024x1200x24 -nolisten tcp' \
	    "$(CALC_GUI_INPUT_TEST)" "$(abspath $(CALC_GUI_APPLICATION_TEST))" --single-instance

.PHONY: test_calculator_gui_private_storage
test_calculator_gui_private_storage: calculator $(CALC_GUI_INPUT_TEST) $(CALC_GUI_APPLICATION_TEST)
	@set -eu; calc_private_root=$$(mktemp -d); \
	    trap 'chmod 700 "$$calc_private_root"; rm -rf "$$calc_private_root"' EXIT; \
	    $(INSTALL) -d -m 700 "$$calc_private_root/private" "$$calc_private_root/share/applications"; \
	    $(INSTALL) -m 644 $(CALC_DESKTOP) "$$calc_private_root/share/applications/"; \
	    chmod 100 "$$calc_private_root"; \
	    test ! -r "$$calc_private_root"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GDK_SCALE=1 GDK_DPI_SCALE=1 \
	    GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    XDG_DATA_HOME="$$calc_private_root/share" PATH="$(abspath $(CALC_BUILD_DIR)):$$PATH" \
	    MARS_CALCULATOR_CONFIG="$$calc_private_root/private/preferences.conf" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1024x1200x24 -nolisten tcp' \
	    "$(CALC_GUI_INPUT_TEST)" "$(abspath $(CALC_GUI_APPLICATION_TEST))" --private-storage

.PHONY: test_calculator_gui_help
test_calculator_gui_help: $(CALC_GUI_HELP_TEST) $(CALC_ASSETS)/.ready
	@$(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' \
	    "$(CALC_GUI_HELP_TEST)" "$(abspath $(CALC_ASSETS))"

.PHONY: test_calculator_gui_display
test_calculator_gui_display: $(CALC_GUI_DISPLAY_TEST) $(CALC_ASSETS)/.ready
	@$(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' \
	    "$(CALC_GUI_DISPLAY_TEST)" "$(abspath $(CALC_ASSETS))"

.PHONY: memtest_calculator_gui
# Keep instrumentation separate from the installed release and retain only the latest reports.
memtest_calculator_gui:
	+$(MAKE) --no-print-directory -j1 calculator CALC_BUILD_DIR=$(CALC_MEMORY_BUILD_DIR) \
	    CALC_SANITIZER_FLAGS='$(CALC_MEMORY_FLAGS)'
	@mkdir -p $(CALC_MEMORY_BUILD_DIR)/tests
	$(CC) $(CALC_MEMORY_FLAGS) $(CALC_GTK_CFLAGS) tools/mars_calc/tests/gui/test_calc_gtk_baseline.c \
	    -o $(CALC_MEMORY_BUILD_DIR)/tests/test_calc_gtk_baseline $(CALC_GTK_LIBS)
	@set -eu; calc_memory_dir=$$(mktemp -d); rc=0; calc_memory_libraries=; \
	    trap 'rm -rf "$$calc_memory_dir"' EXIT; \
	    if [ -n "$(CALC_MEMORY_FONTCONFIG_DEBUG)" ]; then \
	        calc_fontconfig="$$($(CALC_GTK_PKG_CONFIG) --variable=libdir fontconfig)/libfontconfig.so.1"; \
	        calc_library_id=$$(readelf -n "$$calc_fontconfig" | sed -n 's/.*Build ID: //p'); \
	        calc_debug_id=$$(readelf -n "$(CALC_MEMORY_FONTCONFIG_DEBUG)" | sed -n 's/.*Build ID: //p'); \
	        if [ -z "$$calc_library_id" ] || [ "$$calc_library_id" != "$$calc_debug_id" ]; then \
	            printf '%s\n' 'Fontconfig debug information does not match the installed library.' >&2; exit 1; \
	        fi; \
	        calc_memory_libraries="$$calc_memory_dir/libraries"; \
	        mkdir -p "$$calc_memory_libraries"; \
	        cp "$$calc_fontconfig" "$$calc_memory_libraries/libfontconfig.so.1"; \
	        cp "$(CALC_MEMORY_FONTCONFIG_DEBUG)" "$$calc_memory_libraries/fontconfig.debug"; \
	        objcopy --remove-section=.gnu_debuglink "$$calc_memory_libraries/libfontconfig.so.1"; \
	        objcopy --add-gnu-debuglink="$$calc_memory_libraries/fontconfig.debug" \
	            "$$calc_memory_libraries/libfontconfig.so.1"; \
	    fi; \
	    for calc_memory_mode in baseline 0 1; do \
	      for calc_memory_view in raw checked; do \
	        calc_memory_log="$(CALC_MEMORY_BUILD_DIR)/tests/memory-gui-$$calc_memory_mode.log"; \
	        calc_lsan="suppressions=$(abspath tools/mars_calc/tests/gui/fontconfig.lsan.supp):print_suppressions=1"; \
	        if [ "$$calc_memory_view" = raw ]; then \
	            calc_memory_log="$(CALC_MEMORY_BUILD_DIR)/tests/memory-gui-$$calc_memory_mode.raw.log"; \
	            calc_lsan=exitcode=0; \
	        fi; \
	        if [ "$$calc_memory_mode" = baseline ]; then \
	            set -- "$(abspath $(CALC_MEMORY_BUILD_DIR))/tests/test_calc_gtk_baseline"; \
	        else \
	            set -- "$(abspath $(CALC_MEMORY_BUILD_DIR))/marscalc" --smoke-test \
	                "$$calc_memory_dir/window-$$calc_memory_mode-$$calc_memory_view.png"; \
	        fi; \
	        if $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none \
	            LD_LIBRARY_PATH="$$calc_memory_libraries" \
	            ASAN_OPTIONS=detect_leaks=1:halt_on_error=1:allow_addr2line=1 UBSAN_OPTIONS=halt_on_error=1 \
	            LSAN_OPTIONS="$$calc_lsan" \
	            MARS_CALCULATOR_CONFIG="$$calc_memory_dir/preferences-$$calc_memory_mode-$$calc_memory_view.conf" \
	            MARS_CALCULATOR_TEST_CLOSE_BUSY="$$calc_memory_mode" \
	            $(CALC_XVFB_RUN) -a -s '-screen 0 1400x1400x24 -nolisten tcp' "$$@" >"$$calc_memory_log" 2>&1; then \
	            if [ "$$calc_memory_view" = raw ]; then \
	                printf 'Raw memory report %s: saved (%s)\n' "$$calc_memory_mode" "$$calc_memory_log"; \
	            else \
	                printf 'Memory check %s: PASS (%s)\n' "$$calc_memory_mode" "$$calc_memory_log"; \
	            fi; \
	        else \
	            printf 'Memory check %s %s: FAIL (%s)\n' "$$calc_memory_mode" "$$calc_memory_view" "$$calc_memory_log"; rc=1; \
	        fi; \
	      done; \
	    done; exit $$rc

$(CALC_GUIDE_CAPTURE): tools/mars_calc/tests/gui/capture_calc_guide.c $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) \
    $(CALC_HEADERS) $(MARSNUM_STATIC_LIB)
	@mkdir -p $(@D)
	$(CC) $(CFLAGS) $(INCLUDES) $(CALC_INCLUDES) $(CALC_GTK_CFLAGS) $(shell pkg-config --cflags x11) $< \
	    $(CALC_CORE_OBJS) $(CALC_PRECISION_OBJ) \
	    $(MARSNUM_STATIC_LIB) $(MARSNUM_LDLIBS) $(CALC_GTK_LIBS) \
	    $(shell pkg-config --libs x11) -ldl -o $@

.PHONY: calculator-stack-image calculator-stack-space-image
calculator-stack-image calculator-stack-space-image: calculator $(CALC_GUIDE_CAPTURE)
	@set -eu; calc_stack_dir=$$(mktemp -d); \
	    trap 'rm -rf "$$calc_stack_dir"' EXIT; \
	    $(INSTALL) -d "$$calc_stack_dir/share/applications" "$(CALC_SCREENSHOT_DIR)"; \
	    $(INSTALL) -m 644 $(CALC_DESKTOP) "$$calc_stack_dir/share/applications/"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GDK_SCALE=1 GDK_DPI_SCALE=1 \
	    XDG_DATA_HOME="$$calc_stack_dir/share" PATH="$(abspath $(CALC_BUILD_DIR)):$$PATH" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1400x1400x24 -nolisten tcp' \
	    "$(CALC_GUIDE_CAPTURE)" "$(abspath $(CALC_BIN))" "$(abspath $(CALC_SCREENSHOT_DIR))" "$$calc_stack_dir" \
	    $(if $(filter calculator-stack-space-image,$@),stack-space-saturn,stack-saturn)

calculator-screenshots: calculator $(CALC_GUIDE_CAPTURE) $(CALC_GUI_HELP_TEST)
	@set -eu; calc_guide_dir=$$(mktemp -d); \
	    trap 'rm -rf "$$calc_guide_dir"' EXIT; \
	    $(INSTALL) -d "$$calc_guide_dir/share/applications" "$(CALC_SCREENSHOT_DIR)"; \
	    $(INSTALL) -m 644 $(CALC_DESKTOP) "$$calc_guide_dir/share/applications/"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GDK_SCALE=1 GDK_DPI_SCALE=1 \
	    XDG_DATA_HOME="$$calc_guide_dir/share" PATH="$(abspath $(CALC_BUILD_DIR)):$$PATH" \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1400x1400x24 -nolisten tcp' \
	    "$(CALC_GUIDE_CAPTURE)" "$(abspath $(CALC_BIN))" "$(abspath $(CALC_SCREENSHOT_DIR))" "$$calc_guide_dir"; \
	    $(CALC_VERIFY_ENV) GIO_USE_VFS=local GDK_BACKEND=x11 GTK_A11Y=none GSK_RENDERER=cairo GDK_DISABLE=gl,vulkan \
	    $(CALC_XVFB_RUN) -a -s '-screen 0 1100x800x24 -nolisten tcp' \
	    "$(CALC_GUI_HELP_TEST)" "$(abspath $(CALC_ASSETS))" "$(abspath $(CALC_SCREENSHOT_DIR))"

install-marscalc: install-calculator
uninstall-marscalc: uninstall-calculator

install-calculator: calculator
	$(INSTALL) -d "$(DESTDIR)$(PREFIX)/bin" "$(DESTDIR)$(DATADIR)/applications" \
	    "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/css" "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/skins" \
	    "$(DESTDIR)$(DATADIR)/icons/hicolor/scalable/apps" "$(DESTDIR)$(DATADIR)/doc/marscalc"
	$(INSTALL) -m 755 $(CALC_BIN) "$(DESTDIR)$(PREFIX)/bin/marscalc"
ifeq ($(CALC_LINK),shared)
	$(INSTALL) -d "$(DESTDIR)$(LIBDIR)"
	$(INSTALL) -m 755 $(MARSNUM_RUNTIME_LIB) "$(DESTDIR)$(LIBDIR)/$(MARSNUM_SONAME)"
	ln -sfn $(MARSNUM_SONAME) "$(DESTDIR)$(LIBDIR)/libmarsnum.so"
endif
	rm -f "$(DESTDIR)$(DATADIR)/applications/marscalc.desktop"
	$(INSTALL) -m 644 $(CALC_DESKTOP) "$(DESTDIR)$(DATADIR)/applications/"
	$(INSTALL) -m 644 $(CALC_ICON) "$(DESTDIR)$(DATADIR)/icons/hicolor/scalable/apps/"
	$(INSTALL) -m 644 $(CALC_PALETTES) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/css/"
	$(INSTALL) -m 644 $(CALC_SHARED_ART) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/skins/"
	$(INSTALL) -m 644 tools/mars_calc/assets/calculator.css "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/"
	$(INSTALL) -m 644 $(CALC_HELP_IMAGE) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/"
	$(INSTALL) -m 644 $(CALC_CLICK_SOUND) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/"
	$(INSTALL) -m 644 $(CALC_ICON) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/"
	$(INSTALL) -m 644 $(CALC_DESKTOP) "$(DESTDIR)$(CALC_INSTALLED_ASSETS)/"
	$(INSTALL) -m 644 packaging/marscalc/copyright "$(DESTDIR)$(DATADIR)/doc/marscalc/copyright"

uninstall-calculator:
	rm -f "$(DESTDIR)$(PREFIX)/bin/marscalc" "$(DESTDIR)$(DATADIR)/applications/marscalc.desktop"
	rm -f "$(DESTDIR)$(DATADIR)/applications/org.mars.marscalc.desktop" \
	    "$(DESTDIR)$(DATADIR)/icons/hicolor/scalable/apps/org.mars.marscalc.svg"
	rm -rf "$(DESTDIR)$(CALC_INSTALLED_ASSETS)"
	rm -rf "$(DESTDIR)$(DATADIR)/marscalc/icons"
	rm -f "$(DESTDIR)$(DATADIR)/doc/marscalc/copyright"
	-rmdir "$(DESTDIR)$(DATADIR)/doc/marscalc" 2>/dev/null

clean-calculator:
	rm -rf tools/mars_calc/build

-include $(wildcard $(CALC_BUILD_DIR)/.deps/*.d $(CALC_BUILD_DIR)/tests/.deps/*.d)
endif
