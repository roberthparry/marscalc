# Native Debian binary packaging. Run from the repository root through package-marscalc.
# Standard dpkg tools own metadata parsing and dependency generation; no source archive is produced.
.DEFAULT_GOAL := package
PACKAGE_VERSION ?= 0.1.0-1
PACKAGE_DIR ?= $(abspath build/packages/marscalc)
export PACKAGE_VERSION PACKAGE_DIR

.PHONY: package check-tools
check-tools:
	@set -eu; for package_tool in dpkg dpkg-deb dpkg-shlibdeps dpkg-gencontrol dpkg-buildflags \
	    dpkg-architecture strip gzip md5sum desktop-file-validate tr; do \
	    command -v "$$package_tool" >/dev/null || { \
	        printf 'Missing packaging tool: %s\nInstall: sudo apt install dpkg-dev binutils desktop-file-utils\n' \
	            "$$package_tool"; exit 1; }; \
	done; dpkg --validate-version "$$PACKAGE_VERSION"

package: check-tools
	+@set -eu; package_repo=$$(pwd -P); \
	    mkdir -p "$$PACKAGE_DIR"; package_output=$$(realpath "$$PACKAGE_DIR"); \
	    package_work=$$(mktemp -d "$$package_output/.work.XXXXXX"); \
	    trap 'rm -rf "$$package_work"' EXIT; trap 'exit 1' HUP INT TERM; \
	    mkdir -p "$$package_work/tmp"; \
	    export TMPDIR="$$package_work/tmp"; \
	    package_stage="$$package_work/root"; \
	    package_arch=$$(dpkg --print-architecture); \
	    package_filename=$$(printf 'marscalc_%s_%s.deb' "$${PACKAGE_VERSION#*:}" "$$package_arch" | \
	        LC_ALL=C tr '~+:' '...'); \
	    if [ -z "$${SOURCE_DATE_EPOCH:-}" ]; then \
	        SOURCE_DATE_EPOCH=$$(git log -1 --format=%ct 2>/dev/null || date +%s); \
	    fi; export SOURCE_DATE_EPOCH; \
	    export DEB_BUILD_MAINT_OPTIONS=hardening=+all; \
	    package_cflags="$$(dpkg-buildflags --get CFLAGS) $$(dpkg-buildflags --get CPPFLAGS) \
	        -ffile-prefix-map=$$package_repo=. -fdebug-prefix-map=$$package_repo=."; \
	    package_ldflags="$$(dpkg-buildflags --get LDFLAGS) -pie"; \
	    $(MAKE) --no-print-directory DEBUG=0 CALC_LINK=static CALC_PHONE_SERVER=0 PREFIX=/usr DATADIR=/usr/share \
	        BUILD_DIR="$$package_work/numeric" CALC_BUILD_DIR="$$package_work/calculator" \
	        TMPDIR="$$package_work/tmp" CALC_BUILD_ASSETS=/usr/share/mars/calculator \
	        RELEASE_OPT_FLAGS="$$package_cflags" LDFLAGS="$$package_ldflags" \
	        DESTDIR="$$package_stage" install-marscalc; \
	    strip --strip-unneeded "$$package_stage/usr/bin/marscalc"; \
	    install -d "$$package_stage/DEBIAN" "$$package_stage/usr/share/doc/marscalc" \
	        "$$package_stage/usr/share/man/man1" "$$package_work/debian"; \
	    install -m644 packaging/marscalc/copyright "$$package_stage/usr/share/doc/marscalc/copyright"; \
	    gzip -n -9 -c packaging/marscalc/marscalc.1 > "$$package_stage/usr/share/man/man1/marscalc.1.gz"; \
	    package_date=$$(LC_ALL=C date -u -d "@$$SOURCE_DATE_EPOCH" '+%a, %d %b %Y %H:%M:%S +0000'); \
	    printf 'marscalc (%s) unstable; urgency=medium\n\n  * Build Mars Desktop Calculator with offline Help, skins and sound.\n\n -- Rob Parry <23102639+roberthparry@users.noreply.github.com>  %s\n' \
	        "$$PACKAGE_VERSION" "$$package_date" > "$$package_work/debian/changelog"; \
	    gzip -n -9 -c "$$package_work/debian/changelog" > "$$package_stage/usr/share/doc/marscalc/changelog.Debian.gz"; \
	    install -m644 packaging/marscalc/control "$$package_work/debian/control"; \
	    desktop-file-validate "$$package_stage/usr/share/applications/org.mars.marscalc.desktop"; \
	    cd "$$package_work"; \
	    dpkg-shlibdeps -O -e"$$package_stage/usr/bin/marscalc" > debian/substvars; \
	    dpkg-gencontrol -pmarscalc -P"$$package_stage"; \
	    find "$$package_stage" -type d -exec chmod 755 {} +; \
	    find "$$package_stage" -type f ! -path "$$package_stage/usr/bin/marscalc" -exec chmod 644 {} +; \
	    cd "$$package_stage"; \
	    find usr -type f -print0 | LC_ALL=C sort -z | xargs -0 md5sum > DEBIAN/md5sums; \
	    find . -print0 | xargs -0 touch -h -d "@$$SOURCE_DATE_EPOCH"; \
	    dpkg-deb --root-owner-group -Zxz -z6 --build "$$package_stage" "$$package_work/$$package_filename"; \
	    if command -v lintian >/dev/null; then \
	        lintian --fail-on error "$$package_work/$$package_filename"; \
	    else printf '%s\n' 'Lintian is not installed; install lintian for the optional policy audit.'; fi; \
	    mv -f "$$package_work/$$package_filename" "$$package_output/$$package_filename"; \
	    printf '\nPackage: %s/%s\n' "$$package_output" "$$package_filename"
