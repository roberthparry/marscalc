Mars Desktop Calculator

This source distribution contains Marscalc and the calculator support library
it embeds. The desktop application provides RPN and Infix entry, real and complex
arithmetic, adjustable precision, saved sessions, Undo/Redo and offline Help.

Numerical foundations

The embedded libmarsnum numerical runtime provides MARS's own exact integers,
rational fractions and multiprecision real and complex arithmetic. It does not
link against GNU GMP, MPFR or MPC. Those libraries remain independent numerical
references for developer verification and benchmarks in the full MARS repository.
Earlier MARS releases used them as arithmetic backends; their historical
attributions and links are retained below and in the distribution notices.

The accompanying README.md introduces the calculator, illustrates both entry
modes, links to the Ubuntu downloads and explains how to report problems.
This README.txt retains the developer build and release instructions.

Calculator-specific generators and distribution utilities are in
tools/mars_calc/tools/, with shared internal declarations in
tools/mars_calc/internal/ and distribution regression tests in
tools/mars_calc/tests/packaging/. Installer recipes and metadata remain in
packaging/marscalc/. These paths are preserved in the standalone source archive.

GNU GMP: https://gmplib.org/
GNU MPFR: https://www.mpfr.org/
GNU MPC: https://www.multiprecision.org/mpc/

Acknowledgements

About groups the numerical, desktop, supporting-library and data credits.
Its artwork entry briefly acknowledges NASA, ESA and other credited sources.
Full source attributions, image identifiers, adaptation details and upstream
links are in packaging/marscalc/copyright, also installed beneath the chosen
prefix as share/doc/marscalc/copyright. Decorative SVG adaptations are included;
the original photographs are not bundled. The SVGs retain source descriptions.

Build on Ubuntu 24.04 or newer

  sudo apt install build-essential pkg-config libgtk-4-dev libunistring-dev libsodium-dev librsvg2-common
  make -j1

Run the resulting programme:

  ./tools/mars_calc/build/release/marscalc

Install for your account:

  make install-marscalc PREFIX="$HOME/.local"

Build a Debian/Ubuntu installer for the current distribution:

  sudo apt install dpkg-dev binutils desktop-file-utils
  make -j1 package-marscalc PACKAGE_VERSION=0.1.0-1

The installer is written under build/packages/marscalc/. It uses the build
environment's runtime library versions; test it on the Ubuntu release it names.
GTK 4.12 or newer is required. System libraries are supplied by Ubuntu packages.
Download filenames use dots in place of ~, + and remaining : characters for
GitHub compatibility. The Debian version inside each package is unchanged.

Complete local Ubuntu release preparation

  make -j1 release-marscalc

This requires Bubblewrap and prepared, disposable Ubuntu 24.04 and 26.04
userspaces. CALC_RELEASE_24_ROOT selects the 24.04 SDK/runtime;
CALC_RELEASE_26_ROOT selects the 26.04 runtime. Set CALC_RELEASE_26_BUILD_ROOT
to a 26.04 SDK when the host is not Ubuntu 26.04. Both SDKs need the development
and packaging prerequisites; the 24.04 SDK also needs Lintian and GUI-test tools.
Runtime dependencies, Xvfb, xauth and fonts must already be installed in the roots.

The target builds both installers from one source archive, verifies the GUI and
installed packages sequentially, regenerates screenshots and produces notes,
checksums and a local review bundle. Nothing is installed on the host or published.
CALC_RELEASE_VERSION, CALC_RELEASE_REVISION, CALC_RELEASE_DIR, CALC_RELEASE_WORK
and CALC_RELEASE_JOBS select the version, output, work area and compilation jobs.
Tests always use one job. Use make check-marscalc-release to check prerequisite
paths; make -j1 test_marscalc_release verifies preflight/failure preservation.
Failed work and the preceding candidate are retained at the printed paths.

Optional native GUI verification

  sudo apt install xvfb xauth libxtst6 dbus-x11 fonts-dejavu-core
  make -j1 test_calculator_gui

Those checks use disposable preferences and a virtual display. They do not
change a user's calculator session. Database-backed developer tests remain in
the main MARS project; the exported GUI checks require no test database.

Source identity and integrity

SOURCE-SHA256SUMS lists the included source/resource files and their SHA-256
digests. SOURCE-REVISION identifies this exact snapshot from that manifest and
is embedded in the About window. These generated identity files do not hash
themselves. The source archive's published SHA-256 digest covers the complete
archive, including these identity files.

  sha256sum -c SOURCE-SHA256SUMS

Changes to source files invalidate the manifest; regenerate a source release
from the MARS project when preparing a new published snapshot.

Copyright 2026 Rob Parry. See LICENSE and
packaging/marscalc/copyright for the included notices. System libraries retain
their own licences and are not bundled in this source archive or installer.
