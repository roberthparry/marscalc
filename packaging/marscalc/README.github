# Marscalc — Mars Desktop Calculator

A free, open-source scientific calculator for the Linux desktop, with **RPN and
Infix entry**, adjustable precision, real and complex arithmetic, and fourteen
skins. Built with GTK 4 and the `libmarscalc` calculator support library.

**[Download Marscalc 0.1.0](https://github.com/roberthparry/marscalc/releases/tag/v0.1.0)**
· **[Report a problem](https://github.com/roberthparry/marscalc/issues)**

This is the first public **pre-release**. Installers are available for
**Ubuntu 24.04 LTS and Ubuntu 26.04 LTS, on Intel/AMD 64-bit PCs (`amd64`)**.
Feedback from people trying either version is welcome.

[![Enlarged Marscalc in RPN mode, showing the scientific keypad, four stack registers and multiprecision complex values](docs/images/marscalc/scientific_stack_saturn.png)](docs/images/marscalc/scientific_stack_saturn.png)

The enlarged RPN view shows T, Z, Y and X above the answer, with complex values
and the expanded scientific keypad. Click the screenshot to inspect the original
1280-pixel-wide image. These are actual application windows, including their title bars and controls.

## Install on Ubuntu

1. Choose the package for your Ubuntu version below. If unsure, open Ubuntu's
   **Settings → System → About**, or **Settings → About** on older versions.
2. Download that `.deb` file and open a terminal in the folder containing it.
3. Run the corresponding installation command. APT installs the application and
   its required runtime libraries.

| Ubuntu version | Download | Installation command |
| --- | --- | --- |
| 24.04 LTS | [Ubuntu 24.04 package](https://github.com/roberthparry/marscalc/releases/download/v0.1.0/marscalc_0.1.0-1.ubuntu24.04_amd64.deb) | `sudo apt install --reinstall ./marscalc_0.1.0-1.ubuntu24.04_amd64.deb` |
| 26.04 LTS | [Ubuntu 26.04 package](https://github.com/roberthparry/marscalc/releases/download/v0.1.0/marscalc_0.1.0-1.ubuntu26.04_amd64.deb) | `sudo apt install --reinstall ./marscalc_0.1.0-1.ubuntu26.04_amd64.deb` |

The `--reinstall` option also replaces an older build of this pre-release with the
same package version. The refreshed installers include both positive gamma inverse
branches, improved inverse-function performance and full-precision complex gamma
calculations. Mouse-wheel scrolling works throughout the stack on Ubuntu 24.04.

After installation, open **Mars Desktop Calculator** from your applications
menu, or run `marscalc` in a terminal. The calculator window opens; you can pin
it to your dock. There is no separate MARS library package or database to install.
Calculations and built-in Help work without an internet connection.

To remove the package, run `sudo apt remove marscalc`. This removes the installed
application; your preferences and saved calculation remain in your account.

For download checksums, source code and the release's verification details, see
the [release downloads](https://github.com/roberthparry/marscalc/releases/tag/v0.1.0).

## What it offers

- **RPN and Infix:** choose your preferred entry mode and switch while retaining
  the calculation state. RPN has a scrollable stack display.
- **Adjustable precision:** use the precision slider, step buttons or a custom
  number of digits or bits. Calculation replay can recompute earlier results
  when you increase precision.
- **Real and complex arithmetic:** exact integers and rational fractions,
  multiprecision floating-point values, named constants and scientific functions,
  including gamma, beta, zeta and Lambert W.
- **Fraction and mixed-number entry:** use a/b or Ctrl+/; `2 a/b 3` enters ⅔,
  and `1 a/b 2 a b/c 3` enters 1⅔. The key changes to a b/c during entry;
  finish with Enter, = or the next operator. Offline Help shows both key captions.
- **Decimal, fraction, percentage and angle views:** Frac can recognise suitable
  rational approximations; the angle button displays degrees, minutes and seconds.
  Ordinary trigonometric functions support DEG and RAD modes.
- **Saved sessions and Undo/Redo:** reopen to continue your calculation, including
  the stack, memory and unfinished entry.
- **Fourteen skins and a responsive keypad:** enlarging the window reveals more
  scientific functions and constants. Keypad sounds are optional.
- **Interactive Help:** press **F1**, or open the **?** menu, for worked examples,
  practice exercises, keyboard shortcuts and a searchable function reference.

### Infix and the expanded keypad

[![Enlarged Marscalc in Infix mode with the Earth skin, displaying a multiprecision complex answer and scientific functions](docs/images/marscalc/scientific_infix_earth.png)](docs/images/marscalc/scientific_infix_earth.png)

The Infix view shows a complex answer and the larger keypad. Resizing reveals
related scientific functions and constants while retaining the number-entry block.
Click either screenshot for its full resolution.

## Help test the first release

If you use Ubuntu 24.04 or 26.04, please try Marscalc and
[report problems or confusing behaviour](https://github.com/roberthparry/marscalc/issues).
Feedback on RPN, Infix, precision changes and the interactive Help is especially useful.

A useful report includes:

- Your Ubuntu version and the build and GTK versions from **? → About Marscalc → System**.
- Entry mode, DEG/RAD setting and selected precision.
- The exact keys or expression you used, the result you expected and what happened.
- A screenshot when it helps explain a display or layout problem.

## Build from source

The [source-build guide](README.txt) lists the development packages and commands
for building, installing and testing the standalone calculator. You can use this
repository or the source archive in the release downloads. GTK 4.12 or newer is required.

## Numerical libraries and credits

MARS supplies its own exact integer, rational, real and complex arithmetic.
[GNU GMP](https://gmplib.org/), [GNU MPFR](https://www.mpfr.org/) and
[GNU MPC](https://www.multiprecision.org/mpc/) remain independent references for
developer verification and benchmarks. Earlier releases used their arithmetic
backends; the calculator no longer requires their headers or runtime libraries.

The desktop interface uses [GTK 4](https://www.gtk.org/). The application's
**About → Credits** pages acknowledge the numerical, desktop and supporting
libraries, data and artwork sources. Full notices and artwork attributions are
in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

Copyright © 2026 Rob Parry. MARS code is available under the
[MIT Licence](LICENSE); third-party components retain their own licences.
