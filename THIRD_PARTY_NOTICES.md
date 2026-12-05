Format: https://www.debian.org/doc/packaging-manuals/copyright-format/1.0/
Upstream-Name: Marscalc
Upstream-Contact: Rob Parry <23102639+roberthparry@users.noreply.github.com>
Source: https://github.com/roberthparry/MARS

Files: *
Copyright: 2026 Rob Parry and MARS contributors
License: Expat
 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the Software is
 furnished to do so, subject to the following conditions:
 .
 The above copyright notice and this permission notice shall be included in all
 copies or substantial portions of the Software.
 .
 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 SOFTWARE.
Comment: Original calculator icons, Help images and the synthesised keypad
 sound are by Rob Parry and MARS contributors. Decorative SVG skins include
 astronomical adaptations; full source attributions follow below and remain
 in the relevant SVG descriptions. The original photographs are not bundled.
 Numerical foundations include GNU GMP
 (https://gmplib.org/), including its mpz and mpq interfaces, GNU MPFR
 (https://www.mpfr.org/) and GNU MPC (https://www.multiprecision.org/mpc/).
 System libraries are dynamically linked, not bundled; their own Ubuntu or
 Debian packages supply their respective licences. The Expat licence above
 applies to MARS code, not to these separate system libraries.
 .
 Desktop and graphics: GTK 4 (https://www.gtk.org/), GLib, GObject and GIO
 (https://docs.gtk.org/glib/), Cairo (https://www.cairographics.org/), Pango
 (https://pango.gnome.org/), GdkPixbuf (https://docs.gtk.org/gdk-pixbuf/),
 Graphene (https://ebassi.github.io/graphene/) and librsvg
 (https://gnome.pages.gitlab.gnome.org/librsvg/).
 Supporting libraries: GNU libunistring
 (https://www.gnu.org/software/libunistring/), libsodium
 (https://doc.libsodium.org/), the PulseAudio client libraries
 (https://www.freedesktop.org/wiki/Software/PulseAudio/) and GNU C Library
 (https://www.gnu.org/software/libc/).
 .
 Named-colour RGB values refer to the W3C CSS named-colour reference:
 https://www.w3.org/TR/css-color-4/#named-colors
 Peach and Amber are MARS extensions described in the colour data source.
 .
 Artwork source attributions
 .
 Mars skin (tools/mars_lab/assets/skins/mars.svg): Viking Orbiter colour
 mosaic PIA00407. Credit: NASA/JPL/USGS.
 https://science.nasa.gov/photojournal/global-color-views-of-mars/
 MARS simplifies the contours, enhances contrast and recolours the source.
 .
 Mercury skin (tools/mars_lab/assets/skins/mercury.svg): MESSENGER Mercury
 globe PIA15160, centred at 0 degrees north and 0 degrees east. Credit:
 NASA/Johns Hopkins University Applied Physics Laboratory/Carnegie
 Institution of Washington.
 https://science.nasa.gov/photojournal/mercury-globe-0n-0e/
 MARS simplifies the contours and recolours the source in blue-teal tones.
 .
 Moon skin (tools/mars_lab/assets/skins/moon.svg): Moon Phase and Libration,
 2023, SVS 5048, phase_full.1571_print.jpg. Credit:
 NASA's Scientific Visualization Studio.
 Ernie Wright (visualisation), David Ladd (production), Noah Petro
 (scientific consulting). LROC WAC mosaic: NASA/GSFC/Arizona State University.
 https://svs.gsfc.nasa.gov/5048/
 MARS simplifies the contours and recolours the source in ivory and taupe.
 .
 Jupiter and Neptune skins (tools/mars_lab/assets/skins/jupiter.svg and
 tools/mars_lab/assets/skins/neptune.svg): Hubble's Jupiter portrait, 2019.
 Credit: NASA, ESA, A. Simon (Goddard Space Flight Center), and M.H. Wong
 (University of California, Berkeley).
 https://science.nasa.gov/asset/hubble/jupiter-2019/
 MARS simplifies and recolours the cloud contours. The Neptune skin is a
 decorative reinterpretation of Jupiter imagery, not observed Neptune weather.
 ESA/Hubble image-use terms: https://esahubble.org/copyright/
 Creative Commons Attribution 4.0: https://creativecommons.org/licenses/by/4.0/
 .
 Saturn skin (tools/mars_lab/assets/skins/saturn.svg): Cassini, Jewel of the
 Solar System, PIA17474. Credit: NASA/JPL-Caltech/SSI/Cornell.
 https://www.jpl.nasa.gov/images/pia17474-jewel-of-the-solar-system/
 MARS provides a decorative vector interpretation of the globe and rings.
 .
 Galaxy skin (tools/mars_lab/assets/skins/galaxy.svg): The Milky Way Galaxy,
 PIA10748 / ssc2008-10a1. Credit: NASA/JPL-Caltech/R. Hurt (SSC/Caltech).
 https://www.spitzer.caltech.edu/image/ssc2008-10a1-the-milky-way-galaxy
 MARS simplifies and recolours the source artist's concept; this is not a
 photograph or an exact map of the Galaxy.
 .
 These credits identify reference imagery and its creators; they do not claim
 ownership of that imagery or imply endorsement of MARS or Marscalc.
 NASA/JPL image-use policy: https://www.jpl.nasa.gov/jpl-image-use-policy/
 The MARS Expat licence does not replace the source imagery's applicable terms.

Files: src/format/format_script.c
Copyright: 1991-2026 Unicode, Inc.
License: Unicode
 NOTICE TO USER: Carefully read the following legal agreement. BY DOWNLOADING,
 INSTALLING, COPYING OR OTHERWISE USING DATA FILES, AND/OR SOFTWARE, YOU
 UNEQUIVOCALLY ACCEPT, AND AGREE TO BE BOUND BY, ALL OF THE TERMS AND CONDITIONS
 OF THIS AGREEMENT. IF YOU DO NOT AGREE, DO NOT DOWNLOAD, INSTALL, COPY,
 DISTRIBUTE OR USE THE DATA FILES OR SOFTWARE.
 .
 Permission is hereby granted, free of charge, to any person obtaining a copy of
 data files and any associated documentation (the "Data Files") or software and
 any associated documentation (the "Software") to deal in the Data Files or
 Software without restriction, including without limitation the rights to use,
 copy, modify, merge, publish, distribute, and/or sell copies of the Data Files
 or Software, and to permit persons to whom the Data Files or Software are
 furnished to do so, provided that either (a) this copyright and permission
 notice appear with all copies of the Data Files or Software, or (b) this
 copyright and permission notice appear in associated Documentation.
 .
 THE DATA FILES AND SOFTWARE ARE PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT OF THIRD
 PARTY RIGHTS. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR HOLDERS INCLUDED IN THIS
 NOTICE BE LIABLE FOR ANY CLAIM, OR ANY SPECIAL INDIRECT OR CONSEQUENTIAL
 DAMAGES, OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS,
 WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING
 OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THE DATA FILES OR
 SOFTWARE.
 .
 Except as contained in this notice, the name of a copyright holder shall not be
 used in advertising or otherwise to promote the sale, use or other dealings in
 these Data Files or Software without prior written authorization of the
 copyright holder.
Comment: Explicit superscript and subscript mappings are checked against
 UnicodeData 17.0.0, https://www.unicode.org/Public/17.0.0/ucd/UnicodeData.txt.
 The notice above is retained from the project's THIRD_PARTY_NOTICES.md.
