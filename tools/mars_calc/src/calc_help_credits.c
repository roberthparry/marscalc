/**
 * @file calc_help_credits.c
 * @brief Group the calculator's numerical, desktop, supporting-library, data and artwork credits.
 *
 * Populates the native About dialog with readable project roles and upstream links. A short artwork entry
 * points to the distributed notice, which retains the source credit lines for the decorative vector adaptations.
 * The entries are offline text until a user chooses a link. Distribution notices and licence terms remain
 * in packaging/marscalc/copyright; these acknowledgements do not change upstream ownership or licences.
 */
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_credits_internal.h"

/* Add each attribution group once to the dialog owned by the Help controller. */
void calc_help_about_add_credits(GtkAboutDialog *about)
{
    g_return_if_fail(GTK_IS_ABOUT_DIALOG(about));
    const char *numerical[] = {
        "GNU GMP — exact integers (mpz) and rational fractions (mpq)\nhttps://gmplib.org/",
        "GNU MPFR — multiprecision real floating-point arithmetic\nhttps://www.mpfr.org/",
        "GNU MPC — multiprecision complex floating-point arithmetic\nhttps://www.multiprecision.org/mpc/",
        NULL
    };
    const char *desktop[] = {
        "GTK 4 — native desktop interface\nhttps://www.gtk.org/",
        "GLib, GObject and GIO — application and platform services\nhttps://docs.gtk.org/glib/",
        "Cairo — vector drawing\nhttps://www.cairographics.org/",
        "Pango — text layout\nhttps://pango.gnome.org/",
        "GdkPixbuf — image loading\nhttps://docs.gtk.org/gdk-pixbuf/",
        "Graphene — graphics geometry\nhttps://ebassi.github.io/graphene/",
        "librsvg — SVG rendering\nhttps://gnome.pages.gitlab.gnome.org/librsvg/",
        NULL
    };
    const char *support[] = {
        "GNU libunistring — Unicode text handling\nhttps://www.gnu.org/software/libunistring/",
        "libsodium — random data\nhttps://doc.libsodium.org/",
        "PulseAudio client libraries — keypad sound\nhttps://www.freedesktop.org/wiki/Software/PulseAudio/",
        "GNU C Library — C runtime, maths and threading\nhttps://www.gnu.org/software/libc/",
        NULL
    };
    const char *data[] = {
        "Unicode, Inc. — UnicodeData 17.0.0 character mappings\nhttps://www.unicode.org/Public/17.0.0/ucd/",
        "W3C — CSS named-colour reference\nhttps://www.w3.org/TR/css-color-4/#named-colors",
        NULL
    };
    const char *artwork[] = {
        "Skin artwork adapted from NASA, ESA and other credited sources.\n"
        "Full source attributions are in the copyright notice supplied with Marscalc.",
        NULL
    };
    gtk_about_dialog_add_credit_section(about, "Numerical libraries", numerical);
    gtk_about_dialog_add_credit_section(about, "Desktop and graphics", desktop);
    gtk_about_dialog_add_credit_section(about, "Supporting libraries", support);
    gtk_about_dialog_add_credit_section(about, "Data and standards", data);
    gtk_about_dialog_add_credit_section(about, "Artwork and imagery", artwork);
}
