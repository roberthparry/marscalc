/**
 * @file calc_help_topics_internal.h
 * @brief Private native control illustrations and searchable sections for the Marscalc guide.
 *
 * The Help controller and function reference use this interface to present the calculator's existing
 * keypad styles and icon resources. Illustrations perform no calculator actions. All GTK operations
 * require the main thread; numerical clients should use the ordinary calculator API instead.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_topics_internal.h"
#endif
#ifndef MARS_CALC_HELP_TOPICS_INTERNAL_H
#define MARS_CALC_HELP_TOPICS_INTERNAL_H

#include <gtk/gtk.h>

/** @brief Direct topic indices shared by the Help controller and its topic builders. */
typedef enum {
    CALC_HELP_USAGE, /**< Navigation, practising alongside Help and reference indicators. */
    CALC_HELP_START, /**< First calculations in the current entry mode. */
    CALC_HELP_SEQUENCE, /**< Infix display or RPN stack entry sequences, worked examples and practice questions. */
    CALC_HELP_FUNCTIONS, /**< Functions and mathematical constants. */
    CALC_HELP_REPRESENTATIONS, /**< Fraction, percentage and angle presentation. */
    CALC_HELP_PRECISION, /**< Working precision and session replay. */
    CALC_HELP_MEMORY, /**< Memory and editing controls. */
    CALC_HELP_SHORTCUTS, /**< Physical desktop keyboard shortcuts. */
    CALC_HELP_SESSIONS, /**< Saved calculation state. */
    CALC_HELP_REFERENCE, /**< Searchable catalogue of functions and keypad availability. */
    CALC_HELP_TOPIC_COUNT /**< Number of navigable Help topics. */
} calc_help_topic_id_t;

/**
 * @brief Illustrate a calculator key using its existing semantic CSS style and the current palette.
 * @param caption Borrowed UTF-8 caption, copied by GTK; NULL creates an empty illustration.
 * @param style Borrowed existing CSS class, such as numeric or operator; NULL adds no semantic class.
 * @return Floating label for parenting; GTK owns it afterwards. The illustration is not interactive.
 * Allocation exhaustion follows GTK's fatal policy. No calculator state is read or modified.
 */
GtkWidget *calc_help_key_new(const char *caption, const char *style);

/**
 * @brief Build a topic from its instruction sections and native control illustrations.
 * @param index Topic position in the Help navigation catalogue; shortcuts and reference have separate builders.
 * @param rpn True for RPN examples and stack instructions; false for Infix examples and expression entry.
 * @param degrees True for DEG walkthroughs; false for RAD walkthroughs.
 * @return Floating widget for parenting, or NULL for an unsupported topic. GTK releases its descendants.
 * Allocation exhaustion follows GTK's fatal policy. The opening topic loads its packaged still screenshot;
 * other topic construction performs no file access. No network resources are loaded.
 */
GtkWidget *calc_help_topic_new(unsigned index, bool rpn, bool degrees);

/**
 * @brief Assemble a topic's prose and illustrated control captions for the controller's search index.
 * @param index Topic position in the Help navigation catalogue.
 * @param rpn Selected entry mode; the index contains the same instructions as the visible topic.
 * @param degrees Selected angle mode, also matching the visible walkthrough.
 * @return Owned UTF-8 text released with g_free(); an unsupported topic produces an empty string.
 * Allocation exhaustion follows GLib's fatal policy. The returned text shares no mutable topic storage.
 */
char *calc_help_topic_search(unsigned index, bool rpn, bool degrees);

#endif
