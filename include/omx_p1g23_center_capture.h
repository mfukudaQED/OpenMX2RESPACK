/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_CENTER_CAPTURE_H
#define OMX_P1G23_CENTER_CAPTURE_H
#include "omx_p1g23_derived_target.h"

/* Diagnostic-only borrowed views; no numerical result or status is changed. */
typedef struct {
    const OMXP1G23DerivedTargetRequest *request;
    const OMXInputComplex *h_outer, *s, *c, *m, *q, *phi;
    const double complex *canonical_a;
    const double *energy, *weights;
    size_t n, nb, nc;
    OMXBandWindow window;
} OMXCenterTargetView;
typedef void (*OMXCenterTargetObserver)(void *, const OMXCenterTargetView *);
OMXStatus omx_p1g23_derive_target_observed(
    const OMXP1G23DerivedTargetRequest *, double complex *, size_t,
    double complex *, size_t, OMXCenterTargetObserver, void *);

typedef struct {
    const OMXP1G23FreshFullK *full;
    const OMXP1G23FreshFullKEvidence *evidence;
    size_t k, partner, stabilizer, first_ao, first_col;
    double first_diff;
    const double complex *action, *expected, *candidate, *s, *ts, *phi, *tp;
    double expected_span, candidate_span;
} OMXCenterFailureView;
typedef struct {
    void (*reference)(void *, size_t);
    void (*failure)(void *, const OMXCenterFailureView *);
    void *context;
} OMXCenterObserver;
OMXStatus omx_p1g23_fresh_fullk_check_owned_observed(
    OMXP1G23FreshFullK *, const OMXP1G23FreshFullKEvidence *,
    size_t, size_t, double complex *, size_t, const OMXCenterObserver *);

/* Private bounded payload builder. All names/units are trusted literals. */
#define OMX_CENTER_CAPTURE_MAX (2u * 1024u * 1024u)
typedef enum { OMX_CAPTURE_REAL, OMX_CAPTURE_INPUT_COMPLEX, OMX_CAPTURE_C_COMPLEX } OMXCaptureKind;
typedef struct {
    const char *name, *unit;
    size_t rows, cols, offset, bytes;
    int complex_values;
} OMXCaptureField;
typedef struct {
    unsigned char *data;
    size_t bytes, count;
    OMXCaptureField fields[12];
    size_t full, native, irr, op, generation, start, window, n, nb, nc;
    int tr;
    double k[3];
} OMXCaptureSlot;
typedef struct {
    OMXCaptureSlot reference, latest;
    int reference_valid, latest_valid, attempted, broken;
    size_t generation;
} OMXCapturePair;
void omx_capture_slot_clear(OMXCaptureSlot *);
int omx_capture_append(OMXCaptureSlot *, const char *, const char *,
    size_t, size_t, OMXCaptureKind, const void *);
void omx_capture_pair_clear(OMXCapturePair *);
void omx_capture_reference(OMXCapturePair *, size_t);
int omx_capture_write(const OMXCaptureSlot *const *, const char *const *,
    size_t, const char *);
#endif
