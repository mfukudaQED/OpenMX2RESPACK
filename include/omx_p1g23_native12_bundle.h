/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_NATIVE12_BUNDLE_H
#define OMX_P1G23_NATIVE12_BUNDLE_H

#include "omx_p1g23_native_bundle.h"
#include "omx_p1g3_spglib.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Source-attested private 12-file RESPACK handoff: existing 11-file
 * P1-G2/G3 bundle plus native dat.symmetry. The spatial operations must
 * match the spatial part of the serial k/G/WAN mapping exactly;
 * explicit interleaved [spatial, spatial+TR] operations are supported.
 *
 * The caller owns all 12 separate NEW and EMPTY private FILE* outputs,
 * previously verified source SHA/KS/CWF gauge and spglib crystallography,
 * and any final official Reader verification or atomic publication.
 * On any failure discard ALL 12 scratch files; completion counters are
 * not changed. No inference of symmetry, translation or spin is permitted.
 */
typedef struct {
    const OMXP1G23BoundBundle *source11;
    const OMXSpglibResult *spatial_source;
    FILE *private_symmetry;
    int max_denominator;
    double translation_tolerance;
    size_t *completed_irr;
    size_t *completed_full;
} OMXP1G23Native12Bundle;

/* Read-only spatial-vs-native operations check, including explicit TR. */
OMXStatus omx_p1g23_native12_validate_spatial(
    const OMXP1G23SerialRequest *serial, const OMXSpglibResult *spatial,
    double tolerance);

OMXStatus omx_p1g23_run_native12_bundle(
    const OMXP1G23Native12Bundle *request);

#ifdef __cplusplus
}
#endif
#endif
