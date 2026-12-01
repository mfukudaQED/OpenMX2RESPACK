/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_NATIVE12_SOURCE_READY_H
#define OMX_P1G23_NATIVE12_SOURCE_READY_H

#include "omx_p1g23_native12_manifest_handoff.h"
#include "omx_p1g23_fullk_bind.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * All inputs are already source-SHA authenticated and borrowed.
 * - selected native IDs: existing PW table + native-batch v2 manifests
 * - source_ready: same original KS gauge C/T, source views and windows
 * - fullk: SHA-attested symmetry/map/complex U with explicit TR order
 * - g: exact reciprocal metric, cutoff and Reader-approved native G order
 * - metadata: original per-irr KS energy, CWF centers, Fermi and lattice
 * - spatial: independently source-checked spglib operations (no TR)
 *
 * Source attestation and physical KS/CWF checks are prerequisites, NOT
 * performed by this assembly. The fields must remain alive through run.
 * This interface NEVER writes or invokes the native12 writer.
 */
typedef struct {
    const OMXP1G23Native12SourceSelection *selection;
    const OMXP1G23SerialRequest *source_ready;
    const OMXP1G23FullKSource *fullk;
    const OMXP1G23GBundle *g;
    const OMXP1G23NativeMetadata *metadata;
    const OMXSpglibResult *spatial;
    FILE *private_symmetry;
    int max_denominator;
    double translation_tolerance;
    size_t *completed_irr;
    size_t *completed_full;
} OMXP1G23Native12ReadyInput;

/* Do not move/copy this returned self-referential borrowed-view struct. */
typedef struct {
    OMXP1G23SerialRequest serial;
    OMXP1G23BoundBundle source11;
    OMXP1G23Native12Bundle native12;
} OMXP1G23Native12Ready;

/*
 * Fail closed, leave output untouched, no scratch I/O on error.
 * The caller must separately check scientific/provenance source gates and
 * may call omx_p1g23_run_native12_bundle(&ready.native12) explicitly only
 * after those external gates are confirmed.
 */
OMXStatus omx_p1g23_native12_prepare_sources(
    const OMXP1G23Native12ReadyInput *request,
    OMXP1G23Native12Ready *ready);

#ifdef __cplusplus
}
#endif
#endif
