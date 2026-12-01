/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_SOURCE_VIEW_H
#define OMX_P1G23_FRESH_SOURCE_VIEW_H

#include "omx_p1g2_fresh_scf_ks_source.h"
#include "omx_p1g23_serial_driver.h"
#include "omx_p1g23_native12_manifest_handoff.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Solver-independent bridge from a completed NEW fresh-source KS/CWF
 * transaction to the existing original-gauge RESPACK serial driver.
 *
 * The caller MUST independently attest the source DAT/SCFOUT/KS SHA
 * and the fresh H/S/KS and CWF physical gates; no SHA is calculated here.
 * Only scalar non-SOC AO-guide (mode 2) is supported. No old PM, saved
 * AMN/T, independent shadow KS or full-k transformation is accepted.
 *
 * selected_band_ids0, window_band_ids0 and t_window_cwf are caller-owned
 * scratch, with capacities in elements. All pointers stay alive through
 * serial/native12 run. A failed call leaves 'output' unchanged; scratch
 * storage may be modified and must be discarded. No I/O or solver call.
 */
typedef struct {
    const OMXP1G2FreshSCFSession *session;
    const OMXP1G2FreshKSAtK *ks;
    const OMXP1G2FreshSCFKSOutputs *cwf;
    const OMXInputPAO *species_pao;
    size_t n_species, n_cwf;
    const char *run_manifest_sha256;
    double pw_cutoff_ry;
    size_t tile_g, max_g_work_bytes;
    size_t *selected_band_ids0, selected_ids_capacity;
    size_t *window_band_ids0, window_ids_capacity;
    double complex *t_window_cwf;
    size_t t_capacity;
} OMXP1G23FreshSourceViewInput;

/* Borrowed views; do not copy this structure after a successful bind. */
typedef struct {
    OMXP1G2SourceKView source_view;
    OMXP1G2GStreamRequest source_g;
    OMXP1G2GWindowedRequest windowed;
    OMXP1G3SourceWindow source_window;
} OMXP1G23FreshSourceView;

/*
 * Successful output can be assigned into one source_irr row of an existing
 * serial input by taking fields individually:
 *   serial.source_views[irr]    <- output.source_view
 *   serial.source_requests[irr] <- output.windowed, repoint .source
 *   serial.source_windows[irr]  <- output.source_window
 * NEVER copy/relocate output without repointing the embedded .source.
 */
OMXStatus omx_p1g23_fresh_source_view_bind(
    const OMXP1G23FreshSourceViewInput *request,
    OMXP1G23FreshSourceView *output);

/*
 * Assemble independently accepted fresh-source k views in the RESPACK
 * order declared by the existing SHA-attested native-batch source table.
 * No native k is fabricated and no missing entry is filled with zeroes.
 *
 * views, requests, windows are caller-owned scratch arrays of n_irr
 * elements or more. Their content can change on failure and must be
 * discarded; the new 'serial_source' output remains unchanged on failure.
 *
 * The result has source arrays and index mapping ONLY. The existing
 * full-k/G/spatial/native12 bind must be run after authentication of the
 * remaining input. It cannot be executed as a serial native job alone.
 */
typedef struct {
    const OMXP1G23Native12SourceSelection *selection;
    const OMXP1G23FreshSourceView *const *fresh_respack_order;
    size_t n_respack_irr;
    OMXP1G2SourceKView *views;
    OMXP1G2GWindowedRequest *requests;
    OMXP1G3SourceWindow *windows;
    size_t capacity;
} OMXP1G23FreshSourceBatch;

OMXStatus omx_p1g23_fresh_source_batch_bind(
    const OMXP1G23FreshSourceBatch *batch,
    OMXP1G23SerialRequest *serial_source);

#ifdef __cplusplus
}
#endif
#endif
