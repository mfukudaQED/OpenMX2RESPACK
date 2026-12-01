/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_G_STREAM_H
#define OMX_P1G2_G_STREAM_H

#include "omx_g_cutoff.h"
#include "omx_pao_pw.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 native-only G-stream. No full G array, B[G,AO], KS[G,band],
 * or CWF[G,orbital] is materialized. These borrowed source objects remain
 * valid until the call finishes. The original CWF rotation is never
 * transferred to independent shadow KS. No full-k/TR/RESPACK writer.
 *
 * peak_g_work_bytes is the allocated per-G workspace plus the internal
 * PAO build scratch (2*B) and excludes source-owned AO/KS and radial data.
 * max_g_work_bytes bounds this source-local G-dependent workspace.
 */
/*
 * Read-only output of a single SOURCE-NATIVE k G tile.
 * Every array is row-major, borrowed and only valid during the callback.
 * The consumer must copy any values retained after callback return.
 * g_offset0/tile_index0 are source-local, not full-k or RESPACK indices.
 * Original and shadow KS are separate gauges. No native-to-full-k mapping.
 */
typedef struct {
    size_t source_k_index0, source_n_irr, source_band_start1;
    double k_frac[3], ecut_ry;
    size_t tile_index0, g_offset0, n_g;
    size_t n_ao, n_original_band, n_cwf, n_shadow;
    const OMXGIndex *g;
    const OMXInputComplex *b_ga;             /* [n_g][n_ao] */
    const OMXInputComplex *ks_original_gb;   /* [n_g][n_original_band] */
    const OMXInputComplex *cwf_ga;           /* [n_g][n_cwf] */
    const OMXInputComplex *ks_shadow_gb;     /* [n_g][n_shadow], else NULL */
    /*
     * Each gauge retains its own source band identity and absolute Ha
     * energies. These arrays are borrowed, constant for all G tiles at k,
     * and valid only during the sink callback. Original/shadow are NOT
     * implicitly gauge aligned. Spin uses the producer SCFOUT convention.
     */
    int source_spin;
    const size_t *original_source_band_ids0; /* [n_original_band] */
    const double *original_energy_ha;        /* [n_original_band] */
    const size_t *shadow_source_band_ids0;   /* [n_shadow], else NULL */
    const double *shadow_energy_ha;          /* [n_shadow], else NULL */
    /* Explicit source-original CWF window, independent of exported KS. */
    OMXBandWindow original_cwf_window;
} OMXP1G2NativeGTileView;

/*
 * The consumer returns OMX_OK or an error. A failing consumer aborts the
 * stream, leaves result untouched, and may have seen earlier tiles.
 * No rollback of prior consumer side effects is implied.
 * Provenance/SHA is validated by the outer source-native adapter.
 */
typedef OMXStatus (*OMXP1G2NativeGTileSink)(
    const OMXP1G2NativeGTileView *tile, void *user);

typedef struct {
    const OMXInputSCFOUT *scf;
    const OMXInputOpenMX *input;
    const OMXInputPAO *species_pao;
    size_t n_species;
    double k_frac[3];
    double ecut_ry;
    size_t tile_g;
    size_t max_g_work_bytes;
    size_t n_ao, n_selected, n_cwf, n_shadow;
    const OMXInputComplex *c_original; /* [n_ao][n_selected] */
    const OMXInputComplex *q_original; /* [n_selected][n_cwf] */
    const OMXInputComplex *c_shadow;   /* [n_ao][n_shadow] or NULL */
    /* Optional source-native handoff. Null sink preserves old behavior. */
    size_t source_k_index0, source_n_irr, source_band_start1;
    OMXP1G2NativeGTileSink sink;
    void *sink_user;
    /* Optional only when sink=NULL; otherwise required and fail-closed. */
    int source_spin;
    const size_t *original_source_band_ids0;
    size_t original_ids_capacity;
    const double *original_energy_ha;
    size_t original_energy_capacity;
    const size_t *shadow_source_band_ids0;
    size_t shadow_ids_capacity;
    const double *shadow_energy_ha;
    size_t shadow_energy_capacity;
} OMXP1G2GStreamRequest;

typedef struct {
    size_t n_g, n_tile, peak_g_work_bytes;
    double max_cwf_assoc_delta;
    unsigned long long digest; /* deterministic FNV-1a of G and PW rows */
} OMXP1G2GStreamResult;

OMXStatus omx_p1g2_native_g_stream(const OMXP1G2GStreamRequest *request,
                                    OMXP1G2GStreamResult *result);

/*
 * Additive source-native windowed endpoint; existing callers are unchanged.
 * The legacy request's n_selected is the declared original exported KS
 * count in this mode (e.g. 25), whereas the original CWF Q has exactly
 * original_cwf_window.n_window_band rows (e.g. hard 21..25 = 5).
 * The window is an offset into the original exported source band IDs;
 * no shadow KS coefficients enter the original CWF rotation.
 */
typedef struct {
    const OMXP1G2GStreamRequest *source;
    OMXBandWindow original_cwf_window;
} OMXP1G2GWindowedRequest;

OMXStatus omx_p1g2_native_g_stream_windowed(
    const OMXP1G2GWindowedRequest *request,
    OMXP1G2GStreamResult *result);

#ifdef __cplusplus
}
#endif
#endif
