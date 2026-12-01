/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_SOURCE_K_H
#define OMX_SOURCE_K_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 source-native irreducible k-point view, as specified in design v2
 * section 17.2. All arrays and the run digest are caller-owned and borrowed.
 * Capacities count elements; indices refer to original SOURCE KS bands.
 * Selected/diagnostic band IDs and source hard-window IDs are distinct sets;
 * neither set is inferred from the nonzero support of window weights.
 *
 * This API verifies structural consistency and digest syntax ONLY.
 * The caller must independently verify actual manifest bytes, source file
 * hashes, native k index/count, run identity, AO/guide meaning and KS gauge.
 * A successful return is not scientific/source provenance acceptance.
 * Neither a full-k index nor time-reversal information is synthesized.
 */
typedef struct {
    size_t source_k_index0, n_ao, n_source_band, n_cwf;
    double k_frac[3];
    size_t n_selected_band, n_window_band;
    const size_t *selected_source_band_ids0;
    size_t selected_ids_capacity;
    const size_t *window_source_band_ids0;
    size_t window_ids_capacity;
    const double *source_energy_ha; /* [n_source_band], absolute Ha */
    size_t source_energy_capacity;
    const OMXInputComplex *source_c_ao_band; /* [n_ao][n_source_band] */
    size_t source_c_capacity;
    const OMXInputComplex *source_guide_ao_cwf; /* [n_ao][n_cwf] */
    size_t source_guide_capacity;
    const double *window_weights; /* [n_window_band] */
    size_t weight_capacity;
    const char *run_manifest_sha256;
} OMXP1G2SourceKView;

/*
 * Fail-closed structural validation; no output mutation, I/O, MPI or
 * OpenMX execution. Do not use OMX_OK as a proof of verified provenance.
 */
OMXStatus omx_p1g2_source_k_validate(
    const OMXP1G2SourceKView *source, const OMXInputSCFOUT *scf,
    char *error, size_t error_capacity);

#ifdef __cplusplus
}
#endif
#endif
