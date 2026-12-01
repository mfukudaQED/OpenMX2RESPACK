/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_NATIVE_K_INDEX_H
#define OMX_P1G2_NATIVE_K_INDEX_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Parse producer-native irreducible kloop IDs from the OpenMX .out
 * eigenvalue section. Require one contiguous 0..nIrr-1 source sequence,
 * each followed by its printed k1/k2/k3 fractional coordinate.
 *
 * Source .out prints k coordinates to five decimal places. Therefore the
 * selected fractional k is approximate and must be compared against the
 * higher precision per-k meta with a print-precision tolerance.
 *
 * The caller must SHA-pin the .out and bind it to the same-run ELF,
 * original input, restart, source k metadata, evec and eigen records.
 * This API never infers full-k, TR operations or any band mapping.
 * n_irr and k_frac_printed remain unchanged on failure.
 */
OMXStatus omx_p1g2_native_k_index_from_source_out(
    const char *source_out_path, size_t requested_k0,
    size_t *n_irr, double k_frac_printed[3],
    char *error, size_t error_capacity);

/*
 * Read all printed native kloop fractional coordinates in one producer scan.
 * expected_n_irr comes from the previously validated source .out record count.
 * Coordinates are row-major [expected_n_irr][3], with a capacity in doubles.
 * The caller's buffer remains byte-identical on any failed validation.
 * This does not synthesize full-k/TR points or verify KS gauge.
 */
OMXStatus omx_p1g2_native_k_coords_from_source_out(
    const char *source_out_path, size_t expected_n_irr,
    double *k_frac_flat, size_t coord_capacity,
    char *error, size_t error_capacity);

#ifdef __cplusplus
}
#endif

#endif
