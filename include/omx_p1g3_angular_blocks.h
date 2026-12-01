/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_ANGULAR_BLOCKS_H
#define OMX_P1G3_ANGULAR_BLOCKS_H

#include "omx_types.h"

#include <complex.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Assemble atom-local AO orbital action matrices for arbitrary source
 * angular/radial shell order. OMXBasis orbitals must come from source-verified
 * AO metadata (atom_index, species, l, m, radial_index, PAO SHA-256).
 *
 * Each angular action D_l is externally authenticated for the exact
 * real-spherical-harmonic convention used by the source producer. For
 * OpenMX AO order, OMXOrbital.m = component_index - l (it is NOT the
 * conventional magnetic quantum number); omx_p1g3_fill_source_ao_order
 * produces this encoding. Its
 * row-major entries are [source_m+l][target_m+l]. A D_l matrix must be
 * unitary. Every atom-local shell must contain exactly one m=-l..l.
 * Distinct radial shells never mix. Missing D_l or incomplete shells reject.
 *
 * This function never constructs D_l from guessed OpenMX m ordering, nor
 * builds atom site/k translations. Pass its output to
 * omx_p1g3_build_site_ao_action, with no other angular phase applied.
 * Local output arrays are caller-owned [source_local][target_local], and
 * NONE are modified if any input fails.
 */
typedef struct {
    int l;
    const double complex *source_to_target_m; /* [(2l+1)][(2l+1)] */
    size_t capacity;
} OMXP1G3AngularRepresentation;

OMXStatus omx_p1g3_build_local_angular_blocks(
    const OMXCrystal *crystal, const OMXBasis *basis,
    const OMXP1G3AngularRepresentation *representations,
    size_t n_representations,
    double complex *const *local_blocks,
    const size_t *local_capacities,
    size_t local_count,
    double tolerance);

#ifdef __cplusplus
}
#endif

#endif
