/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_AO_SYMMETRY_H
#define OMX_P1G3_AO_SYMMETRY_H

#include "omx_kmap.h"

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Construct a spinless AO symmetry matrix from source-authenticated sites,
 * native atom-wise AO offsets and supplied local orbital representation.
 *
 * The operation MUST pass omx_kmap_validate_crystal_operation. The caller
 * provides one explicit dense local block per source atom, row-major
 * [source_local_ao][target_local_ao]; blocks must come from the actual
 * source orbital convention, NOT be guessed from element labels.
 * Sites are matched by species and fractional coordinates modulo integers.
 * An ambiguous match, unmatched site, unequal source/target AO dimensions,
 * missing orbital block, or malformed local data causes failure.
 *
 * With D r_source + tau = r_target + T, the native AO Bloch
 * cell-periodic convention used by this adapter is:
 *   action[target_ao][source_ao] =
 *       local_block[source_ao][target_ao] * exp(-i2pi*k_target.T).
 * This sign is required by the +i2pi k.R SCFOUT Bloch H(k)/S(k)
 * convention in omx_bloch_build, and is independently checked against
 * the genuine scalar SrVO3 overlap metric under 48 operations.
 * Its applicability to a given OpenMX AO Bloch gauge must be independently
 * validated before physical production use. The TR conjugation of SOURCE
 * guide coefficients is performed by omx_p1g3_derive_guide_unitary, not here.
 *
 * The caller must NOT duplicate this translation phase in a subsequent
 * center-mixing stage. Output is unchanged on all failures.
 */
typedef struct {
    const OMXCrystal *crystal;
    const OMXKSymmetry *operation;
    const int32_t (*direct_rotation)[3];
    const size_t *atom_ao_offsets;
    size_t offset_capacity;
    size_t n_ao;
    const double complex *const *local_orbital_blocks;
    size_t local_block_count;
    const size_t *local_block_capacities; /* complex128 elements per atom */
    size_t block_capacity_count;
    const double *target_k_frac; /* length 3 */
    double tolerance;
    double complex *ao_action;   /* [nAO][nAO] row-major target x source */
    size_t action_capacity;
} OMXP1G3AOActionRequest;

OMXStatus omx_p1g3_build_site_ao_action(
    const OMXP1G3AOActionRequest *request);

#ifdef __cplusplus
}
#endif

#endif
