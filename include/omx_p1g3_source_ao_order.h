/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_SOURCE_AO_ORDER_H
#define OMX_P1G3_SOURCE_AO_ORDER_H

#include "omx_openmx_dat.h"
#include "omx_types.h"

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Translate REAL OpenMX input species shell/radial/component metadata to
 * OMXBasis orbital entries in the producer's native AO index order:
 * atom, angular l=0..3, radial shell, OpenMX real component index.
 * OMXOrbital.m stores component_index - l, NOT magnetic m.
 * Per-species PAO SHA-256 values must have been authenticated against
 * the original PAO files by the caller; they are borrowed (not copied).
 *
 * The verified input and actual SCFOUT atom/AO metadata must match.
 * SOC, l>3, truncated/ambiguous shell metadata, or missing PAO provenance
 * is rejected. This metadata builder alone does not prove angular
 * matrices, OpenMX Bloch phase or CWF gauge.
 *
 * Output remains unchanged on failure. The caller constructs OMXBasis
 * using the input AO offsets, with the lifetime of input and PAO SHA
 * strings exceeding the lifetime of output.
 */
OMXStatus omx_p1g3_fill_source_ao_order(
    const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,
    const char *const *species_pao_sha256,
    size_t species_sha_capacity,
    OMXOrbital *orbitals,
    size_t orbital_capacity);

#ifdef __cplusplus
}
#endif
#endif
