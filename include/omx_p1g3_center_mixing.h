/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_CENTER_MIXING_H
#define OMX_P1G3_CENTER_MIXING_H

#include "omx_kmap.h"

#include <complex.h>
#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Source-attested scalar CWF center-phase adapter. This does NOT derive
 * orbital representation or time reversal action: the caller MUST provide
 * an independently validated orbital_unitary matrix from source guides,
 * after any needed antiunitary orbital transformation. The center metadata
 * and symmetry must also be independently source-authenticated.
 *
 * With k_target = s R_recip k_source - L and direct fractional rotation D,
 * for each nonzero orbital-unitary entry a -> b enforce
 *       D r_source[a] + tau = r_target[b] + T_ab
 * with integral lattice translation T_ab. Build
 *       U[a,b] = orbital_unitary[a,b] exp(i 2pi k_target . T_ab).
 * The resulting matrix must be unitary (<=1e-8).
 *
 * The G-dependent official make_C0 translation factor remains the separate
 * responsibility of omx_p1g3_expand_scalar_wan_k; caller must not apply it
 * twice. Not yet verified for a generic nonsymmorphic/spinor source.
 *
 * Inputs are borrowed read-only; output is row-major src_a,target_b and
 * remains unchanged on failure. Matrix storage is caller-owned.
 */
OMXStatus omx_p1g3_build_center_mixing(
    const OMXKSymmetry *operation,
    const int32_t direct_rotation[3][3],
    const int64_t bz_shift[3],
    const double source_k[3], const double target_k[3],
    const double (*source_centers)[3],
    const double (*target_centers)[3], size_t n_cwf,
    const double complex *orbital_unitary,
    double tolerance,
    double complex *result, size_t result_capacity);

#ifdef __cplusplus
}
#endif

#endif
