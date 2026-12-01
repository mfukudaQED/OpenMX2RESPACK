/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_REAL_ANGULAR_H
#define OMX_P1G3_REAL_ANGULAR_H

#include "omx_input.h"
#include "omx_types.h"

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Exact source-documented REAL angular component order, not magnetic m:
 * l=0 [s]; l=1 [x,y,z];
 * l=2 [3z^2-r^2,x^2-y^2,xy,xz,yz];
 * l=3 [z(5z^2-3r^2),x(5z^2-r^2),y(5z^2-r^2),
 *      z(x^2-y^2),xyz,x(x^2-3y^2),y(3x^2-y^2)].
 * Normalizations and order follow official OpenMX Set_Orbitals_Grid.c.
 * Existing OMXOrbital.m stores (component_index - l) in this adapter,
 * NOT the conventional spherical-harmonic magnetic quantum number.
 * This convention must be checked against the actual source AO ordering.
 */
OMXStatus omx_p1g3_real_harmonics(int l, const double direction[3],
                                 double components[7]);

/*
 * Build the real scalar D_l[source_component][target_component] matrix
 * from a physically metric-preserving crystallographic direct rotation.
 * The Cartesian rotation is constructed using source direct and reciprocal
 * lattice vectors, NOT assumed equal to the fractional rotation.
 * We solve the sampled real harmonic covariance
 *   Y_a(R_cart^-1 r) = sum_b D_l[a,b] Y_b(r)
 * with deterministic independent holdout residual and orthogonality gates.
 * Supported l=0..3 only, as documented in current official OpenMX source.
 * Missing/unsupported angular functions fail rather than be guessed.
 * Result must be at least (2l+1)^2 complex128 entries and remains
 * unchanged on failure. The spinor/SOC representation is not handled.
 */
OMXStatus omx_p1g3_real_angular_rotation(
    const OMXInputSCFOUT *scf, const int32_t direct_rotation[3][3],
    int l, double tolerance, double complex *d_out, size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
