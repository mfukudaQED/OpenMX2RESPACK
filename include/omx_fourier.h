/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_FOURIER_H
#define OMX_FOURIER_H

#include "omx_input.h"
#include "omx_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 algebraic G-tile kernel. All matrices are dense row-major complex128
 * represented as explicit (real, imag) pairs. All pointers are borrowed;
 * the caller owns disjoint input and output buffers. Capacities count elements.
 *
 * b_ga       : [n_g][n_ao], PAO-to-PW coefficients for this G tile
 * c_ab       : [n_ao][n_band], KS coefficients at this same k
 * t_wa       : [window.n_window_band][n_cwf], CWF polar rotation
 * ks_gb      : [n_g][n_band], all KS bands (output)
 * cwf_ga     : [n_g][n_cwf], correlated orbitals (output)
 *
 * This routine implements only B*C and (B*C)_window*T. It does not derive
 * B from PAOs, diagonalize H/S, or establish physical KS/AMN/CWF gauge
 * equivalence. In particular, supplying the original AMN-derived rotation
 * with a re-diagonalized KS basis is NOT permitted without separate proof.
 */
typedef struct {
    size_t n_g, n_ao, n_band, n_cwf;
    OMXBandWindow window;
    const OMXInputComplex *b_ga;
    size_t b_capacity;
    const OMXInputComplex *c_ab;
    size_t c_capacity;
    const OMXInputComplex *t_wa;
    size_t t_capacity;
    OMXInputComplex *ks_gb;
    size_t ks_capacity;
    OMXInputComplex *cwf_ga;
    size_t cwf_capacity;
} OMXPWTile;

OMXStatus omx_pw_project_tile(const OMXPWTile *tile);

/*
 * Independent KS-only G-tile output. In a dual-gauge source run, the original
 * CWF rotation MUST be applied only to original source KS coefficients;
 * independently exported shadow KS bands go through this separate endpoint.
 * Each pointer is borrowed and capacities are complex128 element counts.
 */
typedef struct {
    size_t n_g, n_ao, n_band;
    const OMXInputComplex *b_ga;
    size_t b_capacity;
    const OMXInputComplex *c_ab;
    size_t c_capacity;
    OMXInputComplex *ks_gb;
    size_t ks_capacity;
} OMXPWKSOnlyTile;

OMXStatus omx_pw_project_ks_only_tile(const OMXPWKSOnlyTile *tile);

#ifdef __cplusplus
}
#endif
#endif
