/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_WAN_EXPAND_H
#define OMX_P1G3_WAN_EXPAND_H

#include "omx_kmap.h"

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Scalar/spinless RESPACK make_C0-compatible full-k CWF PW expansion.
 *
 * The source and target G lists must be authentic native make_KG0 lists
 * for source/target k, with k_target = s R k_source - bz_shift, s=+/-1.
 * Source coefficients are CWF-major, G-minor: src[a*nG+sourceG].
 * Mixing is an EXPLICITLY PROVENANCED, per-full-k unitary source-to-target
 * CWF transformation U[a*nCWF+b], row-major. Missing U is an error, even
 * when the caller expects symmetry to act trivially.
 * This function MUST NOT infer U from the old target coefficients.
 *
 * First apply the official fractional-translation factor exp(-i 2pi
 * G_target . tau) and antiunitary conjugation if s=-1, then right-multiply
 * by the provided U. Output layout is dst[b*nG+targetG], appropriate for
 * one official dir-wan/dat.wan full-k sequential record.
 *
 * This is not an SOC/spinor or arbitrary antiunitary representation API.
 * Do not call it for a genuine physical full-k expansion before the
 * native source operation, CWF gauge, U and centers have been attested.
 *
 * Fail-closed: output unchanged on failure, including nonunitary U,
 * incomplete/duplicate G, nonfinite data and overflow. The caller owns
 * disjoint source/target coefficient buffers and all inputs.
 */
OMXStatus omx_p1g3_expand_scalar_wan_k(
    const OMXKSymmetry *operation, const int64_t bz_shift[3],
    const OMXGList *source_g, const OMXGList *target_g,
    const double complex *source_coefficients, size_t n_cwf,
    const double complex *cwf_mixing, double complex *target_coefficients,
    size_t target_capacity);

#ifdef __cplusplus
}
#endif

#endif
