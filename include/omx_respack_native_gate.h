/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_RESPACK_NATIVE_GATE_H
#define OMX_RESPACK_NATIVE_GATE_H

#include "omx_g_cutoff.h"
#include "omx_native.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Audit the exact make_KG0 v2024.08.04 G ordering against an explicit
 * nG-length native dat.kg list and physical |k+G|^2 <= Ecut_Ry.
 * Official chiqw_sub.F:785-814 and wannier_sub.F:566-594 enumerate
 * G1, G2, G3 ascending with G3 fastest, each in [-150,150].
 *
 * Reuses the source ellipsoid G visitor instead of allocating an nG x nAO
 * matrix or evaluating the full 301^3 cube. This certifies order only for
 * source coordinates and reciprocal basis passed by the caller. It does
 * NOT guarantee corresponding dat.wfn coefficients use the same G index.
 * Verified count remains unchanged on any failure.
 */
OMXStatus omx_respack_check_makekg0_order(
    const OMXGCutoffRequest *request, const OMXGList *recorded,
    size_t *verified_count);

/*
 * Inspect the actual official GW Reader's dat.wfn record contract:
 * one int32 ncomp=1 header followed by one complex128[nG(k)] record per
 * irreducible k and band, G fastest. Fortran sequential little-endian
 * 4-byte signed markers are checked with bounded four-byte I/O and seek.
 * Entire payloads are NOT read; physical coefficients are NOT checked.
 * Caller owns FILE*; no writes or allocations.
 */
OMXStatus omx_respack_probe_wfn_records(
    FILE *stream, const size_t *n_g, size_t n_irr,
    size_t n_bands, size_t *verified_records);

/*
 * Native dir-wan/dat.wan single full-k payload:
 * complex128[nG(full)][nCWF] in Fortran G-fastest order, indexed
 * coefficients[cwf*n_g + g]. The caller writes the nCWF int32 header
 * separately once, using omx_native_write_i32_record(), and supplies
 * trustworthy full-native k order and counts. This API never infers or
 * generates TR/symmetry/center phases. It is one record per full k.
 */
OMXStatus omx_respack_write_wan_k_record(
    FILE *stream, const double complex *coefficients,
    size_t n_g, size_t n_cwf);

/*
 * GW m_rd_dat_wan.f90: rd_dat_wan() expects one int32 nCWF header
 * and then one complex128[nG(full_k)*nCWF] record per full k.
 * Strict marker/length/EOF gate, not numerical coefficient validation.
 * Full-k G lengths must be independently source-attested by caller.
 * verified_records remains untouched if any input or record is invalid.
 */
OMXStatus omx_respack_probe_wan_records(
    FILE *stream, const size_t *n_g_full, size_t n_full,
    size_t n_cwf, size_t *verified_records);

#ifdef __cplusplus
}
#endif
#endif
