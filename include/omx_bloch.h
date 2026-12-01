/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_BLOCH_H
#define OMX_BLOCH_H

#include "omx_input.h"
#include "omx_ks.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 OpenMX scalar, SOC-free Bloch summation:
 * H_{mu,nu}(k) = sum_R H_{mu,nu}(R) exp(+i*2*pi*k_frac.R)
 * and likewise S(k). k is in fractional reciprocal-lattice units, R is
 * SCFOUT atv_ijk integer cell translation. There is NO additional phase
 * involving atomic positions, consistent with OpenMX Band_DFT_Col.
 *
 * Source: OpenMX 4.0.1/source/Band_DFT_Col_Optical_ScaLAPACK.c,
 * kRn/si/co/H1/S1 loops around lines 769-840 and 1465-1536.
 *
 * All input pointers are borrowed. Output is a caller-owned dense row-major
 * complex matrix [n_ao][n_ao]. Input source is already parsed SCFOUT v3.
 * No implicit Hermitian repair or diagonalization. On failure, neither
 * output buffer is guaranteed to contain usable values.
 */
typedef struct {
    const OMXInputSCFOUT *scf;
    double k_frac[3];
    OMXInputComplex *h_k, *s_k;
    size_t h_capacity, s_capacity;
} OMXBlochBuild;

typedef struct {
    double max_h_hermiticity;
    double max_s_hermiticity;
    size_t blocks_accumulated;
} OMXBlochDiagnostics;

OMXStatus omx_bloch_build(const OMXBlochBuild *request,
                          OMXBlochDiagnostics *diagnostics);

/*
 * Compare selected source OpenMX CWF .eig bands (relative to ChemP in eV)
 * with full KS energies in Ha at an EXPLICIT k index and global band start.
 * source_eig has [n_k][n_band] values, not necessarily all KS bands.
 * The caller must independently establish the native k-point order and
 * provenance of band_start; a comparison is NOT a KS/CWF gauge check.
 * Atomic unit conversion is the OpenMX eV2Hartree=27.2113845 constant.
 */
typedef struct {
    const OMXInputCWF *source_eig;
    size_t source_k_index, source_band_start;
    const double *ks_energies_ha;
    size_t n_ks, energy_capacity;
    double chemical_potential_ha;
    double absolute_tol_ev;
} OMXEIGCompare;

typedef struct {
    double max_abs_difference_ev;
    size_t compared_bands;
} OMXEIGDiagnostics;

OMXStatus omx_compare_openmx_cwf_eig(const OMXEIGCompare *request,
                                     OMXEIGDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
