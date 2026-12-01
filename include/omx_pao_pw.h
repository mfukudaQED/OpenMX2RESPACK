/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_PAO_PW_H
#define OMX_PAO_PW_H

#include "omx_fourier.h"
#include "omx_openmx_dat.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Physical PAO -> plane-wave B[G,AO] for scalar OpenMX 4.0.1, l <= 3.
 * Read-only SCFOUT geometry and OpenMX input species/AO order are verified;
 * each species PAO must have been read and authenticated by the caller.
 *
 * B_G,mu = 4*pi/sqrt(Omega) * (-i)^l * Y_lm(q_hat)
 *          * exp(-i q . tau_mu) * integral dr r^2 R_ls(r) j_l(qr).
 * q = sum_j (k_frac[j] + G_j) * reciprocal_inv_bohr[j].
 *
 * Output is row-major [n_g][n_ao], complex128 pairs; no FFT or symmetry.
 * All arrays are borrowed; on error the output is unchanged.
 * M3 source formula and small-G reference are independent of this API.
 */
typedef struct {
    const OMXInputSCFOUT *scf;
    const OMXInputOpenMX *input;
    const OMXInputPAO *species_pao; /* contiguous [n_species] */
    size_t pao_capacity;
    const OMXGList *g_list;
    double k_frac[3];
    OMXInputComplex *b_ga;
    size_t b_capacity;
} OMXPAOPWBuild;

OMXStatus omx_pao_pw_build(const OMXPAOPWBuild *request);

#ifdef __cplusplus
}
#endif

#endif
