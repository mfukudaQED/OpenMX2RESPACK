/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_KS_OPENMX_ELPA2_OPTIN_H
#define OMX_KS_OPENMX_ELPA2_OPTIN_H
#include "omx_input.h"
#include "omx_types.h"
#define OMX_ELPA2_BACKEND "OPENMX-ELPA2-RAW-CANONICAL-FULL-LP64-SELF-V1"
typedef struct {
    char input_sha256[65],scfout_sha256[65],contract_sha256[65];
    size_t native_k0;
    double k_frac[3];
} OMXELPA2Source;
typedef struct {
    size_t n_ao,h_capacity,s_capacity,ids_capacity,c_capacity,energy_capacity,work_limit_bytes;
    const OMXInputComplex *h_raw,*s_raw;
    const size_t *band_ids0;
    const OMXELPA2Source *source,*expected_source;
    OMXInputComplex *c_ao_band;
    double *energy_ha;
    int requested_threads;
} OMXELPA2Request;
typedef struct {
    OMXELPA2Source source;
    size_t n_ao,n_band,explicit_workspace_bytes;
    int nblk,observed_team;
    double overlap_min,overlap_max,raw_h_anti,raw_s_anti,raw_s_gram,raw_residual;
} OMXELPA2Diagnostics;
/* Full spectrum only. The caller attests file/contract digests independently.
 * No change to raw input or outputs on failure. External library allocations
 * are not included in the explicit workspace limit. */
OMXStatus omx_ks_openmx_elpa2_optin_solve(const OMXELPA2Request *,OMXELPA2Diagnostics *);
/* Private runtime boundary; a mock can be linked for API-only unit tests. */
OMXStatus omx_elpa2_runtime_full(int n,int nb,int threads,const OMXInputComplex *h,
    const OMXInputComplex *s,OMXInputComplex *c,double *e,double *se,int *team);
#endif
