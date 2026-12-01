/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_fresh_scf_ks_source.h"

#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

static int source_sha_valid(const char *p)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(p);
#else
    size_t i;
    if(!p)return 0;
    for(i=0;i<64;++i)
        if(!((p[i]>='0' && p[i]<='9') ||
             (p[i]>='a' && p[i]<='f')))
            return 0;
    return p[64]=='\0';
#endif
}

static int k_equal(const double a[3],const double b[3])
{
    size_t i;
    for(i=0;i<3;++i)
        if(!isfinite(a[i]) || !isfinite(b[i]) ||
           fabs(a[i]-b[i])>1e-12)
            return 0;
    return 1;
}

OMXStatus omx_p1g2_fresh_scf_ks_to_cwf(
    const OMXP1G2FreshSCFSession *session,
    const OMXP1G2FreshKSAtK *point,
    size_t n_cwf,
    const OMXP1G2FreshSCFKSOutputs *out)
{
    OMXP1G2FreshWindowSource source={0};
    OMXP1G2FreshKSCWFRequest core={0};
    OMXBandWindow expected={0};
    OMXStatus st;
    size_t i,n_ao,n_band;
    const double gamma[3]={0.0,0.0,0.0};

    if(!session || !point || !out ||
       !session->input || !session->fresh_scfout ||
       !session->gamma_energy_ha || !session->source_k_frac ||
       !session->ao_guides ||
       !point->raw_s || !point->ks_c || !point->energy_ha ||
       !out->window_weights || !out->weighted_amn ||
       !out->polar_q || !out->cwf_ao || !out->h_cwf ||
       !out->accepted_window || !out->accepted_native_k_index ||
       !out->diagnostics)
        return OMX_E_NULL;
    if(!source_sha_valid(session->fresh_dat_sha256) ||
       !source_sha_valid(session->fresh_scfout_sha256) ||
       !source_sha_valid(session->fresh_ks_source_sha256) ||
       !source_sha_valid(point->fresh_scfout_sha256) ||
       !source_sha_valid(point->fresh_ks_source_sha256))
        return OMX_E_RANGE;
    /* Exact per-source identity and original KS band/AO gauge provenance. */
    if(strcmp(session->fresh_scfout_sha256,
              point->fresh_scfout_sha256)!=0 ||
       strcmp(session->fresh_ks_source_sha256,
              point->fresh_ks_source_sha256)!=0)
        return OMX_E_GEOMETRY;

    n_ao=session->input->n_ao;
    n_band=session->n_gamma_band;
    if(!n_ao || !n_band || !n_cwf ||
       session->input->cwf_guide_mode!=2 ||
       n_band>n_ao || n_cwf>n_band ||
       !session->n_k ||
       session->k_capacity<session->n_k ||
       point->native_k_index>=session->n_k ||
       session->gamma_capacity<n_band ||
       session->fresh_scfout->n_atom!=session->input->n_atom ||
       session->fresh_scfout->n_ao!=n_ao ||
       session->fresh_scfout->spin!=0 ||
       session->fresh_scfout->version!=3 ||
       point->n_ao!=n_ao || point->n_band!=n_band ||
       n_ao>SIZE_MAX/n_ao || n_ao>SIZE_MAX/n_band ||
       n_ao>SIZE_MAX/n_cwf ||
       n_band>SIZE_MAX/n_cwf ||
       point->raw_s_capacity<n_ao*n_ao ||
       point->ks_capacity<n_ao*n_band ||
       point->energy_capacity<n_band ||
       session->guide_capacity<n_ao*n_cwf)
        return OMX_E_RANGE;
    if(!k_equal(session->gamma_k_frac,gamma) ||
       !k_equal(session->source_k_frac[point->native_k_index],
                point->k_frac))
        return OMX_E_GEOMETRY;
    for(i=0;i<n_band;++i) {
        if(!isfinite(point->energy_ha[i]))
            return OMX_E_NONFINITE;
        if(i && point->energy_ha[i]<point->energy_ha[i-1])
            return OMX_E_GEOMETRY;
    }
    source.input=session->input;
    source.gamma_energies_ha=session->gamma_energy_ha;
    source.n_gamma_energies=n_band;
    source.chemical_potential_ha=
        session->fresh_scfout->chemical_potential_ha;
    source.fermi_kbt0_ev=session->fermi_kbt0_ev;
    source.fermi_kbt1_ev=session->fermi_kbt1_ev;
    source.fermi_bound=session->fermi_bound;
    st=omx_p1g2_fresh_window_select(&source,n_cwf,&expected);
    if(st!=OMX_OK)return st;

    core.n_ao=n_ao;
    core.n_band=n_band;
    core.n_cwf=n_cwf;
    core.window=expected;
    core.s=point->raw_s;
    core.s_capacity=point->raw_s_capacity;
    core.ks_full=point->ks_c;
    core.ks_capacity=point->ks_capacity;
    core.ao_guides=session->ao_guides;
    core.guides_capacity=session->guide_capacity;
    core.energy_all_ha=point->energy_ha;
    core.energy_capacity=point->energy_capacity;
    core.weighted_amns=out->weighted_amn;
    core.amn_capacity=out->amn_capacity;
    core.polar_q=out->polar_q;
    core.q_capacity=out->q_capacity;
    core.cwf_ao=out->cwf_ao;
    core.cwf_capacity=out->cwf_capacity;
    core.h_cwf=out->h_cwf;
    core.h_capacity=out->h_capacity;
    /* The window function, not the external KS backend, sets weights. */
    st=omx_p1g2_fresh_windowed_cwf(
        &source,&core,out->window_weights,
        out->weights_capacity,out->diagnostics);
    if(st!=OMX_OK)return st;
    *out->accepted_window=expected;
    *out->accepted_native_k_index=point->native_k_index;
    return OMX_OK;
}
