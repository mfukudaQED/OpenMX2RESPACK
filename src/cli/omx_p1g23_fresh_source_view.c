/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_fresh_source_view.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

static int equal_k(const double a[3], const double b[3])
{
    size_t j;
    for (j=0;j<3;++j)
        if (!isfinite(a[j]) || !isfinite(b[j]) ||
            fabs(a[j]-b[j])>1e-12) return 0;
    return 1;
}

OMXStatus omx_p1g23_fresh_source_view_bind(
    const OMXP1G23FreshSourceViewInput *r,
    OMXP1G23FreshSourceView *out)
{
    OMXP1G23FreshSourceView prepared={0};
    OMXP1G2FreshWindowSource window_source={0};
    OMXBandWindow expected={0}, accepted;
    OMXStatus status;
    const OMXP1G2FreshSCFSession *s;
    const OMXP1G2FreshKSAtK *k;
    const OMXP1G2FreshSCFKSOutputs *c;
    size_t i,n_ao,n_band,n_cwf,n_window;
    char error[128];

    if (!r || !out) return OMX_E_NULL;
    if (out->source_g.scf || out->windowed.source ||
        out->source_view.source_c_ao_band || out->source_window.t_window_cwf)
        return OMX_E_RANGE;
    s=r->session; k=r->ks; c=r->cwf; n_cwf=r->n_cwf;
    if (!s || !k || !c || !r->species_pao ||
        !r->n_species || !n_cwf || !r->run_manifest_sha256 ||
        !s->input || !s->fresh_scfout || !s->ao_guides ||
        !s->source_k_frac || !s->gamma_energy_ha ||
        !s->fresh_dat_sha256 || !s->fresh_scfout_sha256 ||
        !s->fresh_ks_source_sha256 ||
        !k->fresh_scfout_sha256 || !k->fresh_ks_source_sha256 ||
        !k->raw_s || !k->ks_c || !k->energy_ha ||
        !c->accepted_window || !c->accepted_native_k_index ||
        !c->polar_q || !c->window_weights ||
        !r->selected_band_ids0 || !r->window_band_ids0 ||
        !r->t_window_cwf)
        return OMX_E_NULL;
    if (strcmp(s->fresh_scfout_sha256,k->fresh_scfout_sha256)!=0 ||
        strcmp(s->fresh_ks_source_sha256,k->fresh_ks_source_sha256)!=0)
        return OMX_E_GEOMETRY;

    n_ao=s->input->n_ao; n_band=s->n_gamma_band;
    if (s->input->cwf_guide_mode!=2 ||
        s->fresh_scfout->spin!=0 || s->fresh_scfout->version!=3)
        return OMX_E_UNSUPPORTED;
    if (!n_ao || !n_band || n_band>n_ao || n_cwf>n_band ||
        r->n_species!=s->input->n_species ||
        !s->n_k || s->k_capacity<s->n_k ||
        k->native_k_index>=s->n_k ||
        k->n_ao!=n_ao || k->n_band!=n_band ||
        *c->accepted_native_k_index!=k->native_k_index ||
        n_ao>SIZE_MAX/n_ao || n_ao>SIZE_MAX/n_band ||
        n_ao>SIZE_MAX/n_cwf ||
        k->raw_s_capacity<n_ao*n_ao ||
        k->ks_capacity<n_ao*n_band ||
        k->energy_capacity<n_band ||
        s->gamma_capacity<n_band ||
        s->guide_capacity<n_ao*n_cwf ||
        r->selected_ids_capacity<n_band ||
        !isfinite(r->pw_cutoff_ry) || r->pw_cutoff_ry<=0 ||
        !r->tile_g || !r->max_g_work_bytes)
        return OMX_E_RANGE;
    if (s->fresh_scfout->n_ao!=n_ao ||
        s->fresh_scfout->n_atom!=s->input->n_atom ||
        !equal_k(k->k_frac,s->source_k_frac[k->native_k_index]))
        return OMX_E_GEOMETRY;

    window_source.input=s->input;
    window_source.gamma_energies_ha=s->gamma_energy_ha;
    window_source.n_gamma_energies=n_band;
    window_source.chemical_potential_ha=
        s->fresh_scfout->chemical_potential_ha;
    window_source.fermi_kbt0_ev=s->fermi_kbt0_ev;
    window_source.fermi_kbt1_ev=s->fermi_kbt1_ev;
    window_source.fermi_bound=s->fermi_bound;
    status=omx_p1g2_fresh_window_select(&window_source,n_cwf,&expected);
    if (status!=OMX_OK) return status;
    accepted=*c->accepted_window;
    if (accepted.band_start!=expected.band_start ||
        accepted.n_window_band!=expected.n_window_band ||
        !accepted.n_window_band ||
        accepted.n_window_band>n_band ||
        accepted.band_start>n_band-accepted.n_window_band)
        return OMX_E_GEOMETRY;

    n_window=accepted.n_window_band;
    if (n_window>SIZE_MAX/n_cwf ||
        r->window_ids_capacity<n_window ||
        r->t_capacity<n_window*n_cwf ||
        c->weights_capacity<n_window ||
        c->q_capacity<n_window*n_cwf)
        return OMX_E_CAPACITY;

    for (i=0;i<n_band;++i)
        if (!isfinite(k->energy_ha[i]) ||
            (i && k->energy_ha[i]<k->energy_ha[i-1]))
            return OMX_E_GEOMETRY;
    for (i=0;i<n_window;++i)
        if (!isfinite(c->window_weights[i]) ||
            c->window_weights[i]<0.0)
            return OMX_E_WEIGHT;
    for (i=0;i<n_window*n_cwf;++i)
        if (!isfinite(c->polar_q[i].real) ||
            !isfinite(c->polar_q[i].imag))
            return OMX_E_NONFINITE;

    /*
     * Source buffer dimensions are already checked. Populate only caller
     * scratch; these bytes are invalid after a failed return.
     */
    for (i=0;i<n_band;++i) r->selected_band_ids0[i]=i;
    for (i=0;i<n_window;++i)
        r->window_band_ids0[i]=accepted.band_start+i;
    for (i=0;i<n_window*n_cwf;++i)
        r->t_window_cwf[i]=
            c->polar_q[i].real+I*c->polar_q[i].imag;

    prepared.source_view.source_k_index0=k->native_k_index;
    prepared.source_view.n_ao=n_ao;
    prepared.source_view.n_source_band=n_band;
    prepared.source_view.n_cwf=n_cwf;
    memcpy(prepared.source_view.k_frac,k->k_frac,
           sizeof(prepared.source_view.k_frac));
    prepared.source_view.n_selected_band=n_band;
    prepared.source_view.n_window_band=n_window;
    prepared.source_view.selected_source_band_ids0=r->selected_band_ids0;
    prepared.source_view.selected_ids_capacity=r->selected_ids_capacity;
    prepared.source_view.window_source_band_ids0=r->window_band_ids0;
    prepared.source_view.window_ids_capacity=r->window_ids_capacity;
    prepared.source_view.source_energy_ha=k->energy_ha;
    prepared.source_view.source_energy_capacity=k->energy_capacity;
    prepared.source_view.source_c_ao_band=k->ks_c;
    prepared.source_view.source_c_capacity=k->ks_capacity;
    prepared.source_view.source_guide_ao_cwf=s->ao_guides;
    prepared.source_view.source_guide_capacity=s->guide_capacity;
    prepared.source_view.window_weights=c->window_weights;
    prepared.source_view.weight_capacity=c->weights_capacity;
    prepared.source_view.run_manifest_sha256=r->run_manifest_sha256;
    status=omx_p1g2_source_k_validate(&prepared.source_view,
                                      s->fresh_scfout,error,sizeof(error));
    if (status!=OMX_OK) return status;

    prepared.source_g.scf=s->fresh_scfout;
    prepared.source_g.input=s->input;
    prepared.source_g.species_pao=r->species_pao;
    prepared.source_g.n_species=r->n_species;
    memcpy(prepared.source_g.k_frac,k->k_frac,
           sizeof(prepared.source_g.k_frac));
    prepared.source_g.ecut_ry=r->pw_cutoff_ry;
    prepared.source_g.tile_g=r->tile_g;
    prepared.source_g.max_g_work_bytes=r->max_g_work_bytes;
    prepared.source_g.n_ao=n_ao;
    prepared.source_g.n_selected=n_band;
    prepared.source_g.n_cwf=n_cwf;
    prepared.source_g.c_original=k->ks_c;
    prepared.source_g.q_original=c->polar_q;
    prepared.source_g.source_k_index0=k->native_k_index;
    prepared.source_g.source_n_irr=s->n_k;
    prepared.source_g.source_band_start1=1;
    prepared.source_g.original_source_band_ids0=r->selected_band_ids0;
    prepared.source_g.original_ids_capacity=r->selected_ids_capacity;
    prepared.source_g.original_energy_ha=k->energy_ha;
    prepared.source_g.original_energy_capacity=k->energy_capacity;
    prepared.source_g.source_spin=0;
    prepared.windowed.original_cwf_window=accepted;
    prepared.source_window.n_excluded=accepted.band_start;
    prepared.source_window.n_window=n_window;
    prepared.source_window.t_window_cwf=r->t_window_cwf;
    prepared.source_window.t_capacity=r->t_capacity;

    *out=prepared;
    out->windowed.source=&out->source_g;
    return OMX_OK;
}


OMXStatus omx_p1g23_fresh_source_batch_bind(
    const OMXP1G23FreshSourceBatch *batch,
    OMXP1G23SerialRequest *output)
{
    OMXP1G23SerialRequest accepted={0};
    OMXP1G23SourceIndexMap mapping={0};
    const OMXP1G23FreshSourceView *first;
    size_t i,j,n,nb,nc;
    OMXStatus status;

    if (!batch || !output) return OMX_E_NULL;
    if (output->source_views || output->source_requests ||
        output->source_windows || output->points ||
        output->source_index.native_by_respack_irr)
        return OMX_E_RANGE;
    if (!batch->selection || !batch->fresh_respack_order ||
        !batch->views || !batch->requests || !batch->windows ||
        !batch->selection->native_by_respack_irr)
        return OMX_E_NULL;
    n=batch->n_respack_irr;
    if (!n || batch->selection->n_respack_irr!=n ||
        batch->capacity<n ||
        batch->selection->n_openmx_native<n)
        return OMX_E_CAPACITY;
    first=batch->fresh_respack_order[0];
    if (!first || !first->source_view.run_manifest_sha256 ||
        !first->source_g.scf || !first->source_g.input)
        return OMX_E_NULL;
    nb=first->source_view.n_source_band;
    nc=first->source_view.n_cwf;
    if (!nb || !nc || nb>first->source_view.n_ao)
        return OMX_E_RANGE;
    for (i=0;i<n;++i) {
        const OMXP1G23FreshSourceView *view=batch->fresh_respack_order[i];
        if (!view || !view->source_view.run_manifest_sha256 ||
            !view->windowed.source || !view->source_window.t_window_cwf ||
            !view->source_g.q_original)
            return OMX_E_NULL;
        if (view->windowed.source!=&view->source_g ||
            view->source_view.source_k_index0!=
                batch->selection->native_by_respack_irr[i] ||
            view->source_g.source_k_index0!=
                batch->selection->native_by_respack_irr[i] ||
            view->source_g.source_n_irr!=
                batch->selection->n_openmx_native ||
            view->source_view.n_source_band!=nb ||
            view->source_view.n_selected_band!=nb ||
            view->source_view.n_cwf!=nc ||
            view->source_g.n_selected!=nb || view->source_g.n_cwf!=nc ||
            view->source_g.scf!=first->source_g.scf ||
            view->source_g.input!=first->source_g.input ||
            strcmp(view->source_view.run_manifest_sha256,
                   first->source_view.run_manifest_sha256)!=0 ||
            view->source_window.n_window!=
                view->windowed.original_cwf_window.n_window_band ||
            view->source_window.n_excluded!=
                view->windowed.original_cwf_window.band_start)
            return OMX_E_GEOMETRY;
        for (j=0;j<3;++j)
            if (view->source_view.k_frac[j]!=view->source_g.k_frac[j])
                return OMX_E_GEOMETRY;
        batch->views[i]=view->source_view;
        batch->requests[i]=view->windowed;
        batch->windows[i]=view->source_window;
    }
    mapping.native_by_respack_irr=batch->selection->native_by_respack_irr;
    mapping.mapping_capacity=n;
    mapping.n_openmx_native=batch->selection->n_openmx_native;
    status=omx_p1g23_source_index_validate(
        &mapping,batch->views,n);
    if (status!=OMX_OK) return status;
    accepted.source_views=batch->views;
    accepted.source_view_count=n;
    accepted.source_requests=batch->requests;
    accepted.source_request_count=n;
    accepted.source_windows=batch->windows;
    accepted.source_window_count=n;
    accepted.n_ks=nb;
    accepted.n_cwf=nc;
    accepted.source_index=mapping;
    *output=accepted;
    return OMX_OK;
}
