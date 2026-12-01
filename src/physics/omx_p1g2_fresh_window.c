/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_fresh_window.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define OPENMX_EV_PER_HA 27.2113845

static double smooth_poly(double x)
{
    /* Official openmx_common.c weight_CWF2, same Horner-free order. */
    return 1.0 - 6.0*x*x + 8.0*x*x*x - 3.0*x*x*x*x;
}

static double bounded_fermi(double x)
{
    /* Stable evaluation of 1/(exp(x)+1), with no overflow. */
    if(x>=0.0) {
        double y=exp(-x);
        return y/(1.0+y);
    }
    return 1.0/(1.0+exp(x));
}

static OMXStatus validate_source(const OMXP1G2FreshWindowSource *v)
{
    size_t i;
    const OMXInputOpenMX *m;
    if(!v || !v->input || !v->gamma_energies_ha)return OMX_E_NULL;
    m=v->input;
    if(!m->cwf_calc || !m->n_ao || !v->n_gamma_energies ||
       v->n_gamma_energies>m->n_ao ||
       !isfinite(v->chemical_potential_ha))
        return OMX_E_RANGE;
    if(m->cwf_window_kind!=1 && m->cwf_window_kind!=2)
        return OMX_E_UNSUPPORTED;
    if(m->cwf_window_value_count!=(m->cwf_window_kind==1?4u:2u))
        return OMX_E_RANGE;
    for(i=0;i<m->cwf_window_value_count;++i)
        if(!isfinite(m->cwf_window_values_ev[i]))
            return OMX_E_NONFINITE;
    if(m->cwf_window_kind==1) {
        const double *w=m->cwf_window_values_ev;
        if(!(w[0]<w[1] && w[1]<=w[2] && w[2]<w[3]))
            return OMX_E_RANGE;
    } else {
        if(!(m->cwf_window_values_ev[0]<
             m->cwf_window_values_ev[1]) ||
           !isfinite(v->fermi_kbt0_ev) ||
           !isfinite(v->fermi_kbt1_ev) ||
           !isfinite(v->fermi_bound) ||
           v->fermi_kbt0_ev<=0.0 || v->fermi_kbt1_ev<=0.0 ||
           v->fermi_bound<0.0 || v->fermi_bound>1.0)
            return OMX_E_RANGE;
    }
    for(i=0;i<v->n_gamma_energies;++i) {
        double e=v->gamma_energies_ha[i];
        if(!isfinite(e))return OMX_E_NONFINITE;
        if(i && e<v->gamma_energies_ha[i-1])
            return OMX_E_GEOMETRY;
    }
    return OMX_OK;
}

OMXStatus omx_p1g2_fresh_window_select(
    const OMXP1G2FreshWindowSource *v,
    size_t n_cwf, OMXBandWindow *output)
{
    OMXBandWindow w={0};
    OMXStatus st;
    size_t i,first=SIZE_MAX,last=SIZE_MAX;
    if(!output)return OMX_E_NULL;
    st=validate_source(v);
    if(st!=OMX_OK)return st;
    if(!n_cwf || n_cwf>v->n_gamma_energies)
        return OMX_E_RANGE;
    if(v->input->cwf_window_kind==2) {
        w.band_start=0;
        w.n_window_band=v->n_gamma_energies;
    } else {
        const double low=v->input->cwf_window_values_ev[0]/
                         OPENMX_EV_PER_HA;
        const double high=v->input->cwf_window_values_ev[3]/
                          OPENMX_EV_PER_HA;
        for(i=0;i<v->n_gamma_energies;++i) {
            double shifted=v->gamma_energies_ha[i]-
                           v->chemical_potential_ha;
            if(shifted>low && first==SIZE_MAX)first=i;
            if(shifted<high)last=i;
        }
        if(first==SIZE_MAX || last==SIZE_MAX || last<first)
            return OMX_E_RANGE;
        w.band_start=first;
        w.n_window_band=last-first+1;
    }
    if(w.n_window_band<n_cwf)return OMX_E_RANGE;
    *output=w;
    return OMX_OK;
}

OMXStatus omx_p1g2_fresh_window_weights(
    const OMXP1G2FreshWindowSource *v,
    const OMXBandWindow *window,
    const double *per_k_energies_ha, size_t energy_capacity,
    double *weights, size_t weight_capacity)
{
    size_t i;
    OMXStatus st;
    OMXBandWindow native={0};
    double *scratch=NULL;
    const double *edges;
    if(!window || !per_k_energies_ha || !weights)
        return OMX_E_NULL;
    st=omx_p1g2_fresh_window_select(v,1,&native);
    if(st!=OMX_OK)return st;
    if(window->band_start!=native.band_start ||
       window->n_window_band!=native.n_window_band ||
       !window->n_window_band ||
       window->band_start>v->n_gamma_energies ||
       window->n_window_band>v->n_gamma_energies-window->band_start)
        return OMX_E_RANGE;
    if(energy_capacity<v->n_gamma_energies ||
       weight_capacity<window->n_window_band)
        return OMX_E_CAPACITY;
    for(i=0;i<v->n_gamma_energies;++i)
        if(!isfinite(per_k_energies_ha[i]))
            return OMX_E_NONFINITE;
    if(window->n_window_band>
       SIZE_MAX/sizeof(*scratch))return OMX_E_OVERFLOW;
    scratch=(double *)malloc(window->n_window_band*sizeof(*scratch));
    if(!scratch)return OMX_E_MEMORY;
    edges=v->input->cwf_window_values_ev;
    for(i=0;i<window->n_window_band;++i) {
        double value;
        const double e=per_k_energies_ha[window->band_start+i];
        const double delta=e-v->chemical_potential_ha;
        if(v->input->cwf_window_kind==1) {
            double out0=edges[0]/OPENMX_EV_PER_HA;
            double in0=edges[1]/OPENMX_EV_PER_HA;
            double in1=edges[2]/OPENMX_EV_PER_HA;
            double out1=edges[3]/OPENMX_EV_PER_HA;
            if(delta<=out0 || delta>out1)value=0.0;
            else if(delta<=in0)
                value=smooth_poly((in0-delta)/(in0-out0));
            else if(delta<=in1)value=1.0;
            else value=smooth_poly((delta-in1)/(out1-in1));
        } else {
            double e0=edges[0]/OPENMX_EV_PER_HA;
            double e1=edges[1]/OPENMX_EV_PER_HA;
            double k0=v->fermi_kbt0_ev/OPENMX_EV_PER_HA;
            double k1=v->fermi_kbt1_ev/OPENMX_EV_PER_HA;
            value=bounded_fermi((e0-delta)/k0)*
                  bounded_fermi((delta-e1)/k1)+v->fermi_bound;
        }
        if(!isfinite(value) || value<0.0 ||
           (v->input->cwf_window_kind==1 && value>1.0+1e-12)) {
            st=OMX_E_WEIGHT;goto done;
        }
        scratch[i]=value;
    }
    memcpy(weights,scratch,window->n_window_band*sizeof(*scratch));
done:
    free(scratch);
    return st;
}

OMXStatus omx_p1g2_fresh_windowed_cwf(
    const OMXP1G2FreshWindowSource *source,
    const OMXP1G2FreshKSCWFRequest *core,
    double *published_weights, size_t weight_capacity,
    OMXP1G2FreshKSCWFDiagnostics *diagnostics)
{
    OMXP1G2FreshKSCWFRequest local={0};
    OMXBandWindow native={0};
    OMXStatus st;
    double *tmp=NULL;
    size_t n;
    if(!core || !published_weights || !diagnostics)
        return OMX_E_NULL;
    st=omx_p1g2_fresh_window_select(source,core->n_cwf,&native);
    if(st!=OMX_OK)return st;
    if(native.band_start!=core->window.band_start ||
       native.n_window_band!=core->window.n_window_band ||
       source->n_gamma_energies!=core->n_band ||
       weight_capacity<native.n_window_band)
        return OMX_E_RANGE;
    n=native.n_window_band;
    if(n>SIZE_MAX/sizeof(*tmp))return OMX_E_OVERFLOW;
    tmp=(double *)malloc(n*sizeof(*tmp));
    if(!tmp)return OMX_E_MEMORY;
    st=omx_p1g2_fresh_window_weights(
        source,&native,core->energy_all_ha,core->energy_capacity,
        tmp,n);
    if(st!=OMX_OK)goto done;
    local=*core;
    local.window_weights=tmp;
    local.weights_capacity=n;
    st=omx_p1g2_fresh_ks_cwf_bridge(&local,diagnostics);
    if(st==OMX_OK)
        memcpy(published_weights,tmp,n*sizeof(*tmp));
done:
    free(tmp);
    return st;
}
