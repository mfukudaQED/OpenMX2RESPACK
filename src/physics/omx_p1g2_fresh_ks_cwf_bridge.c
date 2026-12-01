/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_fresh_ks_cwf_bridge.h"

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static double complex zval(OMXInputComplex z)
{
    return z.real + I*z.imag;
}

static int zfinite(OMXInputComplex z)
{
    return isfinite(z.real) && isfinite(z.imag);
}

static OMXInputComplex zpack(double complex z)
{
    OMXInputComplex r={creal(z),cimag(z)};
    return r;
}

/*
 * Validate the complete source KS gauge in the supplied RAW overlap.
 * This is not a new tolerance; use the existing KS-STRICT 1e-8 gate,
 * including its historical 7 failures. No Hermitian substitution.
 */
static OMXStatus validate_full_ks(
    const OMXP1G2FreshKSCWFRequest *r,double *maximum)
{
    size_t a,b,i,j,n=r->n_ao,nb=r->n_band;
    double complex *sc=NULL;
    double worst=0.0;
    OMXStatus st=OMX_OK;
    for(i=0;i<n*n;++i)if(!zfinite(r->s[i]))return OMX_E_NONFINITE;
    for(i=0;i<n*nb;++i)
        if(!zfinite(r->ks_full[i]))return OMX_E_NONFINITE;
    for(i=0;i<n;++i)
        for(j=i;j<n;++j) {
            double complex left=zval(r->s[i*n+j]);
            double complex right=conj(zval(r->s[j*n+i]));
            if(cabs(left-right)>1e-8)return OMX_E_GEOMETRY;
        }
    if(n*nb>SIZE_MAX/sizeof(*sc))return OMX_E_OVERFLOW;
    sc=(double complex *)calloc(n*nb,sizeof(*sc));
    if(!sc)return OMX_E_MEMORY;
    /* Compute S*C once: O(nAO^2*nBand + nAO*nBand^2), not O(n^4). */
    for(i=0;i<n;++i)
        for(b=0;b<nb;++b) {
            for(j=0;j<n;++j)
                sc[i*nb+b]+=
                    zval(r->s[i*n+j])*zval(r->ks_full[j*nb+b]);
            if(!isfinite(creal(sc[i*nb+b])) ||
               !isfinite(cimag(sc[i*nb+b]))) {
                st=OMX_E_NONFINITE;goto done;
            }
        }
    for(a=0;a<nb;++a)
        for(b=0;b<nb;++b) {
            double complex prod=0.0;
            for(i=0;i<n;++i)
                prod+=conj(zval(r->ks_full[i*nb+a]))*sc[i*nb+b];
            if(!isfinite(creal(prod)) || !isfinite(cimag(prod))) {
                st=OMX_E_NONFINITE;goto done;
            }
            if(cabs(prod-(a==b?1.0:0.0))>worst)
                worst=cabs(prod-(a==b?1.0:0.0));
        }
    if(worst>1e-8) st=OMX_E_GEOMETRY;
    if(st==OMX_OK)*maximum=worst;
done:
    free(sc);
    return st;
}

OMXStatus omx_p1g2_fresh_ks_cwf_bridge(
    const OMXP1G2FreshKSCWFRequest *r,
    OMXP1G2FreshKSCWFDiagnostics *result)
{
    OMXStatus st;
    OMXP1G2FreshKSCWFDiagnostics diagnostic={0};
    OMXCWFGuideProjection proj={0};
    OMXCWFPolarRequest polar={0};
    OMXInputComplex *weighted=NULL,*window_ks=NULL;
    OMXInputComplex *q=NULL,*pband=NULL,*pao=NULL,*h=NULL,*phi=NULL;
    double *energy=NULL,*singular=NULL;
    size_t *band_ids=NULL;
    size_t na,nb,nc,nw,aa,ab,ac,wc,ww,cc,i,j,a,k;
    if(!r || !result || !r->s || !r->ks_full || !r->ao_guides ||
       !r->energy_all_ha || !r->window_weights ||
       !r->weighted_amns || !r->polar_q || !r->cwf_ao || !r->h_cwf)
        return OMX_E_NULL;
    na=r->n_ao;nb=r->n_band;nc=r->n_cwf;
    nw=r->window.n_window_band;
    if(!na || !nb || !nc || nb>na || nc>nb ||
       nw<nc || nw>nb || r->window.band_start>=nb ||
       nw>nb-r->window.band_start)
        return OMX_E_RANGE;
    st=omx_checked_multiply(na,na,&aa);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(na,nb,&ab);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(na,nc,&ac);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(nw,nc,&wc);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(nw,nw,&ww);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(nc,nc,&cc);
    if(st!=OMX_OK)return st;
    if(r->s_capacity<aa || r->ks_capacity<ab ||
       r->guides_capacity<ac || r->energy_capacity<nb ||
       r->weights_capacity<nw || r->amn_capacity<wc ||
       r->q_capacity<wc || r->cwf_capacity<ac ||
       r->h_capacity<cc)
        return OMX_E_CAPACITY;
    if(aa>SIZE_MAX/sizeof(*pao) ||
       ab>SIZE_MAX/sizeof(*weighted) ||
       ac>SIZE_MAX/sizeof(*phi) ||
       wc>SIZE_MAX/sizeof(*q) ||
       ww>SIZE_MAX/sizeof(*pband) ||
       cc>SIZE_MAX/sizeof(*h) ||
       nw>SIZE_MAX/sizeof(*energy) ||
       nw>SIZE_MAX/sizeof(*band_ids))
        return OMX_E_OVERFLOW;
    for(i=0;i<ac;++i)
        if(!zfinite(r->ao_guides[i]))return OMX_E_NONFINITE;
    for(i=0;i<nb;++i)
        if(!isfinite(r->energy_all_ha[i]))return OMX_E_NONFINITE;
    for(i=0;i<nw;++i)
        if(!isfinite(r->window_weights[i]) ||
           r->window_weights[i]<0.0)
            return OMX_E_WEIGHT;
    st=validate_full_ks(r,&diagnostic.max_full_ks_gram);
    if(st!=OMX_OK)return st;
    weighted=(OMXInputComplex *)calloc(wc,sizeof(*weighted));
    window_ks=(OMXInputComplex *)calloc(na*nw,sizeof(*window_ks));
    q=(OMXInputComplex *)calloc(wc,sizeof(*q));
    pband=(OMXInputComplex *)calloc(ww,sizeof(*pband));
    pao=(OMXInputComplex *)calloc(aa,sizeof(*pao));
    h=(OMXInputComplex *)calloc(cc,sizeof(*h));
    phi=(OMXInputComplex *)calloc(ac,sizeof(*phi));
    energy=(double *)calloc(nw,sizeof(*energy));
    singular=(double *)calloc(nc,sizeof(*singular));
    band_ids=(size_t *)calloc(nw,sizeof(*band_ids));
    if(!weighted || !window_ks || !q || !pband || !pao ||
       !h || !phi || !energy || !singular || !band_ids) {
        st=OMX_E_MEMORY;goto done;
    }
    for(i=0;i<nw;++i) {
        band_ids[i]=r->window.band_start+i;
        energy[i]=r->energy_all_ha[band_ids[i]];
    }
    for(i=0;i<na;++i)
        for(j=0;j<nw;++j)
            window_ks[i*nw+j]=
                r->ks_full[i*nb+band_ids[j]];
    proj.n_ao=na;proj.n_band=nb;proj.n_cwf=nc;
    proj.window=r->window;
    proj.s=r->s;proj.s_capacity=aa;
    proj.c=r->ks_full;proj.c_capacity=ab;
    proj.guides=r->ao_guides;proj.guide_capacity=ac;
    proj.weights=r->window_weights;proj.weight_capacity=nw;
    proj.amn=weighted;proj.amn_capacity=wc;
    st=omx_cwf_project_weighted_guides(&proj);
    if(st!=OMX_OK)goto done;
    polar.n_ao=na;polar.n_source_band=nb;
    polar.n_window=nw;polar.n_cwf=nc;
    polar.window_source_band_ids0=band_ids;
    polar.window_ids_capacity=nw;
    polar.energy_window_ha=energy;polar.energy_capacity=nw;
    polar.a_weighted=weighted;polar.a_capacity=wc;
    polar.c_window=window_ks;polar.c_capacity=na*nw;
    polar.s=r->s;polar.s_capacity=aa;
    polar.q=q;polar.q_capacity=wc;
    polar.p_band=pband;polar.p_band_capacity=ww;
    polar.p_ao=pao;polar.p_ao_capacity=aa;
    polar.h_cwf=h;polar.h_capacity=cc;
    polar.singular_values=singular;polar.singular_capacity=nc;
    st=omx_cwf_polar_projectors(&polar,&diagnostic.polar);
    if(st!=OMX_OK)goto done;
    for(i=0;i<na;++i)
        for(a=0;a<nc;++a) {
            double complex value=0.0;
            for(k=0;k<nw;++k)
                value+=zval(window_ks[i*nw+k])*zval(q[k*nc+a]);
            if(!isfinite(creal(value)) || !isfinite(cimag(value))) {
                st=OMX_E_NONFINITE;goto done;
            }
            phi[i*nc+a]=zpack(value);
        }
    for(a=0;a<nc;++a)
        for(j=0;j<nc;++j) {
            double complex prod=0.0;
            for(i=0;i<na;++i) {
                double complex inner=0.0;
                for(k=0;k<na;++k)
                    inner+=zval(r->s[i*na+k])*zval(phi[k*nc+j]);
                prod+=conj(zval(phi[i*nc+a]))*inner;
            }
            if(!isfinite(creal(prod)) || !isfinite(cimag(prod))) {
                st=OMX_E_NONFINITE;goto done;
            }
            if(cabs(prod-(a==j?1.0:0.0))>diagnostic.max_cwf_gram)
                diagnostic.max_cwf_gram=
                    cabs(prod-(a==j?1.0:0.0));
        }
    if(diagnostic.max_cwf_gram>1e-8) {
        st=OMX_E_GEOMETRY;goto done;
    }
    memcpy(r->weighted_amns,weighted,wc*sizeof(*weighted));
    memcpy(r->polar_q,q,wc*sizeof(*q));
    memcpy(r->cwf_ao,phi,ac*sizeof(*phi));
    memcpy(r->h_cwf,h,cc*sizeof(*h));
    *result=diagnostic;
done:
    free(weighted);free(window_ks);free(q);free(pband);
    free(pao);free(h);free(phi);free(energy);free(singular);
    free(band_ids);
    return st;
}
