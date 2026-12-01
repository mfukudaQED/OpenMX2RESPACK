/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_ks_openmx_elpa2_optin.h"
#include <complex.h>
#ifdef OMX_PRODUCTION_BUILD
#include "omx_p1g2_fresh_hs_ks_manifest.h"
#include <stdio.h>
#endif
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
_Static_assert(sizeof(int)==4 && sizeof(double)==8 && DBL_MANT_DIG==53,"LP64 binary64 required");
_Static_assert(sizeof(OMXInputComplex)==16 && offsetof(OMXInputComplex,imag)==8,"complex pair ABI");
static double complex z(OMXInputComplex a){return a.real+I*a.imag;}
static int finite_z(double complex a){return isfinite(creal(a))&&isfinite(cimag(a));}
static int digest(const char *s){
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    if(s[64])return 0;
    for(size_t i=0;i<64;++i)if(!((s[i]>='0'&&s[i]<='9')||(s[i]>='a'&&s[i]<='f')))return 0;
    return 1;
#endif
}
static int identity(const OMXELPA2Source *a,const OMXELPA2Source *b){
    if(!digest(a->input_sha256)||!digest(a->scfout_sha256)||!digest(a->contract_sha256)||
       memcmp(a->input_sha256,b->input_sha256,65)||memcmp(a->scfout_sha256,b->scfout_sha256,65)||
       memcmp(a->contract_sha256,b->contract_sha256,65)||a->native_k0!=b->native_k0)return 0;
    for(size_t i=0;i<3;++i)if(!isfinite(a->k_frac[i])||a->k_frac[i]!=b->k_frac[i])return 0;
    return 1;
}
typedef struct {const void *p;size_t bytes;} Span;
static int overlaps(Span a,Span b){
    uintptr_t x=(uintptr_t)a.p,y=(uintptr_t)b.p;
    return x<=y?y-x<a.bytes:x-y<b.bytes;
}
OMXStatus omx_ks_openmx_elpa2_optin_solve(const OMXELPA2Request *r,OMXELPA2Diagnostics *out){
    OMXELPA2Diagnostics d={0};
    OMXStatus st=OMX_E_RANGE;
    OMXInputComplex *c=NULL;
    double complex *sc=NULL;
    double *e=NULL,*se=NULL;
    size_t n,nn,mb,eb,ib,work;
    const char *stage="allocation";
    if(!r||!out||!r->h_raw||!r->s_raw||!r->band_ids0||!r->source||
       !r->expected_source||!r->c_ao_band||!r->energy_ha)return OMX_E_NULL;
    if(!identity(r->source,r->expected_source))return OMX_E_GEOMETRY;
    n=r->n_ao;
    if(!n||n>INT_MAX||r->requested_threads<=0)return OMX_E_RANGE;
    if(n>(size_t)INT_MAX/n||n>SIZE_MAX/n)return OMX_E_OVERFLOW;
    nn=n*n;
    if(nn>SIZE_MAX/128 || n>SIZE_MAX/16)return OMX_E_OVERFLOW;
    work=nn*128;
    if(work>SIZE_MAX-n*16)return OMX_E_OVERFLOW;
    work+=n*16; /* six Fortran matrices, C and SC, two energy arrays */
    if(r->work_limit_bytes<work)return OMX_E_MEMORY;
    if(r->h_capacity<nn||r->s_capacity<nn||r->c_capacity<nn||
       r->ids_capacity<n||r->energy_capacity<n)return OMX_E_CAPACITY;
    mb=nn*sizeof(*c);eb=n*sizeof(*e);ib=n*sizeof(size_t);
    Span inputs[]={{r,sizeof(*r)},{r->h_raw,mb},{r->s_raw,mb},{r->band_ids0,ib},
      {r->source,sizeof(*r->source)},{r->expected_source,sizeof(*r->expected_source)}};
    Span outputs[]={{r->c_ao_band,mb},{r->energy_ha,eb},{out,sizeof(*out)}};
    for(size_t i=0;i<3;++i){
        for(size_t j=0;j<sizeof(inputs)/sizeof(*inputs);++j)
            if(overlaps(outputs[i],inputs[j]))return OMX_E_GEOMETRY;
        for(size_t j=0;j<i;++j)if(overlaps(outputs[i],outputs[j]))return OMX_E_GEOMETRY;
    }
    d.source=*r->source;d.n_ao=d.n_band=n;d.explicit_workspace_bytes=work;
    d.nblk=128;while((size_t)d.nblk>n)d.nblk/=2;
    for(size_t i=0;i<n;++i){
        if(r->band_ids0[i]!=i)return OMX_E_GEOMETRY;
        for(size_t j=0;j<n;++j){
            double complex h=z(r->h_raw[i*n+j]),s=z(r->s_raw[i*n+j]);
            if(!finite_z(h)||!finite_z(s))return OMX_E_NONFINITE;
            d.raw_h_anti=fmax(d.raw_h_anti,cabs(h-conj(z(r->h_raw[j*n+i]))));
            d.raw_s_anti=fmax(d.raw_s_anti,cabs(s-conj(z(r->s_raw[j*n+i]))));
        }
    }
    if(d.raw_h_anti>1e-8||d.raw_s_anti>1e-8){
#ifdef OMX_PRODUCTION_BUILD
        fprintf(stderr,"ELPA2 error: native=%zu stage=hermiticity antiH=%.6g antiS=%.6g tolerance=1e-8\n",r->source->native_k0,d.raw_h_anti,d.raw_s_anti);
#endif
        return OMX_E_GEOMETRY;
    }
    c=calloc(nn,sizeof(*c));sc=calloc(nn,sizeof(*sc));e=calloc(n,sizeof(*e));se=calloc(n,sizeof(*se));
    if(!c||!sc||!e||!se){st=OMX_E_MEMORY;goto done;}
    stage="runtime";
    st=omx_elpa2_runtime_full((int)n,d.nblk,r->requested_threads,r->h_raw,r->s_raw,c,e,se,&d.observed_team);
    if(st!=OMX_OK)goto done;
    st=OMX_E_GEOMETRY;
    if(d.observed_team!=r->requested_threads)goto done;
    stage="spectrum_or_vectors";
    d.overlap_min=INFINITY;d.overlap_max=0;
    for(size_t b=0;b<n;++b){
        if(!isfinite(e[b])||!isfinite(se[b])||se[b]<=0||(b&&e[b]<e[b-1]))goto done;
        d.overlap_min=fmin(d.overlap_min,se[b]);d.overlap_max=fmax(d.overlap_max,se[b]);
#ifndef OMX_PRODUCTION_BUILD
        double hn=0,sn=0,rn=0;
#endif
        for(size_t i=0;i<n;++i){
            double complex s=0;
#ifndef OMX_PRODUCTION_BUILD
            double complex h=0;
#endif
            for(size_t j=0;j<n;++j){
                double complex v=z(c[j*n+b]);
                if(!finite_z(v)){st=OMX_E_NONFINITE;goto done;}
#ifndef OMX_PRODUCTION_BUILD
                h+=z(r->h_raw[i*n+j])*v;
#endif
                s+=z(r->s_raw[i*n+j])*v;
            }
            if(!finite_z(s)){st=OMX_E_NONFINITE;goto done;}
            sc[i*n+b]=s;
#ifndef OMX_PRODUCTION_BUILD
            if(!finite_z(h)){st=OMX_E_NONFINITE;goto done;}
            hn=hypot(hn,cabs(h));sn=hypot(sn,cabs(s));rn=hypot(rn,cabs(h-e[b]*s));
#endif
        }
#ifndef OMX_PRODUCTION_BUILD
        double den=hn+fabs(e[b])*sn;
        if(!isfinite(den)||!isfinite(rn)||(!den&&rn))goto done;
        d.raw_residual=fmax(d.raw_residual,den?rn/den:0);
#endif
    }
    stage="raw_gram";
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
        double complex q=0;
        for(size_t k=0;k<n;++k)q+=conj(z(c[k*n+i]))*sc[k*n+j];
        if(!finite_z(q)){st=OMX_E_NONFINITE;goto done;}
        d.raw_s_gram=fmax(d.raw_s_gram,cabs(q-(i==j?1.0:0.0)));
    }
    if(d.raw_s_gram>1e-8){
#ifdef OMX_PRODUCTION_BUILD
        fprintf(stderr,"ELPA2 error: native=%zu stage=raw_gram value=%.6g tolerance=1e-8\n",r->source->native_k0,d.raw_s_gram);
#endif
        goto done;
    }
#ifdef OMX_PRODUCTION_BUILD
    OMXP1G2TransportResidualDiagnostics bound={0};
    stage="design_residual";
    st=omx_ks_design_residuals(r->h_raw,r->s_raw,c,e,n,n,0,0,1e-7,&bound);
    if(st!=OMX_OK){
        fprintf(stderr,"ELPA2 error: native=%zu stage=design_residual band0=%zu upper=%.6Lg tolerance=1e-7 status=%d\n",r->source->native_k0,bound.worst_design_band0,bound.max_design_upper,(int)st);
        goto done;
    }
    d.raw_residual=(double)bound.max_strict_residual;
#else
    if(d.raw_residual>1e-7)goto done;
#endif
    memcpy(r->c_ao_band,c,mb);memcpy(r->energy_ha,e,eb);*out=d;st=OMX_OK;
done:
#ifdef OMX_PRODUCTION_BUILD
    if(st!=OMX_OK && strcmp(stage,"design_residual") && !(d.raw_s_gram>1e-8))
        fprintf(stderr,"ELPA2 error: native=%zu stage=%s status=%d\n",r->source->native_k0,stage,(int)st);
#else
    (void)stage;
#endif
    free(c);free(sc);free(e);free(se);return st;
}
