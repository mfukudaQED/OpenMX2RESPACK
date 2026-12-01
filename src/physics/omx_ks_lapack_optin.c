/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_ks_lapack_optin.h"
#include "omx_failure_diag.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_p1g2_fresh_hs_ks_manifest.h"
#endif
#include "omx_p1g23_crpa_first.h"
#include <stdio.h>
#include <mkl_lapacke.h>
#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(lapack_int)==4,"MKL LP64 required");
_Static_assert(sizeof(lapack_complex_double)==2*sizeof(double),"complex128 required");

static double complex z(OMXInputComplex a) { return a.real+I*a.imag; }
static int finite_z(double complex a) { return isfinite(creal(a)) && isfinite(cimag(a)); }
static int sha(const char s[65])
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    size_t i;
    if(s[64])return 0;
    for(i=0;i<64;++i)
        if(!((s[i]>='0'&&s[i]<='9')||(s[i]>='a'&&s[i]<='f')))return 0;
    return 1;
#endif
}
static int same_source(const OMXKSLapackSource *a,const OMXKSLapackSource *b)
{
    size_t i;
    if(!a||!b||!sha(a->input_sha256)||!sha(a->scfout_sha256)||
       !sha(b->input_sha256)||!sha(b->scfout_sha256)||
       strcmp(a->input_sha256,b->input_sha256)||strcmp(a->scfout_sha256,b->scfout_sha256)||
       a->native_k0!=b->native_k0)return 0;
    for(i=0;i<3;++i)if(!isfinite(a->k_frac[i])||a->k_frac[i]!=b->k_frac[i])return 0;
    return 1;
}
static int overlap(const void *a,size_t na,const void *b,size_t nb)
{
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    return x<=y ? y-x<na : x-y<nb;
}
static double complex element(const OMXInputComplex *a,size_t n,size_t i,size_t j,int herm)
{
    return herm ? 0.5*z(a[i*n+j])+0.5*conj(z(a[j*n+i])) : z(a[i*n+j]);
}
static double complex vec(const lapack_complex_double *a,size_t n,size_t i,size_t j)
{
    return a[j*n+i].real+I*a[j*n+i].imag;
}
static OMXStatus check(const OMXKSLapackOptin *r,const lapack_complex_double *a,
    const double *e,int herm,double complex *sc,double *orth,double *res)
{
    size_t n=r->n_ao,i,j,k,b=r->n_band;
    *orth=*res=0;
    for(j=0;j<b;++j){
#ifndef OMX_PRODUCTION_BUILD
        double hn=0,sn=0,rn=0;
#endif
        for(i=0;i<n;++i){
            double complex s=0;
#ifndef OMX_PRODUCTION_BUILD
            double complex h=0;
#endif
            for(k=0;k<n;++k){
                double complex c=vec(a,n,k,j);
#ifndef OMX_PRODUCTION_BUILD
                h+=element(r->h_raw,n,i,k,herm)*c;
#endif
                s+=element(r->s_raw,n,i,k,herm)*c;
            }
            if(!finite_z(s))return OMX_E_NONFINITE;
            sc[i*b+j]=s;
#ifndef OMX_PRODUCTION_BUILD
            if(!finite_z(h))return OMX_E_NONFINITE;
            hn=hypot(hn,cabs(h));sn=hypot(sn,cabs(s));
            rn=hypot(rn,cabs(h-e[j]*s));
#endif
        }
#ifndef OMX_PRODUCTION_BUILD
        /* This denominator gives an upper bound on the spectral-norm
         * relative residual. Zero H and E is a valid exact zero mode. */
        double den=hn+fabs(e[j])*sn;
        if(!isfinite(den)||!isfinite(rn))return OMX_E_NONFINITE;
        if(den==0 && rn!=0)return OMX_E_GEOMETRY;
        *res=fmax(*res,den>0?rn/den:0);
#endif
    }
    for(i=0;i<b;++i)for(j=0;j<b;++j){
        double complex q=0;
        for(k=0;k<n;++k)q+=conj(vec(a,n,k,i))*sc[k*b+j];
        if(!finite_z(q))return OMX_E_NONFINITE;
        *orth=fmax(*orth,cabs(q-(i==j?1.0:0.0)));
    }
#ifdef OMX_PRODUCTION_BUILD
    OMXP1G2TransportResidualDiagnostics bound={0};
    if(*orth>1e-8)return OMX_E_GEOMETRY;
    OMXStatus st=omx_ks_design_residuals(r->h_raw,r->s_raw,a,e,n,b,1,herm,1e-7,&bound);
    if(st!=OMX_OK)fprintf(stderr,"ZHEGVD error: native=%zu hermitian=%d band0=%zu design_upper=%.6Lg tolerance=1e-7 status=%d\n",r->source->native_k0,herm,bound.worst_design_band0,bound.max_design_upper,(int)st);
    if(st==OMX_OK)*res=(double)bound.max_strict_residual;
    return st;
#else
    if(!herm && omx_crpa_first_raw_residual_allowed(*orth,*res)){
        fprintf(stderr,"CRPA_FIRST_KS_STRICT_FAIL native=%zu gram=%.17g residual=%.17g\n",
                r->source->native_k0,*orth,*res);
        return OMX_OK; /* Must still pass Hermitian and source normwise checks. */
    }
    return *orth<=1e-8 && *res<=1e-7 ? OMX_OK:OMX_E_GEOMETRY;
#endif
}
OMXStatus omx_ks_lapack_optin_solve(const OMXKSLapackOptin *r,OMXKSLapackDiagnostics *out)
{
    OMXKSLapackDiagnostics d={0};
    lapack_complex_double *a=NULL,*b=NULL,*work=NULL,wq;
    double *e=NULL,*rw=NULL,rq=0;
    lapack_int *iw=NULL,iq=0,n,lw,lr,li,info=0;
    const char *stage="allocation_or_raw_input";
    double complex *sc=NULL;
    size_t nn,nb,i,j,mb,cb,eb,ib;
    OMXStatus st=OMX_E_RANGE;
    if(!r||!out||!r->h_raw||!r->s_raw||!r->c_ao_band||!r->energy_ha||
       !r->band_ids0||!r->source||!r->expected_source)return OMX_E_NULL;
    if(!same_source(r->source,r->expected_source))return OMX_E_GEOMETRY;
    if(!r->n_ao||!r->n_band||r->n_band>r->n_ao||
       !isfinite(r->hermitian_tol)||r->hermitian_tol<=0||r->hermitian_tol>1e-8)
        return OMX_E_RANGE;
    /* ZHEGVD JOBZ=V requires 1+5*N+2*N*N real workspace in LP64. */
    if(r->n_ao>INT_MAX || omx_checked_multiply(r->n_ao,r->n_ao,&nn)!=OMX_OK||
       nn>(size_t)(INT_MAX-1)/2 || 5*r->n_ao>(size_t)INT_MAX-1-2*nn||
       omx_checked_multiply(r->n_ao,r->n_band,&nb)!=OMX_OK||
       omx_checked_multiply(nn,sizeof(*a),&mb)!=OMX_OK||
       omx_checked_multiply(nb,sizeof(*r->c_ao_band),&cb)!=OMX_OK||
       omx_checked_multiply(r->n_band,sizeof(double),&eb)!=OMX_OK||
       omx_checked_multiply(r->n_band,sizeof(size_t),&ib)!=OMX_OK)return OMX_E_OVERFLOW;
    if(r->h_capacity<nn||r->s_capacity<nn||r->c_capacity<nb||
       r->energy_capacity<r->n_band||r->ids_capacity<r->n_band)return OMX_E_CAPACITY;
    const void *in[]={r,r->h_raw,r->s_raw,r->band_ids0,r->source,r->expected_source};
    const size_t il[]={sizeof(*r),mb,mb,ib,sizeof(*r->source),sizeof(*r->expected_source)};
    const void *op[]={r->c_ao_band,r->energy_ha,out};
    const size_t ol[]={cb,eb,sizeof(*out)};
    for(i=0;i<3;++i){
        for(j=0;j<6;++j)if(overlap(op[i],ol[i],in[j],il[j]))return OMX_E_GEOMETRY;
        for(j=0;j<i;++j)if(overlap(op[i],ol[i],op[j],ol[j]))return OMX_E_GEOMETRY;
    }
    for(i=0;i<r->n_band;++i)if(r->band_ids0[i]!=i)return OMX_E_GEOMETRY;
    n=(lapack_int)r->n_ao;
    a=malloc(mb);b=malloc(mb);e=calloc((size_t)n,sizeof(*e));
    sc=calloc(nb,sizeof(*sc));
    if(!a||!b||!e||!sc){st=OMX_E_MEMORY;goto done;}
    for(i=0;i<(size_t)n;++i)for(j=0;j<(size_t)n;++j){
        size_t k=i*(size_t)n+j;
        double complex h=z(r->h_raw[k]),s=z(r->s_raw[k]);
        double complex ht=z(r->h_raw[j*(size_t)n+i]),ss=z(r->s_raw[j*(size_t)n+i]);
        if(!finite_z(h)||!finite_z(s)||!finite_z(ht)||!finite_z(ss)){st=OMX_E_NONFINITE;goto done;}
        d.raw_h_antihermiticity=fmax(d.raw_h_antihermiticity,cabs(h-conj(ht)));
        d.raw_s_antihermiticity=fmax(d.raw_s_antihermiticity,cabs(s-conj(ss)));
        h=0.5*h+0.5*conj(ht);s=0.5*s+0.5*conj(ss);
        a[j*(size_t)n+i]=(lapack_complex_double){creal(h),cimag(h)};
        b[j*(size_t)n+i]=(lapack_complex_double){creal(s),cimag(s)};
    }
    stage="raw_hermiticity";
    if(d.raw_h_antihermiticity>r->hermitian_tol||d.raw_s_antihermiticity>r->hermitian_tol){st=OMX_E_GEOMETRY;goto done;}
    d.symmetrized=d.raw_h_antihermiticity!=0||d.raw_s_antihermiticity!=0;
    stage="workspace_query";
    info=LAPACKE_zhegvd_work(LAPACK_COL_MAJOR,1,'V','U',n,a,n,b,n,e,&wq,-1,&rq,-1,&iq,-1);
    if(info||!isfinite(wq.real)||!isfinite(rq)||wq.real<1||rq<1||
       wq.real>INT_MAX||rq>INT_MAX||iq<1){st=OMX_E_RANGE;goto done;}
    lw=(lapack_int)ceil(wq.real);lr=(lapack_int)ceil(rq);li=iq;
    work=calloc((size_t)lw,sizeof(*work));rw=calloc((size_t)lr,sizeof(*rw));iw=calloc((size_t)li,sizeof(*iw));
    if(!work||!rw||!iw){st=OMX_E_MEMORY;goto done;}
    stage="zhegvd";
    info=LAPACKE_zhegvd_work(LAPACK_COL_MAJOR,1,'V','U',n,a,n,b,n,e,work,lw,rw,lr,iw,li);
    if(info){st=info>n?OMX_E_GEOMETRY:OMX_E_RANGE;goto done;}
    for(i=0;i<(size_t)n;++i){
        if(!isfinite(e[i])){st=OMX_E_NONFINITE;goto done;}
        if(i&&e[i]<e[i-1]){st=OMX_E_GEOMETRY;goto done;}
    }
    for(i=0;i<nn;++i)if(!isfinite(a[i].real)||!isfinite(a[i].imag)){st=OMX_E_NONFINITE;goto done;}
    stage="raw_gram_residual";
    st=check(r,a,e,0,sc,&d.raw_orth_max,&d.raw_residual_upper_max);
    if(st!=OMX_OK)goto done;
    stage="hermitian_gram_residual";
    st=check(r,a,e,1,sc,&d.hermitian_orth_max,&d.hermitian_residual_upper_max);
    if(st!=OMX_OK)goto done;
    for(i=0;i<r->n_ao;++i)for(j=0;j<r->n_band;++j)
        r->c_ao_band[i*r->n_band+j]=(OMXInputComplex){a[j*r->n_ao+i].real,a[j*r->n_ao+i].imag};
    memcpy(r->energy_ha,e,eb);
    d.source=*r->source;d.n_band=r->n_band;*out=d;
done:
#ifdef OMX_PRODUCTION_BUILD
    if(st!=OMX_OK)fprintf(stderr,"ZHEGVD error: native=%zu stage=%s status=%d info=%d rawGram=%.6g hermGram=%.6g\n",r->source->native_k0,stage,(int)st,(int)info,d.raw_orth_max,d.hermitian_orth_max);
#endif
    if(st!=OMX_OK)OMX_FAILURE_DIAG("KS_FAILURE native=%zu stage=%s status=%d info=%d antiH=%.17g antiS=%.17g rawGram=%.17g rawResidual=%.17g hermGram=%.17g hermResidual=%.17g\n",r->source->native_k0,stage,(int)st,(int)info,d.raw_h_antihermiticity,d.raw_s_antihermiticity,d.raw_orth_max,d.raw_residual_upper_max,d.hermitian_orth_max,d.hermitian_residual_upper_max);
    free(a);free(b);free(e);free(sc);free(work);free(rw);free(iw);
    return st;
}
