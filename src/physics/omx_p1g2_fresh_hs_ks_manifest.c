/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_fresh_hs_ks_manifest.h"
#include "omx_failure_diag.h"

#include <complex.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static double complex z(OMXInputComplex a)
{
    return a.real+I*a.imag;
}

static int matching_sha(const char *a,const char *b)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(a) && omx_session_ref_valid(b) && strcmp(a,b)==0;
#else
    size_t i;
    if(!a || !b || strlen(a)!=64 || strlen(b)!=64)return 0;
    for(i=0;i<64;++i) {
        if(!((a[i]>='0' && a[i]<='9') ||
             (a[i]>='a' && a[i]<='f')) ||
           !((b[i]>='0' && b[i]<='9') ||
             (b[i]>='a' && b[i]<='f')) ||
           a[i]!=b[i])return 0;
    }
    return a[64]=='\0' && b[64]=='\0';
#endif
}

/* Shared design residuals. Both ratios use the same raw residual.
 * A component maximum is an exact lower bound on a matrix spectral norm.
 * For n terms, 64(n+1) epsilon dominates rounding accumulation in each
 * explicit real dot, residual subtraction, squared norm and final ratio.
 * Bound each real component's absolute dot error by this allowance times
 * 2n (L_H + |E| L_S) max_component(c), then bound its vector 2-norm.
 * Extended exponent range covers products of binary64 inputs, including
 * subnormals, squared norms and rounding allowances without scaling loss.
 * Unsupported floating point environments fail closed.
 */
static OMXInputComplex residual_element(const OMXInputComplex *a,size_t n,size_t i,size_t j,int hermitian)
{
    OMXInputComplex v=a[i*n+j];
    if(hermitian){
        v.real=0.5*v.real+0.5*a[j*n+i].real;
        v.imag=0.5*v.imag-0.5*a[j*n+i].imag;
    }
    return v;
}
static OMXInputComplex residual_vector(const void *c,size_t index)
{
    OMXInputComplex v;
    memcpy(&v,(const unsigned char *)c+index*sizeof(v),sizeof(v));
    return v;
}
OMXStatus omx_ks_design_residuals(const OMXInputComplex *h,
    const OMXInputComplex *s,const void *c,const double *energy,size_t n,size_t nb,
    int column_major,int hermitian,double tol,OMXP1G2TransportResidualDiagnostics *out)
{
    OMXP1G2TransportResidualDiagnostics d={0};
    long double lh=0.0L,ls=0.0L;
    const long double slack=64.0L*((long double)n+1.0L)*LDBL_EPSILON;
    size_t i,j,b;
    volatile long double one=1.0L, step=LDBL_EPSILON, probe=one+step;
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
    return OMX_E_RANGE;
#endif
    if(FLT_RADIX!=2 || LDBL_MANT_DIG<DBL_MANT_DIG ||
       LDBL_MAX_EXP<8*DBL_MAX_EXP+128 ||
       LDBL_MIN_EXP>8*(DBL_MIN_EXP-DBL_MANT_DIG)-128 ||
       fegetround()!=FE_TONEAREST || !(probe>one) ||
       !(slack>0.0L && slack<0.0625L))
        return OMX_E_RANGE;
    if(!h||!s||!c||!energy||!out)return OMX_E_NULL;
    if(!n||!nb||nb>n||n>SIZE_MAX/n||n*n>SIZE_MAX/sizeof(OMXInputComplex)||!isfinite(tol)||tol<=0)return OMX_E_RANGE;
    for(i=0;i<n;++i)for(j=0;j<n;++j){
        OMXInputComplex hv=residual_element(h,n,i,j,hermitian),sv=residual_element(s,n,i,j,hermitian);
        if(!isfinite(hv.real)||!isfinite(hv.imag)||!isfinite(sv.real)||!isfinite(sv.imag))return OMX_E_NONFINITE;
        lh=fmaxl(lh,fmaxl(fabsl(hv.real),fabsl(hv.imag)));
        ls=fmaxl(ls,fmaxl(fabsl(sv.real),fabsl(sv.imag)));
    }
    d.h_norm_lower=lh;d.s_norm_lower=ls;
    for(b=0;b<nb;++b){
        long double cn2=0.0L,cm=0.0L,nh=0.0L,ns=0.0L,nr=0.0L;
        long double e=energy[b],scale,den,err,upper,strict;
        if(!isfinite(e))return OMX_E_NONFINITE;
        if(b && e<energy[b-1])return OMX_E_GEOMETRY;
        for(j=0;j<n;++j){
            const OMXInputComplex v=residual_vector(c,column_major?b*n+j:j*nb+b);
            long double cr=v.real,ci=v.imag;
            if(!isfinite(cr)||!isfinite(ci))return OMX_E_NONFINITE;
            cn2+=cr*cr+ci*ci;
            cm=fmaxl(cm,fmaxl(fabsl(cr),fabsl(ci)));
        }
        if(!isfinite(cn2)||!(cn2>0.0L))return OMX_E_GEOMETRY;
        for(i=0;i<n;++i){
            long double hr=0.0L,hi=0.0L,sr=0.0L,si=0.0L,rr,ri;
            for(j=0;j<n;++j){
                const OMXInputComplex v=residual_vector(c,column_major?b*n+j:j*nb+b);
                const OMXInputComplex hv=residual_element(h,n,i,j,hermitian),sv=residual_element(s,n,i,j,hermitian);
                long double cr=v.real,ci=v.imag;
                hr+=(long double)hv.real*cr-(long double)hv.imag*ci;
                hi+=(long double)hv.real*ci+(long double)hv.imag*cr;
                sr+=(long double)sv.real*cr-(long double)sv.imag*ci;
                si+=(long double)sv.real*ci+(long double)sv.imag*cr;
            }
            rr=hr-e*sr;ri=hi-e*si;
            nh+=hr*hr+hi*hi;ns+=sr*sr+si*si;nr+=rr*rr+ri*ri;
        }
        if(!isfinite(nh)||!isfinite(ns)||!isfinite(nr))return OMX_E_NONFINITE;
        strict=sqrtl(nr)/(sqrtl(nh)+fabsl(e)*sqrtl(ns)+1.0e-30L);
        if(!isfinite(strict))return OMX_E_NONFINITE;
        if(b==0 || strict>d.max_strict_residual){
            d.max_strict_residual=strict;d.worst_strict_band0=b;
        }
        if(strict>(long double)tol)++d.strict_exceed_count;
        scale=lh+fabsl(e)*ls;
        /* Round the denominator down and the numerator/error up with
         * slack larger than the operation-count rounding allowance. */
        den=scale*sqrtl(cn2)*(1.0L-slack)*(1.0L-slack);
        err=slack*2.0L*(long double)n*scale*cm*sqrtl(2.0L*(long double)n);
        if(!isfinite(den)||!(den>0.0L)||!isfinite(err)){
            upper=INFINITY;
        }else{
            upper=((sqrtl(nr)*(1.0L+slack)+err)*(1.0L+slack)/den)
                *(1.0L+slack);
        }
        if(b==0 || upper>d.max_design_upper){
            d.max_design_upper=upper;d.worst_design_band0=b;
        }
        /* An insufficient bound is not a measured failure of r_design. */
        if(!isfinite(upper)||upper>(long double)tol)d.norm_bound_inconclusive=1;
        ++d.n_band_checked;
    }
    *out=d;
    return d.norm_bound_inconclusive?OMX_E_GEOMETRY:OMX_OK;
}

static OMXStatus bind_impl(
    const OMXP1G2FreshHSKSBind *r,double hermitian_tol,
    OMXP1G2FreshHSKSDiagnostics *out,
    OMXP1G2TransportResidualDiagnostics *transport)
{
    const OMXP1G2FreshKSManifest *m;
    const OMXP1G2FreshSCFSession *source;
    const OMXP1G2FreshKSAtK *k;
    OMXBlochBuild builder={0};
    OMXBlochDiagnostics bloch={0};
    OMXP1G2FreshHSKSDiagnostics diag={0};
    OMXInputComplex *h=NULL,*s=NULL;
    OMXStatus status=OMX_OK;
    size_t n,nb,i,j,b,n2;
    double worst_s=0.0,worst_res=0.0;

    if(!r || !out || !r->manifest || !r->session ||
       !r->ks_at_k || !r->outputs)
        return OMX_E_NULL;
    m=r->manifest;source=r->session;k=r->ks_at_k;
    if(!source->input || !source->fresh_scfout ||
       !source->gamma_energy_ha || !source->ao_guides ||
       !source->source_k_frac || !k->raw_s || !k->ks_c ||
       !k->energy_ha)return OMX_E_NULL;
    n=source->input->n_ao;
    nb=source->n_gamma_band;
    if(m->contract_version!=1 ||
       !n || !nb || nb>n ||
       m->n_ao!=n || m->n_band!=nb ||
       m->n_k!=source->n_k ||
       source->fresh_scfout->n_ao!=n ||
       source->fresh_scfout->n_atom!=source->input->n_atom ||
       k->n_ao!=n || k->n_band!=nb ||
       k->native_k_index>=source->n_k ||
       source->k_capacity<source->n_k ||
       source->gamma_capacity<nb ||
       n>SIZE_MAX/n || n>SIZE_MAX/nb ||
       k->raw_s_capacity<n*n ||
       k->ks_capacity<n*nb || k->energy_capacity<nb ||
       !isfinite(m->chemical_potential_ha) ||
       !isfinite(source->fresh_scfout->chemical_potential_ha) ||
       !isfinite(r->s_match_tol) || r->s_match_tol<=0.0 ||
       !isfinite(r->relative_residual_tol) ||
       r->relative_residual_tol<=0.0)
        return OMX_E_RANGE;
    if(!matching_sha(m->fresh_dat_sha256,
                     source->fresh_dat_sha256) ||
       !matching_sha(m->fresh_scfout_sha256,
                     source->fresh_scfout_sha256) ||
       !matching_sha(m->fresh_scfout_sha256,
                     k->fresh_scfout_sha256) ||
       !matching_sha(m->fresh_ks_source_sha256,
                     source->fresh_ks_source_sha256) ||
       !matching_sha(m->fresh_ks_source_sha256,
                     k->fresh_ks_source_sha256) ||
       m->chemical_potential_ha!=
           source->fresh_scfout->chemical_potential_ha)
        return OMX_E_GEOMETRY;
    for(i=0;i<3;++i) {
        double a=source->source_k_frac[k->native_k_index][i];
        if(!isfinite(a) || !isfinite(k->k_frac[i]) ||
           fabs(a-k->k_frac[i])>1e-12)
            return OMX_E_GEOMETRY;
    }
    n2=n*n;
    if(n2>SIZE_MAX/sizeof(*h))return OMX_E_OVERFLOW;
    h=(OMXInputComplex *)calloc(n2,sizeof(*h));
    s=(OMXInputComplex *)calloc(n2,sizeof(*s));
    if(!h || !s) {status=OMX_E_MEMORY;goto done;}
    builder.scf=source->fresh_scfout;
    for(i=0;i<3;++i)builder.k_frac[i]=k->k_frac[i];
    builder.h_k=h;builder.s_k=s;
    builder.h_capacity=n2;builder.s_capacity=n2;
    status=omx_bloch_build(&builder,&bloch);
    if(status!=OMX_OK)goto done;
    diag.max_h_hermiticity=bloch.max_h_hermiticity;
    diag.max_s_hermiticity=bloch.max_s_hermiticity;
    if(bloch.max_h_hermiticity>hermitian_tol ||
       bloch.max_s_hermiticity>hermitian_tol) {
        OMX_FAILURE_DIAG("HS_BIND_FAILURE stage=hermiticity native=%zu antiH=%.17g antiS=%.17g tol=%.17g\n",k->native_k_index,bloch.max_h_hermiticity,bloch.max_s_hermiticity,hermitian_tol);
        status=OMX_E_GEOMETRY;goto done;
    }
    for(i=0;i<n2;++i) {
        double complex diff=z(s[i])-z(k->raw_s[i]);
        if(!isfinite(creal(diff)) || !isfinite(cimag(diff))) {
            status=OMX_E_NONFINITE;goto done;
        }
        if(cabs(diff)>worst_s)worst_s=cabs(diff);
    }
    if(worst_s>r->s_match_tol) {
        OMX_FAILURE_DIAG("HS_BIND_FAILURE stage=metric_identity native=%zu diff=%.17g tol=%.17g\n",k->native_k_index,worst_s,r->s_match_tol);
        status=OMX_E_GEOMETRY;goto done;
    }
    /*
     * Raw generalized KS eigenproblem, all supplied bands:
     *   R_b = H C_b - E_b S C_b.
     * Relative L2 residual norm = ||R|| / (||HC||+|E| ||SC||+eps).
     * No Hermitian "repair" or band reordering. The gate is an explicit
     * caller preflight; it is not permission to waive KS-STRICT.
     */
    if(transport){
        status=omx_ks_design_residuals(h,s,k->ks_c,k->energy_ha,n,nb,0,0,r->relative_residual_tol,transport);
        if(status!=OMX_OK)goto done;
        worst_res=(double)transport->max_strict_residual;
    }else for(b=0;b<nb;++b) {
        long double numer=0.0L,nh=0.0L,ns=0.0L;
        double e=k->energy_ha[b];
        double relative;
        if(!isfinite(e)) {status=OMX_E_NONFINITE;goto done;}
        if(b && e<k->energy_ha[b-1]) {
            status=OMX_E_GEOMETRY;goto done;
        }
        for(i=0;i<n;++i) {
            double complex hc=0.0,sc=0.0,resid;
            for(j=0;j<n;++j) {
                double complex c=z(k->ks_c[j*nb+b]);
                if(!isfinite(creal(c)) || !isfinite(cimag(c))) {
                    status=OMX_E_NONFINITE;goto done;
                }
                hc+=z(h[i*n+j])*c;
                sc+=z(s[i*n+j])*c;
            }
            resid=hc-e*sc;
            if(!isfinite(creal(resid)) || !isfinite(cimag(resid)) ||
               !isfinite(creal(hc)) || !isfinite(cimag(hc)) ||
               !isfinite(creal(sc)) || !isfinite(cimag(sc))) {
                status=OMX_E_NONFINITE;goto done;
            }
            numer+=(long double)creal(resid)*creal(resid)+
                   (long double)cimag(resid)*cimag(resid);
            nh+=(long double)creal(hc)*creal(hc)+
                (long double)cimag(hc)*cimag(hc);
            ns+=(long double)creal(sc)*creal(sc)+
                (long double)cimag(sc)*cimag(sc);
        }
        if(!isfinite(numer) || !isfinite(nh) || !isfinite(ns)) {
            status=OMX_E_NONFINITE;goto done;
        }
        relative=(double)(sqrtl(numer)/
                 (sqrtl(nh)+fabsl((long double)e)*sqrtl(ns)+1.0e-30L));
        if(!isfinite(relative)) {status=OMX_E_NONFINITE;goto done;}
        if(relative>worst_res)worst_res=relative;
        if(relative>r->relative_residual_tol) {
            OMX_FAILURE_DIAG("HS_BIND_FAILURE stage=residual native=%zu band0=%zu k=(%.17g,%.17g,%.17g) E_Ha=%.17g residual=%.17g tol=%.17g\n",k->native_k_index,b,k->k_frac[0],k->k_frac[1],k->k_frac[2],e,relative,r->relative_residual_tol);
            status=OMX_E_GEOMETRY;goto done;
        }
    }
    /* All H/S, μ and manifest preflight must complete BEFORE publication. */
    status=omx_p1g2_fresh_scf_ks_to_cwf(
        source,k,r->n_cwf,r->outputs);
    if(status!=OMX_OK){OMX_FAILURE_DIAG("HS_BIND_FAILURE stage=polar_cwf native=%zu status=%d\n",k->native_k_index,(int)status);goto done;}
    diag.max_s_difference=worst_s;
    diag.max_relative_residual=worst_res;
    diag.k_index=k->native_k_index;
    diag.n_band_checked=nb;
    diag.chemical_potential_ha=m->chemical_potential_ha;
    *out=diag;
done:
    free(h);
    free(s);
    return status;
}

OMXStatus omx_p1g2_fresh_hs_ks_bind(
    const OMXP1G2FreshHSKSBind *r,OMXP1G2FreshHSKSDiagnostics *out)
{
    if(!r)return OMX_E_NULL;
    return bind_impl(r,r->s_match_tol,out,NULL);
}

OMXStatus omx_p1g2_fresh_hs_ks_bind_separate(
    const OMXP1G2FreshHSKSBind *r,double hermitian_tol,
    OMXP1G2FreshHSKSDiagnostics *out)
{
    if(!r)return OMX_E_NULL;
    if(!isfinite(hermitian_tol)||hermitian_tol<=0||hermitian_tol>1e-8 ||
       r->s_match_tol>1e-10 || r->relative_residual_tol>1e-7)return OMX_E_RANGE;
#ifdef OMX_PRODUCTION_BUILD
    OMXP1G2TransportResidualDiagnostics d={0};
    OMXStatus status=bind_impl(r,hermitian_tol,out,&d);
    if(status!=OMX_OK && d.n_band_checked && d.norm_bound_inconclusive)
        fprintf(stderr,"KS binding error: native=%zu band0=%zu design_upper=%.6Lg tolerance=%.6g\n",r->ks_at_k->native_k_index,d.worst_design_band0,d.max_design_upper,r->relative_residual_tol);
    return status;
#elif defined(OMX_ENABLE_CRPA_FIRST_DIAGNOSTIC)
    OMXP1G2TransportResidualDiagnostics d={0};
    OMXStatus status=bind_impl(r,hermitian_tol,out,&d);
    fprintf(stderr,"CRPA_FIRST_SOURCE_RESIDUAL native=%zu bands=%zu strict=%.17Lg "
        "design_upper=%.17Lg strict_exceed=%zu bound_status=%s bind_status=%d\n",
        r->ks_at_k?r->ks_at_k->native_k_index:SIZE_MAX,d.n_band_checked,
        d.max_strict_residual,d.max_design_upper,d.strict_exceed_count,
        d.norm_bound_inconclusive?"INCONCLUSIVE":"BOUND_CHECKED",(int)status);
    return status;
#else
    return bind_impl(r,hermitian_tol,out,NULL);
#endif
}

OMXStatus omx_p1g2_fresh_hs_ks_bind_transport(
    const OMXP1G2FreshHSKSBind *r,double hermitian_tol,
    OMXP1G2TransportResidualDiagnostics *out)
{
    OMXP1G2FreshHSKSDiagnostics unused={0};
    if(!r || !out)return OMX_E_NULL;
    *out=(OMXP1G2TransportResidualDiagnostics){0};
    if(!isfinite(hermitian_tol)||hermitian_tol<=0||hermitian_tol>1e-8 ||
       r->s_match_tol>1e-10 || r->relative_residual_tol>1e-7)return OMX_E_RANGE;
    return bind_impl(r,hermitian_tol,&unused,out);
}
