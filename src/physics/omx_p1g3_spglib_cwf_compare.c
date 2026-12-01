/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_spglib_cwf.h"
#include "omx_failure_diag.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static int finite_complex(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

static OMXStatus cwf_gram(
    size_t n_ao,size_t n_cwf,
    const double complex *phi,const double complex *metric,
    double *max_error)
{
    size_t a,b,i,j;
    double max_value=0.0;
    for(a=0;a<n_cwf;++a) {
        for(b=0;b<n_cwf;++b) {
            double complex product=0.0;
            for(i=0;i<n_ao;++i) {
                double complex inner=0.0;
                for(j=0;j<n_ao;++j)
                    inner+=metric[i*n_ao+j]*phi[j*n_cwf+b];
                product+=conj(phi[i*n_cwf+a])*inner;
            }
            if(!finite_complex(product))return OMX_E_NONFINITE;
            if(cabs(product-(a==b?1.0:0.0))>max_value)
                max_value=cabs(product-(a==b?1.0:0.0));
        }
    }
    *max_error=max_value;
    return OMX_OK;
}

static OMXStatus compare_impl(
    const OMXP1G3SpglibCWFCompareRequest *r,
    OMXP1G3SpglibCWFCompareDiagnostics *diagnostics,int benchmark)
{
    OMXP1G3SpglibCWFCompareDiagnostics result={0};
    double complex *transformed=NULL;
    OMXStatus st;
    size_t n,nc,ao2,cwf2,i,j,a,b;
    if(!r || !diagnostics || !r->source_cwf || !r->target_cwf ||
       !r->metric_source || !r->metric_target || !r->ao_action ||
       !r->guide_u || !r->stored_u)return OMX_E_NULL;
    n=r->n_ao;nc=r->n_cwf;
    if(!n || !nc || nc>n ||
       (r->antiunitary!=0 && r->antiunitary!=1) ||
       !isfinite(r->tolerance) || r->tolerance<=0.0 ||
       r->tolerance>1e-6)return OMX_E_RANGE;
    if(n>SIZE_MAX/n || nc>SIZE_MAX/nc ||
       n>SIZE_MAX/nc)return OMX_E_OVERFLOW;
    ao2=n*n;cwf2=nc*nc;
    if(n*nc>SIZE_MAX/sizeof(*transformed))return OMX_E_OVERFLOW;
    for(i=0;i<ao2;++i)
        if(!finite_complex(r->ao_action[i]) ||
           !finite_complex(r->metric_source[i]) ||
           !finite_complex(r->metric_target[i]))return OMX_E_NONFINITE;
    for(i=0;i<n*nc;++i)
        if(!finite_complex(r->source_cwf[i]) ||
           !finite_complex(r->target_cwf[i]))return OMX_E_NONFINITE;
    for(i=0;i<cwf2;++i)
        if(!finite_complex(r->guide_u[i]) ||
           !finite_complex(r->stored_u[i]))return OMX_E_NONFINITE;
    st=cwf_gram(n,nc,r->source_cwf,r->metric_source,
                &result.source_gram_error);
    if(st!=OMX_OK)return st;
    st=cwf_gram(n,nc,r->target_cwf,r->metric_target,
                &result.target_gram_error);
    if(st!=OMX_OK)return st;
    for(i=0;i<cwf2;++i) {
        double diff=cabs(r->guide_u[i]-r->stored_u[i]);
        if(diff>result.max_u_difference)result.max_u_difference=diff;
    }
    transformed=(double complex *)calloc(n*nc,sizeof(*transformed));
    if(!transformed)return OMX_E_MEMORY;
    for(i=0;i<n;++i)
        for(a=0;a<nc;++a) {
            double complex sum=0.0;
            for(j=0;j<n;++j) {
                double complex z=r->source_cwf[j*nc+a];
                sum+=r->ao_action[i*n+j]*
                     (r->antiunitary?conj(z):z);
            }
            transformed[i*nc+a]=sum;
        }
    for(i=0;i<n;++i) {
        for(b=0;b<nc;++b) {
            double complex predicted_guide=0.0,predicted_saved=0.0;
            const double complex target=r->target_cwf[i*nc+b];
            for(a=0;a<nc;++a) {
                predicted_guide+=transformed[i*nc+a]*
                                 r->guide_u[a*nc+b];
                predicted_saved+=transformed[i*nc+a]*
                                 r->stored_u[a*nc+b];
            }
            if(!finite_complex(predicted_guide) ||
               !finite_complex(predicted_saved)) {
                free(transformed);return OMX_E_NONFINITE;
            }
            if(cabs(predicted_guide-target)>
                result.max_guide_cwf_residual)
                result.max_guide_cwf_residual=
                    cabs(predicted_guide-target);
            if(cabs(predicted_saved-target)>
                result.max_saved_cwf_residual)
                result.max_saved_cwf_residual=
                    cabs(predicted_saved-target);
        }
    }
    free(transformed);
    /* A physical PASS requires original CWF metric and complex gauge
     * equality; a merely unitary or group-equivalent U is insufficient. */
#ifdef OMX_PRODUCTION_BUILD
    if(benchmark)return OMX_E_UNSUPPORTED;
    double span_limit=r->tolerance;
#else
    if(benchmark && r->tolerance!=1e-8)return OMX_E_RANGE;
    double span_limit=benchmark?1e-6:r->tolerance;
#endif
    if(result.source_gram_error>r->tolerance ||
       result.target_gram_error>r->tolerance ||
       result.max_u_difference>r->tolerance ||
       result.max_guide_cwf_residual>span_limit ||
       result.max_saved_cwf_residual>span_limit){
        OMX_FAILURE_DIAG("PHYSICAL_U_FAILURE sourceGram=%.17g targetGram=%.17g Udiff=%.17g guidePhi=%.17g physicalPhi=%.17g tol=%.17g\n",result.source_gram_error,result.target_gram_error,result.max_u_difference,result.max_guide_cwf_residual,result.max_saved_cwf_residual,r->tolerance);
        return OMX_E_GEOMETRY;
    }
    *diagnostics=result;
    return OMX_OK;
}

OMXStatus omx_p1g3_spglib_compare_genuine_cwf_u(
    const OMXP1G3SpglibCWFCompareRequest *r,
    OMXP1G3SpglibCWFCompareDiagnostics *diagnostics)
{ return compare_impl(r,diagnostics,0); }

#ifndef OMX_PRODUCTION_BUILD
#include "omx_devel_cwf_benchmark.inc"
#endif
