/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_guide_rep.h"
#include "omx_failure_diag.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int finite_z(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

static OMXStatus invert_gram_solve(double complex *a, double complex *b,
                                  size_t n, double tolerance)
{
    size_t column, row, j;
    for (column = 0; column < n; ++column) {
        size_t pivot = column;
        double largest = cabs(a[column*n+column]);
        for (row = column+1; row < n; ++row) {
            double value = cabs(a[row*n+column]);
            if (value > largest) {
                largest = value;
                pivot = row;
            }
        }
        if (!isfinite(largest) || largest <= tolerance*tolerance){
            OMX_FAILURE_DIAG("GUIDE_FAILURE stage=gram_pivot col=%zu pivot=%.17g tol=%.17g\n",column,largest,tolerance*tolerance);
            return OMX_E_GEOMETRY;
        }
        if (pivot != column) {
            for (j=0; j<n; ++j) {
                double complex tmp=a[column*n+j];
                a[column*n+j]=a[pivot*n+j];
                a[pivot*n+j]=tmp;
                tmp=b[column*n+j];
                b[column*n+j]=b[pivot*n+j];
                b[pivot*n+j]=tmp;
            }
        }
        {
            double complex diag=a[column*n+column];
            for (j=0; j<n; ++j) {
                a[column*n+j]/=diag;
                b[column*n+j]/=diag;
            }
        }
        for (row=0; row<n; ++row) {
            double complex factor;
            if (row==column) continue;
            factor=a[row*n+column];
            for (j=0; j<n; ++j) {
                a[row*n+j]-=factor*a[column*n+j];
                b[row*n+j]-=factor*b[column*n+j];
            }
        }
    }
    for (row=0; row<n*n; ++row)
        if (!finite_z(b[row])) return OMX_E_NONFINITE;
    return OMX_OK;
}

static OMXStatus derive_impl(
    size_t n_ao, size_t n_cwf,
    const double complex *ao_action,
    const double complex *guide_source,
    const double complex *guide_target,
    const double complex *metric_source,
    const double complex *metric_target,
    int antiunitary, double tolerance,
    double complex *guide_unitary, size_t output_capacity,
    OMXP1G3GuideFailureObserver observer,void *context,double *benchmark_span)
{
    size_t ao2, n2, n, i, j, a, b;
    double complex *transformed = NULL, *gram = NULL, *cross = NULL;
    OMXStatus status=OMX_OK;
    const char *stage="allocation";
    size_t first_ao=SIZE_MAX,first_col=SIZE_MAX;
    double first_diff=NAN;
    int solved=0;
#ifdef OMX_PRODUCTION_BUILD
    if(benchmark_span)return OMX_E_UNSUPPORTED;
#else
    double worst_span=0.0;
#endif
    if (!ao_action || !guide_source || !guide_target ||
        !metric_source || !metric_target || !guide_unitary)
        return OMX_E_NULL;
    if (!n_ao || !n_cwf || n_cwf>n_ao ||
        (antiunitary!=0 && antiunitary!=1) ||
        !isfinite(tolerance) || tolerance<=0.0 || tolerance>1.0e-6)
        return OMX_E_RANGE;
    if (n_ao>SIZE_MAX/n_ao || n_cwf>SIZE_MAX/n_cwf ||
        n_ao>SIZE_MAX/n_cwf)
        return OMX_E_OVERFLOW;
    ao2=n_ao*n_ao;
    n2=n_cwf*n_cwf;
    n=n_ao*n_cwf;
    if (output_capacity<n2)
        return OMX_E_CAPACITY;
    if (ao2>SIZE_MAX/sizeof(*transformed) ||
        n2>SIZE_MAX/sizeof(*transformed) ||
        n>SIZE_MAX/sizeof(*transformed))
        return OMX_E_OVERFLOW;

    for (i=0; i<ao2; ++i) {
        if (!finite_z(ao_action[i]) || !finite_z(metric_source[i]) ||
            !finite_z(metric_target[i]))
            return OMX_E_NONFINITE;
    }
    for (i=0; i<n; ++i)
        if (!finite_z(guide_source[i]) || !finite_z(guide_target[i]))
            return OMX_E_NONFINITE;
    for (i=0; i<n_ao; ++i) {
        for (j=0; j<n_ao; ++j) {
            if (cabs(metric_source[i*n_ao+j]-
                     conj(metric_source[j*n_ao+i]))>tolerance ||
                cabs(metric_target[i*n_ao+j]-
                     conj(metric_target[j*n_ao+i]))>tolerance)
                return OMX_E_GEOMETRY;
        }
    }

    transformed=(double complex *)malloc(n*sizeof(*transformed));
    gram=(double complex *)malloc(n2*sizeof(*gram));
    cross=(double complex *)malloc(n2*sizeof(*cross));
    if (!transformed || !gram || !cross) {
        status=OMX_E_MEMORY;
        goto done;
    }
    stage="transform";
    /* Apply the externally source-attested AO rotation, without guessing it. */
    for (i=0; i<n_ao; ++i) {
        for (a=0; a<n_cwf; ++a) {
            double complex value=0.0;
            for (j=0; j<n_ao; ++j) {
                double complex g=guide_source[j*n_cwf+a];
                value+=ao_action[i*n_ao+j]*(antiunitary ? conj(g):g);
            }
            if (!finite_z(value)) {status=OMX_E_NONFINITE;goto done;}
            transformed[i*n_cwf+a]=value;
        }
    }
    stage="metric_covariance";
    /* Metric-aware guide Gram and projected target guide matrices. */
    for (a=0; a<n_cwf; ++a) {
        for (b=0; b<n_cwf; ++b) {
            double complex sa=0.0, x=0.0, sm=0.0;
            for (i=0; i<n_ao; ++i) {
                double complex v=0.0, tgt=0.0, old=0.0;
                for (j=0; j<n_ao; ++j) {
                    v+=metric_target[i*n_ao+j]*
                       transformed[j*n_cwf+b];
                    tgt+=metric_target[i*n_ao+j]*
                         guide_target[j*n_cwf+b];
                    old+=metric_source[i*n_ao+j]*
                         guide_source[j*n_cwf+b];
                }
                sa+=conj(transformed[i*n_cwf+a])*v;
                x+=conj(transformed[i*n_cwf+a])*tgt;
                sm+=conj(guide_source[i*n_cwf+a])*old;
            }
            if (!finite_z(sa) || !finite_z(sm) || !finite_z(x)) {
                status=OMX_E_NONFINITE;goto done;
            }
            if (cabs(sa-(antiunitary ? conj(sm):sm))>tolerance) {
                OMX_FAILURE_DIAG("GUIDE_FAILURE stage=metric_covariance a=%zu b=%zu diff=%.17g tol=%.17g\n",a,b,cabs(sa-(antiunitary?conj(sm):sm)),tolerance);
                status=OMX_E_GEOMETRY;goto done;
            }
            gram[a*n_cwf+b]=sa;
            cross[a*n_cwf+b]=x;
        }
    }
    stage="gram_solve";
    status=invert_gram_solve(gram,cross,n_cwf,tolerance);
    if (status!=OMX_OK)
        goto done;
    solved=1;
    stage="unitarity";
    /* The projected action must be genuinely unitary on the guide span. */
    for (a=0; a<n_cwf; ++a) {
        for (b=0; b<n_cwf; ++b) {
            double complex overlap=0.0;
            for (j=0; j<n_cwf; ++j)
                overlap+=conj(cross[j*n_cwf+a])*cross[j*n_cwf+b];
            if (!finite_z(overlap)) {status=OMX_E_NONFINITE;goto done;}
            if (cabs(overlap-(a==b ? 1.0:0.0))>tolerance) {
                OMX_FAILURE_DIAG("GUIDE_FAILURE stage=unitarity a=%zu b=%zu diff=%.17g tol=%.17g\n",a,b,cabs(overlap-(a==b?1.0:0.0)),tolerance);
                status=OMX_E_GEOMETRY;goto done;
            }
        }
    }
    stage="span";
    for (i=0; i<n_ao; ++i) {
        for (b=0; b<n_cwf; ++b) {
            double complex value=0.0;
            for (a=0; a<n_cwf; ++a)
                value+=transformed[i*n_cwf+a]*cross[a*n_cwf+b];
            if (!finite_z(value)) {status=OMX_E_NONFINITE;goto done;}
            double diff=cabs(value-guide_target[i*n_cwf+b]);
#ifndef OMX_PRODUCTION_BUILD
            if(benchmark_span&&!isfinite(diff)){status=OMX_E_NONFINITE;goto done;}
            if(benchmark_span){
                if(diff>worst_span)worst_span=diff;
                if(diff>tolerance && first_ao==SIZE_MAX){first_ao=i;first_col=b;first_diff=diff;}
                continue;
            }
#endif
            if (diff>tolerance) {
                OMX_FAILURE_DIAG("GUIDE_FAILURE stage=span ao=%zu b=%zu diff=%.17g tol=%.17g\n",i,b,cabs(value-guide_target[i*n_cwf+b]),tolerance);
                first_ao=i;first_col=b;first_diff=cabs(value-guide_target[i*n_cwf+b]);
                status=OMX_E_GEOMETRY;goto done;
            }
        }
    }
#ifndef OMX_PRODUCTION_BUILD
    if(benchmark_span){
        *benchmark_span=worst_span;
        if(worst_span>tolerance)
            fprintf(stderr,"BENCHMARK_STRICT_SPAN_FAIL ao=%zu col=%zu first=%.17g max=%.17g\n",first_ao,first_col,first_diff,worst_span);
        if(worst_span>1e-6){status=OMX_E_GEOMETRY;goto done;}
    }
#endif
    memcpy(guide_unitary,cross,n2*sizeof(*cross));
done:
    if(status!=OMX_OK && observer && omx_failure_diag_enabled())
        observer(context,stage,ao_action,solved?cross:NULL,first_ao,first_col,first_diff);
    free(transformed);
    free(gram);
    free(cross);
    return status;
}

OMXStatus omx_p1g3_derive_guide_unitary_observed(
    size_t n_ao, size_t n_cwf,
    const double complex *ao_action,
    const double complex *guide_source,
    const double complex *guide_target,
    const double complex *metric_source,
    const double complex *metric_target,
    int antiunitary, double tolerance,
    double complex *guide_unitary, size_t output_capacity,
    OMXP1G3GuideFailureObserver observer,void *context)
{
    return derive_impl(n_ao,n_cwf,ao_action,guide_source,guide_target,metric_source,metric_target,antiunitary,tolerance,guide_unitary,output_capacity,observer,context,NULL);
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_devel_guide_benchmark.inc"
#endif
OMXStatus omx_p1g3_derive_guide_unitary(
    size_t n_ao,size_t n_cwf,const double complex *ao_action,
    const double complex *guide_source,const double complex *guide_target,
    const double complex *metric_source,const double complex *metric_target,
    int antiunitary,double tolerance,double complex *guide_unitary,
    size_t output_capacity)
{
    return omx_p1g3_derive_guide_unitary_observed(n_ao,n_cwf,ao_action,
        guide_source,guide_target,metric_source,metric_target,antiunitary,
        tolerance,guide_unitary,output_capacity,NULL,NULL);
}

static int max_abs(double *worst,double complex z)
{
    double a=cabs(z);
    if(!isfinite(a))return 0;
    *worst=fmax(*worst,a);return 1;
}

/* Re-evaluate only small, already-live matrices after rejection. */
OMXStatus omx_p1g3_measure_stabilizer(
    size_t n,size_t nc,const double complex *action,
    const double complex *source,const double complex *target,
    const double complex *ss,const double complex *ts,
    const double complex *expected_diag,const double complex *candidate,
    OMXP1G3StabilizerMetrics *metrics)
{
    OMXP1G3StabilizerMetrics d={0};
    double complex *sa=NULL,*t=NULL,*res=NULL;
    OMXStatus status=OMX_E_NONFINITE;
    if(!action||!source||!target||!ss||!ts||!expected_diag||!metrics)
        return OMX_E_NULL;
    if(!n||!nc||nc>n||n>SIZE_MAX/n||n*n>SIZE_MAX/sizeof(*sa))
        return OMX_E_RANGE;
    sa=calloc(n*n,sizeof(*sa));t=calloc(n*nc,sizeof(*t));
    res=calloc(n*nc,sizeof(*res));
    if(!sa||!t||!res){status=OMX_E_MEMORY;goto finish;}
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)
        for(size_t l=0;l<n;++l)sa[i*n+j]+=ts[i*n+l]*action[l*n+j];
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
        double complex x=0;
        for(size_t l=0;l<n;++l)x+=conj(action[l*n+i])*sa[l*n+j];
        if(!max_abs(&d.ao_metric_covariance,x-ss[i*n+j]))goto finish;
    }
    for(size_t i=0;i<n;++i)for(size_t b=0;b<nc;++b){
        for(size_t j=0;j<n;++j)t[i*nc+b]+=action[i*n+j]*source[j*nc+b];
        if(!max_abs(&d.expected_span,t[i*nc+b]*expected_diag[b]-target[i*nc+b]))goto finish;
    }
    for(size_t a=0;a<nc;++a)for(size_t b=0;b<nc;++b){
        double complex gs=0,gt=0;
        for(size_t i=0;i<n;++i){
            double complex x=0,y=0;
            for(size_t j=0;j<n;++j){x+=ss[i*n+j]*source[j*nc+b];y+=ts[i*n+j]*target[j*nc+b];}
            gs+=conj(source[i*nc+a])*x;gt+=conj(target[i*nc+a])*y;
        }
        if(!max_abs(&d.source_gram_identity,gs-(a==b?1.0:0.0))||
           !max_abs(&d.target_gram_identity,gt-(a==b?1.0:0.0)))goto finish;
    }
    if(candidate){
        for(size_t i=0;i<n;++i)for(size_t b=0;b<nc;++b){
            double complex x=0;
            for(size_t a=0;a<nc;++a)x+=t[i*nc+a]*candidate[a*nc+b];
            x-=target[i*nc+b];
            res[i*nc+b]=x;
            if(!max_abs(&d.candidate_span,x))goto finish;
        }
        /* B U - F = T^dagger S_target (T U - X_target). */
        for(size_t i=0;i<n;++i)for(size_t b=0;b<nc;++b){
            sa[i*n+b]=0;
            for(size_t j=0;j<n;++j)sa[i*n+b]+=ts[i*n+j]*res[j*nc+b];
        }
        for(size_t a=0;a<nc;++a)for(size_t b=0;b<nc;++b){
            double complex eq=0,u=0;
            for(size_t i=0;i<n;++i)eq+=conj(t[i*nc+a])*sa[i*n+b];
            for(size_t i=0;i<nc;++i)u+=conj(candidate[i*nc+a])*candidate[i*nc+b];
            if(!max_abs(&d.normal_residual,eq)||
               !max_abs(&d.candidate_unitarity,u-(a==b?1.0:0.0))||
               !max_abs(&d.u_expected_difference,candidate[a*nc+b]-(a==b?expected_diag[b]:0)))goto finish;
        }
    }else d.candidate_span=d.normal_residual=d.u_expected_difference=d.candidate_unitarity=NAN;
    *metrics=d;status=OMX_OK;
finish:
    free(sa);free(t);free(res);return status;
}
