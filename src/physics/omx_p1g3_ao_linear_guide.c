/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_ao_linear_guide.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Check linear independence without changing the physical input columns. */
static OMXStatus independent_columns(
    const double complex *guide, size_t n_ao, size_t n_cwf)
{
    double complex *orth=NULL,*residual=NULL;
    OMXStatus st=OMX_OK;
    size_t a,b,i;
    if(n_ao>SIZE_MAX/n_cwf ||
       n_ao*n_cwf>SIZE_MAX/sizeof(*orth) ||
       n_ao>SIZE_MAX/sizeof(*residual))
        return OMX_E_OVERFLOW;
    orth=(double complex *)calloc(n_ao*n_cwf,sizeof(*orth));
    residual=(double complex *)calloc(n_ao,sizeof(*residual));
    if(!orth || !residual) {st=OMX_E_MEMORY;goto done;}
    for(a=0;a<n_cwf;++a) {
        long double norm=0.0L;
        for(i=0;i<n_ao;++i)
            residual[i]=guide[i*n_cwf+a];
        /* Modified Gram-Schmidt; preserve original nonorthogonal guides. */
        for(b=0;b<a;++b) {
            double complex overlap=0.0;
            for(i=0;i<n_ao;++i)
                overlap+=conj(orth[i*n_cwf+b])*residual[i];
            if(!isfinite(creal(overlap)) || !isfinite(cimag(overlap))) {
                st=OMX_E_NONFINITE;goto done;
            }
            for(i=0;i<n_ao;++i)
                residual[i]-=overlap*orth[i*n_cwf+b];
        }
        for(i=0;i<n_ao;++i) {
            long double re=creal(residual[i]),im=cimag(residual[i]);
            norm+=re*re+im*im;
        }
        if(!isfinite(norm)) {st=OMX_E_NONFINITE;goto done;}
        if(norm<=1.0e-20L) {st=OMX_E_GEOMETRY;goto done;}
        for(i=0;i<n_ao;++i)
            orth[i*n_cwf+a]=residual[i]/sqrtl(norm);
    }
done:
    free(orth);
    free(residual);
    return st;
}

OMXStatus omx_p1g3_build_ao_linear_guide(
    const OMXP1G3AOLinearGuideRequest *r)
{
    OMXStatus st;
    double complex *scratch=NULL;
    unsigned char *seen=NULL;
    long double *norm2=NULL;
    size_t n_ao,n_cwf,n_elements,i,j;
    if(!r || !r->crystal || !r->basis || !r->terms || !r->guide)
        return OMX_E_NULL;
    n_ao=r->basis->n_ao;n_cwf=r->n_cwf;
    if(!n_ao || !n_cwf || n_cwf>n_ao || !r->n_terms)
        return OMX_E_RANGE;
    st=omx_validate_basis(r->crystal,r->basis);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(n_ao,n_cwf,&n_elements);
    if(st!=OMX_OK)return st;
    if(r->guide_capacity<n_elements)return OMX_E_CAPACITY;
    if(n_elements>SIZE_MAX/sizeof(*scratch) ||
       n_cwf>SIZE_MAX/sizeof(*norm2))
        return OMX_E_OVERFLOW;
    /* Source terms cannot exceed distinct (AO,guide) entries. */
    if(r->n_terms>n_elements)return OMX_E_RANGE;
    scratch=(double complex *)calloc(n_elements,sizeof(*scratch));
    seen=(unsigned char *)calloc(n_elements,1);
    norm2=(long double *)calloc(n_cwf,sizeof(*norm2));
    if(!scratch || !seen || !norm2) {
        st=OMX_E_MEMORY;goto done;
    }
    for(i=0;i<r->n_terms;++i) {
        const OMXP1G3AOLinearGuideTerm *t=&r->terms[i];
        const OMXOrbital *o;
        size_t slot;
        long double re,im;
        if(t->ao_index>=n_ao || t->guide_index>=n_cwf) {
            st=OMX_E_RANGE;goto done;
        }
        o=&r->basis->orbitals[t->ao_index];
        if(o->atom_index!=t->atom_index ||
           o->l!=t->l || o->m!=t->m ||
           o->radial_index!=t->radial_index) {
            st=OMX_E_GEOMETRY;goto done;
        }
        slot=t->ao_index*n_cwf+t->guide_index;
        if(seen[slot]) {st=OMX_E_DUPLICATE;goto done;}
        re=creal(t->coefficient);
        im=cimag(t->coefficient);
        if(!isfinite(re) || !isfinite(im)) {
            st=OMX_E_NONFINITE;goto done;
        }
        if(re==0.0L && im==0.0L) {st=OMX_E_RANGE;goto done;}
        seen[slot]=1;
        scratch[slot]=t->coefficient;
        norm2[t->guide_index]+=re*re+im*im;
        if(!isfinite(norm2[t->guide_index])) {
            st=OMX_E_NONFINITE;goto done;
        }
    }
    for(j=0;j<n_cwf;++j) {
        long double norm;
        if(norm2[j]<=0.0L) {st=OMX_E_GEOMETRY;goto done;}
        norm=sqrtl(norm2[j]);
        if(!isfinite(norm) || norm<=0.0L) {
            st=OMX_E_NONFINITE;goto done;
        }
        for(i=0;i<n_ao;++i) {
            scratch[i*n_cwf+j]/=(double)norm;
            if(!isfinite(creal(scratch[i*n_cwf+j])) ||
               !isfinite(cimag(scratch[i*n_cwf+j]))) {
                st=OMX_E_NONFINITE;goto done;
            }
        }
    }
    st=independent_columns(scratch,n_ao,n_cwf);
    if(st!=OMX_OK)goto done;
    memcpy(r->guide,scratch,n_elements*sizeof(*scratch));
done:
    free(scratch);
    free(seen);
    free(norm2);
    return st;
}
