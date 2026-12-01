/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_t2g_ao_adapter.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

OMXStatus omx_p1g3_build_t2g_from_ao_coefficients(
    const OMXP1G3T2GGuideRequest *r)
{
    OMXP1G3AOLinearGuideTerm terms[6]={{0}};
    OMXP1G3AOLinearGuideRequest generic={0};
    OMXStatus st=OMX_OK;
    double complex *scratch=NULL;
    double local_centers[3][3]={{0}};
    const OMXInputOpenMX *input;
    const OMXT2GExperimental *t2g;
    const OMXBasis *basis;
    size_t v_species=SIZE_MAX,v_atom=SIZE_MAX,n_v=0,n_terms=0;
    size_t j,i,k,needed;
    int radial_choice[2];
    double radial_weight[2];
    char error[128]={0};
    if(!r || !r->settings || !r->input || !r->basis ||
       !r->crystal || !r->guide || !r->centers)
        return OMX_E_NULL;
    input=r->input;t2g=r->settings;basis=r->basis;
    if(!t2g->enabled)return OMX_E_UNSUPPORTED;
    st=omx_t2g_experimental_validate(t2g,input,error,sizeof(error));
    if(st!=OMX_OK)return st;
    if(input->n_ao!=basis->n_ao ||
       input->n_atom!=basis->n_atom ||
       input->n_atom!=r->crystal->n_atom ||
       input->n_species!=r->crystal->n_species ||
       !input->species || !input->atoms ||
       !input->ao_offsets || !basis->atom_ao_offsets)
        return OMX_E_RANGE;
    st=omx_validate_basis(r->crystal,basis);
    if(st!=OMX_OK)return st;
    if(r->centers_capacity<3)return OMX_E_CAPACITY;
    st=omx_checked_multiply(basis->n_ao,3,&needed);
    if(st!=OMX_OK)return st;
    if(r->guide_capacity<needed)return OMX_E_CAPACITY;
    if(needed>SIZE_MAX/sizeof(*scratch))return OMX_E_OVERFLOW;
    for(i=0;i<input->n_species;++i) {
        if(!input->species[i].label)return OMX_E_RANGE;
        if(strcmp(input->species[i].label,"V")==0) {
            if(v_species!=SIZE_MAX)return OMX_E_DUPLICATE;
            v_species=i;
        }
    }
    if(v_species==SIZE_MAX)return OMX_E_UNSUPPORTED;
    for(i=0;i<input->n_atom;++i) {
        if(input->atoms[i].species_index>=input->n_species ||
           input->atoms[i].species_index!=r->crystal->atom_species[i] ||
           input->ao_offsets[i]!=basis->atom_ao_offsets[i] ||
           input->ao_offsets[i+1]!=basis->atom_ao_offsets[i+1])
            return OMX_E_GEOMETRY;
        if(input->atoms[i].species_index==v_species) {
            v_atom=i;
            ++n_v;
        }
        for(j=0;j<3;++j)
            if(!isfinite(input->atoms[i].fractional[j]) ||
               fabs(input->atoms[i].fractional[j]-
                    r->crystal->atom_frac[i][j])>1e-9)
                return OMX_E_GEOMETRY;
    }
    if(n_v!=1 || v_atom==SIZE_MAX)return OMX_E_UNSUPPORTED;
    radial_choice[0]=t2g->radial_first;
    radial_choice[1]=t2g->radial_second;
    radial_weight[0]=t2g->weight_first;
    radial_weight[1]=t2g->weight_second;
    for(j=0;j<3;++j) {
        const int m=(int)j; /* native OpenMX real d components 2,3,4 */
        for(k=0;k<2;++k) {
            size_t match=SIZE_MAX,count=0;
            if(radial_choice[k]<0 || radial_weight[k]==0.0)continue;
            for(i=basis->atom_ao_offsets[v_atom];
                i<basis->atom_ao_offsets[v_atom+1];++i) {
                const OMXOrbital *o=&basis->orbitals[i];
                if(o->atom_index==v_atom && o->species_index==v_species &&
                   o->l==2 && o->m==m &&
                   o->radial_index==(size_t)radial_choice[k]) {
                    match=i;
                    ++count;
                }
            }
            if(count!=1 || match==SIZE_MAX)return OMX_E_GEOMETRY;
            terms[n_terms]=(OMXP1G3AOLinearGuideTerm){
                .ao_index=match,.guide_index=j,.atom_index=v_atom,
                .l=2,.m=m,.radial_index=(size_t)radial_choice[k],
                .coefficient=radial_weight[k]
            };
            ++n_terms;
        }
        for(k=0;k<3;++k)
            local_centers[j][k]=r->crystal->atom_frac[v_atom][k];
    }
    if(!n_terms)return OMX_E_RANGE;
    scratch=(double complex *)calloc(needed,sizeof(*scratch));
    if(!scratch)return OMX_E_MEMORY;
    generic.crystal=r->crystal;
    generic.basis=basis;
    generic.terms=terms;
    generic.n_terms=n_terms;
    generic.n_cwf=3;
    generic.guide=scratch;
    generic.guide_capacity=needed;
    st=omx_p1g3_build_ao_linear_guide(&generic);
    if(st==OMX_OK) {
        memcpy(r->guide,scratch,needed*sizeof(*scratch));
        memcpy(r->centers,local_centers,sizeof(local_centers));
    }
    free(scratch);
    return st;
}
