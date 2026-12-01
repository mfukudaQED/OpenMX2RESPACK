/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_openmx_ao_guide.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

OMXStatus omx_p1g3_build_openmx_ao_guides(
    const OMXP1G3OpenMXAOGuideRequest *r)
{
    const OMXInputOpenMX *m;
    const OMXBasis *basis;
    size_t n_ao,n_guide,n_elements,atom,pos,col=0;
    size_t *scratch_indices=NULL;
    double complex *scratch=NULL;
    OMXStatus st;
    if(!r || !r->input || !r->crystal || !r->basis ||
       !r->source_guide || !r->selected_ao)
        return OMX_E_NULL;
    m=r->input;basis=r->basis;
    /* The T2G experimental adapter is explicitly not an AO selection. */
    if(r->experimental_t2g_enabled!=0 &&
       r->experimental_t2g_enabled!=1)return OMX_E_RANGE;
    if(r->experimental_t2g_enabled || !m->cwf_calc ||
       m->cwf_guide_mode!=2 || !m->has_cwf_guiding_aos ||
       !m->n_declared_guide)
        return OMX_E_UNSUPPORTED;
    n_ao=m->n_ao;n_guide=m->n_declared_guide;
    if(!n_ao || !m->n_atom || !m->n_species || !m->species ||
       !m->atoms || !m->ao_offsets ||
       m->n_atom!=basis->n_atom || m->n_atom!=r->crystal->n_atom ||
       m->n_species!=r->crystal->n_species ||
       n_ao!=basis->n_ao || n_guide>n_ao ||
       r->n_guide!=n_guide)
        return OMX_E_RANGE;
    st=omx_validate_basis(r->crystal,basis);
    if(st!=OMX_OK)return st;
    st=omx_checked_multiply(n_ao,n_guide,&n_elements);
    if(st!=OMX_OK)return st;
    if(n_elements>SIZE_MAX/sizeof(*scratch) ||
       n_guide>SIZE_MAX/sizeof(*scratch_indices))
        return OMX_E_OVERFLOW;
    if(r->source_guide_capacity<n_elements ||
       r->selected_ao_capacity<n_guide)
        return OMX_E_CAPACITY;
    scratch_indices=(size_t *)malloc(n_guide*sizeof(*scratch_indices));
    scratch=(double complex *)calloc(n_elements,sizeof(*scratch));
    if(!scratch_indices || !scratch) {
        st=OMX_E_MEMORY;goto done;
    }
    pos=0;
    for(atom=0;atom<m->n_atom;++atom) {
        size_t species=m->atoms[atom].species_index;
        const OMXInputSpecies *sp;
        size_t expected_atom_guides=0,first_col=col;
        int l;
        if(species>=m->n_species ||
           r->crystal->atom_species[atom]!=species ||
           m->ao_offsets[atom]!=pos ||
           basis->atom_ao_offsets[atom]!=pos) {
            st=OMX_E_RANGE;goto done;
        }
        for(size_t j=0;j<3;++j)
            if(!isfinite(m->atoms[atom].fractional[j]) ||
               fabs(m->atoms[atom].fractional[j]-
                    r->crystal->atom_frac[atom][j])>1e-9) {
                st=OMX_E_GEOMETRY;goto done;
            }
        sp=&m->species[species];
        if(!sp->shells || !sp->n_shells ||
           !sp->cwf_ao_radial_mask) {
            st=OMX_E_UNSUPPORTED;goto done;
        }
        for(l=0;l<=3;++l) {
            size_t s,found=SIZE_MAX,mask_begin=0,radial,component;
            for(s=0;s<sp->n_shells;++s) {
                int shell_l=sp->shells[s].angular_l;
                if(shell_l<0 || shell_l>3 ||
                   !sp->shells[s].n_radial) {
                    st=OMX_E_UNSUPPORTED;goto done;
                }
                if(shell_l==l) {
                    if(found!=SIZE_MAX) {st=OMX_E_DUPLICATE;goto done;}
                    found=s;
                }
            }
            if(found==SIZE_MAX)continue;
            for(s=0;s<found;++s)
                if(mask_begin>SIZE_MAX-sp->shells[s].n_radial) {
                    st=OMX_E_OVERFLOW;goto done;
                } else mask_begin+=sp->shells[s].n_radial;
            for(radial=0;radial<sp->shells[found].n_radial;++radial) {
                unsigned char chosen=sp->cwf_ao_radial_mask[
                                      mask_begin+radial];
                if(chosen>1) {st=OMX_E_RANGE;goto done;}
                for(component=0;component<2u*(size_t)l+1u;
                    ++component) {
                    const OMXOrbital *o;
                    if(pos>=n_ao ||
                       pos>=m->ao_offsets[atom+1] ||
                       pos>=basis->atom_ao_offsets[atom+1]) {
                        st=OMX_E_RANGE;goto done;
                    }
                    o=&basis->orbitals[pos];
                    if(o->atom_index!=atom ||
                       o->species_index!=species ||
                       o->l!=l ||
                       o->m!=(int)component-l ||
                       o->radial_index!=radial) {
                        st=OMX_E_GEOMETRY;goto done;
                    }
                    if(chosen) {
                        if(col>=n_guide) {
                            st=OMX_E_RANGE;goto done;
                        }
                        scratch[pos*n_guide+col]=1.0;
                        scratch_indices[col++]=pos;
                    }
                    ++pos;
                }
            }
        }
        expected_atom_guides=col-first_col;
        if(expected_atom_guides!=sp->n_cwf_guides_per_atom ||
           pos!=m->ao_offsets[atom+1] ||
           pos!=basis->atom_ao_offsets[atom+1] ||
           pos-m->ao_offsets[atom]!=sp->n_ao) {
            st=OMX_E_RANGE;goto done;
        }
    }
    if(col!=n_guide || pos!=n_ao) {
        st=OMX_E_RANGE;goto done;
    }
    /* A genuine one-hot guide is constructed only after full provenance
     * and native ordering have been validated; never expose partial data. */
    memcpy(r->source_guide,scratch,n_elements*sizeof(*scratch));
    memcpy(r->selected_ao,scratch_indices,n_guide*sizeof(*scratch_indices));
    st=OMX_OK;
done:
    free(scratch_indices);
    free(scratch);
    return st;
}
