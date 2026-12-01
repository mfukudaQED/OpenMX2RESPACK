/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_spglib_cwf.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int physical_operation(const OMXKSymmetry *a,
                              const OMXKSymmetry *b,double tol)
{
    size_t x,y;
    for(x=0;x<3;++x) {
        if(!isfinite(a->fractional_translation[x]) ||
           !isfinite(b->fractional_translation[x]) ||
           fabs(a->fractional_translation[x]-
                b->fractional_translation[x])>tol)
            return 0;
        for(y=0;y<3;++y)
            if(a->reciprocal_rotation[x][y] !=
               b->reciprocal_rotation[x][y])return 0;
    }
    return 1;
}

OMXStatus omx_p1g3_spglib_cwf_site_witness(
    const OMXP1G3SpglibCWFContext *c,
    OMXP1G3SpglibSiteWitness *witness)
{
    const OMXKMapEntry *entry;
    const OMXKSymmetry *op;
    const OMXSpglibResult *sym;
    size_t i,j,k,idx=SIZE_MAX,matches=0,n;
    unsigned char *seen=NULL;
    OMXStatus st;
    if(!c || !witness || !c->symmetry ||
       !c->mapping || !c->crystal)return OMX_E_NULL;
    sym=c->symmetry;
    n=c->crystal->n_atom;
    if(!isfinite(c->tolerance) || c->tolerance<=0.0 ||
       c->tolerance>1e-6 || !n || !sym->operations ||
       !sym->direct || !sym->atom_map || !sym->n_operations ||
       sym->n_atom!=n || sym->n_operations>SIZE_MAX/n ||
       !c->mapping->operations || !c->mapping->entries ||
       !c->mapping->points.full || !c->mapping->points.irreducible ||
       !c->mapping->points.full_to_irr ||
       !c->mapping->points.n_irr ||
       !c->mapping->n_operations ||
       !c->mapping->points.n_full ||
       c->mapping->points.irr_capacity <
           c->mapping->points.n_irr ||
       c->mapping->points.full_capacity <
           c->mapping->points.n_full ||
       c->mapping->points.map_capacity <
           c->mapping->points.n_full ||
       c->full_index>=c->mapping->points.n_full)
        return OMX_E_RANGE;
    entry=&c->mapping->entries[c->full_index];
    if(entry->full_index!=c->full_index ||
       entry->symmetry_index>=c->mapping->n_operations ||
       entry->source_irr_index>=c->mapping->points.n_irr ||
       c->mapping->points.full_to_irr[c->full_index]!=
            entry->source_irr_index)
        return OMX_E_RANGE;
    op=&c->mapping->operations[entry->symmetry_index];
    st=omx_kmap_validate_symmetry(op);
    if(st!=OMX_OK)return st;
    for(i=0;i<3;++i) {
        long double projected=0.0L;
        const double target=c->mapping->points.full[
            c->full_index].fractional[i];
        if(!isfinite(target) || fabs(target)>1.0)
            return OMX_E_NONFINITE;
        for(j=0;j<3;++j) {
            const double source=c->mapping->points.irreducible[
                entry->source_irr_index].fractional[j];
            if(!isfinite(source) || fabs(source)>1.0)
                return OMX_E_NONFINITE;
            projected+=(long double)op->reciprocal_rotation[i][j]*
                       (long double)source;
        }
        projected=(op->time_reversal ? -projected:projected)-
                  (long double)entry->bz_shift[i];
        if(!isfinite(projected) ||
           fabsl(projected-(long double)target)>c->tolerance)
            return OMX_E_GEOMETRY;
    }
    for(i=0;i<sym->n_operations;++i)
        if(physical_operation(op,&sym->operations[i],c->tolerance) &&
           sym->operations[i].time_reversal==0) {
            idx=i;++matches;
        }
    if(matches!=1)return OMX_E_GEOMETRY;
    st=omx_kmap_validate_crystal_operation(
        c->crystal,op,(const int32_t (*)[3])sym->direct[idx],
        c->tolerance);
    if(st!=OMX_OK)return st;
    seen=(unsigned char *)calloc(n,1);
    if(!seen)return OMX_E_MEMORY;
    for(i=0;i<n;++i) {
        size_t dst=sym->atom_map[idx*n+i];
        if(dst>=n || seen[dst] ||
           c->crystal->atom_species[i]!=c->crystal->atom_species[dst]) {
            st=OMX_E_GEOMETRY;goto done;
        }
        seen[dst]=1;
        for(j=0;j<3;++j) {
            long double delta=(long double)op->fractional_translation[j]-
                   (long double)c->crystal->atom_frac[dst][j];
            for(k=0;k<3;++k)
                delta+=(long double)sym->direct[idx][j][k]*
                    (long double)c->crystal->atom_frac[i][k];
            if(!isfinite(delta) ||
               fabsl(delta-nearbyintl(delta))>c->tolerance) {
                st=OMX_E_GEOMETRY;goto done;
            }
        }
    }
    {
        OMXP1G3SpglibSiteWitness local={0};
        local.operation=op;
        local.direct=(const int32_t (*)[3])sym->direct[idx];
        local.atom_map=&sym->atom_map[idx*n];
        local.map_entry=entry;
        local.source_k=c->mapping->points.irreducible[
            entry->source_irr_index].fractional;
        local.target_k=c->mapping->points.full[c->full_index].fractional;
        local.antiunitary=op->time_reversal;
        *witness=local;
    }
    st=OMX_OK;
done:
    free(seen);
    return st;
}

OMXStatus omx_p1g3_spglib_derive_guide_u_observed(
    const OMXP1G3SpglibGuideRequest *r,
    OMXP1G3GuideFailureObserver observer,void *context)
{
    OMXP1G3SpglibSiteWitness w={0};
    OMXP1G3AngularRepresentation rep[4]={{0}};
    double complex harmonics[4][49]={{0}};
    OMXP1G3AOActionRequest action={0};
    double complex **blocks=NULL,*scratch_ao=NULL,*scratch_u=NULL;
    const double complex **block_views=NULL;
    size_t *capacities=NULL;
    size_t natom,n_ao,n_ao2,n_cwf2,i,l;
    OMXStatus st;
    if(!r || !r->basis || !r->scf || !r->guide_source ||
       !r->guide_target || !r->metric_source || !r->metric_target ||
       !r->ao_action || !r->guide_u)return OMX_E_NULL;
    st=omx_p1g3_spglib_cwf_site_witness(&r->context,&w);
    if(st!=OMX_OK)return st;
    natom=r->context.crystal->n_atom;
    n_ao=r->basis->n_ao;
    if(r->scf->spin!=0)return OMX_E_UNSUPPORTED;
    if(!n_ao || !r->n_cwf || r->n_cwf>n_ao ||
       r->scf->n_atom!=natom || r->scf->n_ao!=n_ao ||
       r->basis->n_atom!=natom ||
       !r->basis->atom_ao_offsets || !r->basis->orbitals ||
       n_ao>SIZE_MAX/n_ao || r->n_cwf>SIZE_MAX/r->n_cwf ||
       natom>SIZE_MAX/sizeof(*blocks) ||
       !r->scf->positions_bohr)
        return OMX_E_RANGE;
    n_ao2=n_ao*n_ao;n_cwf2=r->n_cwf*r->n_cwf;
    if(r->ao_action_capacity<n_ao2 ||
       r->guide_u_capacity<n_cwf2 ||
       n_ao2>SIZE_MAX/sizeof(*scratch_ao) ||
       n_cwf2>SIZE_MAX/sizeof(*scratch_u))
        return OMX_E_CAPACITY;
    st=omx_validate_basis(r->context.crystal,r->basis);
    if(st!=OMX_OK)return st;
    for(i=0;i<3;++i)
        for(l=0;l<3;++l)
            if(fabs(r->context.crystal->direct_bohr[i][l]-
                    r->scf->direct_bohr[i][l])>
               r->context.tolerance*
               (1.0+fabs(r->scf->direct_bohr[i][l])))
                return OMX_E_GEOMETRY;
    for(l=0;l<4;++l) {
        st=omx_p1g3_real_angular_rotation(
            r->scf,w.direct,(int)l,r->context.tolerance,
            harmonics[l],49);
        if(st!=OMX_OK)return st;
        rep[l].l=(int)l;
        rep[l].source_to_target_m=harmonics[l];
        rep[l].capacity=(2*l+1)*(2*l+1);
    }
    for(i=0;i<n_ao;++i)
        if(r->basis->orbitals[i].l<0 ||
           r->basis->orbitals[i].l>3)return OMX_E_UNSUPPORTED;
    blocks=(double complex **)calloc(natom,sizeof(*blocks));
    block_views=(const double complex **)calloc(
        natom,sizeof(*block_views));
    capacities=(size_t *)calloc(natom,sizeof(*capacities));
    scratch_ao=(double complex *)calloc(n_ao2,sizeof(*scratch_ao));
    scratch_u=(double complex *)calloc(n_cwf2,sizeof(*scratch_u));
    if(!blocks || !block_views || !capacities ||
       !scratch_ao || !scratch_u) {
        st=OMX_E_MEMORY;goto done;
    }
    for(i=0;i<natom;++i) {
        size_t span=r->basis->atom_ao_offsets[i+1]-
                    r->basis->atom_ao_offsets[i];
        if(!span || span>SIZE_MAX/span ||
           span*span>SIZE_MAX/sizeof(*blocks[i])) {
            st=OMX_E_OVERFLOW;goto done;
        }
        capacities[i]=span*span;
        blocks[i]=(double complex *)calloc(
            capacities[i],sizeof(*blocks[i]));
        if(!blocks[i]) {st=OMX_E_MEMORY;goto done;}
        block_views[i]=blocks[i];
    }
    st=omx_p1g3_build_local_angular_blocks(
        r->context.crystal,r->basis,rep,4,
        blocks,capacities,natom,r->context.tolerance);
    if(st!=OMX_OK)goto done;
    action.crystal=r->context.crystal;
    action.operation=w.operation;
    action.direct_rotation=w.direct;
    action.atom_ao_offsets=r->basis->atom_ao_offsets;
    action.offset_capacity=r->basis->offset_capacity;
    action.n_ao=n_ao;
    action.local_orbital_blocks=block_views;
    action.local_block_count=natom;
    action.local_block_capacities=capacities;
    action.block_capacity_count=natom;
    action.target_k_frac=w.target_k;
    action.tolerance=r->context.tolerance;
    action.ao_action=scratch_ao;
    action.action_capacity=n_ao2;
    st=omx_p1g3_build_site_ao_action(&action);
    if(st!=OMX_OK)goto done;
    st=omx_p1g3_derive_guide_unitary_observed(
        n_ao,r->n_cwf,scratch_ao,r->guide_source,r->guide_target,
        r->metric_source,r->metric_target,w.antiunitary,
        r->context.tolerance,scratch_u,n_cwf2,observer,context);
    if(st==OMX_OK) {
        memcpy(r->ao_action,scratch_ao,n_ao2*sizeof(*scratch_ao));
        memcpy(r->guide_u,scratch_u,n_cwf2*sizeof(*scratch_u));
    }
done:
    if(blocks)
        for(i=0;i<natom;++i)free(blocks[i]);
    free(blocks);
    free(block_views);
    free(capacities);
    free(scratch_ao);
    free(scratch_u);
    return st;
}

OMXStatus omx_p1g3_spglib_derive_guide_u(
    const OMXP1G3SpglibGuideRequest *r)
{
    return omx_p1g3_spglib_derive_guide_u_observed(r,NULL,NULL);
}

OMXStatus omx_p1g3_spglib_derive_center_u(
    const OMXP1G3SpglibCenterRequest *r)
{
    OMXP1G3SpglibSiteWitness w={0};
    OMXStatus st;
    if(!r || !r->source_centers || !r->target_centers ||
       !r->orbital_unitary || !r->center_u)
        return OMX_E_NULL;
    st=omx_p1g3_spglib_cwf_site_witness(&r->context,&w);
    if(st!=OMX_OK)return st;
    return omx_p1g3_build_center_mixing(
        w.operation,w.direct,w.map_entry->bz_shift,
        w.source_k,w.target_k,r->source_centers,r->target_centers,
        r->n_cwf,r->orbital_unitary,r->context.tolerance,
        r->center_u,r->center_u_capacity);
}

OMXStatus omx_p1g3_spglib_compare_center_u(
    const OMXP1G3SpglibCenterRequest *r,const double complex *physical_u,
    size_t capacity,double *max_difference)
{
    OMXP1G3SpglibCenterRequest req;
    double complex *center;
    double maxerr=0;
    size_t n;
    OMXStatus st;
    if(!r || !physical_u || !max_difference)return OMX_E_NULL;
    if(!r->n_cwf || r->n_cwf>SIZE_MAX/r->n_cwf)return OMX_E_RANGE;
    n=r->n_cwf*r->n_cwf;
    if(capacity<n)return OMX_E_CAPACITY;
    if(n>SIZE_MAX/sizeof(*center))return OMX_E_OVERFLOW;
    center=calloc(n,sizeof(*center));
    if(!center)return OMX_E_MEMORY;
    req=*r;
    req.center_u=center;
    req.center_u_capacity=n;
    st=omx_p1g3_spglib_derive_center_u(&req);
    if(st!=OMX_OK)goto done;
    for(size_t i=0;i<n;++i){
        double d=cabs(physical_u[i]-center[i]);
        if(!isfinite(d)){st=OMX_E_NONFINITE;goto done;}
        if(d>maxerr)maxerr=d;
    }
    if(maxerr>r->context.tolerance){st=OMX_E_GEOMETRY;goto done;}
    *max_difference=maxerr;
done:
    free(center);
    return st;
}
