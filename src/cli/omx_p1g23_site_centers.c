/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_site_centers.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_center_receipt.inc"
#endif

static int inversion_at(const OMXSpglibResult *sp,size_t atom)
{
    size_t g,i,j;
    for(g=0;g<sp->n_operations;++g){
        if(sp->atom_map[g*sp->n_atom+atom]!=atom)continue;
        for(i=0;i<3;++i)for(j=0;j<3;++j)
            if(sp->direct[g][i][j]!=(i==j?-1:0))goto next;
        return 1;
next:   ;
    }
    return 0;
}
static OMXStatus read_centers(
    const OMXP1G23FreshRunManifest *m,const OMXInputSCFOUT *scf,
    const OMXBasis *basis,const OMXSpglibResult *sp,
    const OMXInputComplex *guides,size_t guide_capacity,size_t nc,
    double (*out)[3],size_t out_capacity,int *needs_proof)
{
    size_t a,b,i,j,n,atom,col,found,parity;
#ifndef OMX_PRODUCTION_BUILD
    size_t *expected_atoms=NULL;
#endif
    size_t *counts=NULL;
    double (*centers)[3]=NULL;
    double v[3];
    OMXStatus st=OMX_E_GEOMETRY;
    int pending=0;
#ifdef OMX_PRODUCTION_BUILD
    const int production=1;
#else
    const int production=0;
#endif
    if(!m || !scf || !basis || !sp || !guides || !out || (!production && !m->centers.path) ||
       !scf->positions_bohr || !basis->orbitals || !sp->direct || !sp->atom_map)
        return OMX_E_NULL;
    n=basis->n_ao;
    if(!n || !nc || !scf->n_atom || scf->n_ao!=n ||
       basis->n_atom!=scf->n_atom || sp->n_atom!=scf->n_atom ||
       basis->orbital_capacity<n || nc>n || n>SIZE_MAX/nc ||
       guide_capacity<n*nc || out_capacity<nc ||
       !sp->n_operations || sp->n_operations>SIZE_MAX/sp->n_atom ||
       scf->n_atom>SIZE_MAX/sizeof(*counts) || nc>SIZE_MAX/sizeof(*centers))
        return OMX_E_RANGE;
    counts=calloc(scf->n_atom,sizeof(*counts));centers=calloc(nc,sizeof(*centers));
    if(!counts || !centers){st=OMX_E_MEMORY;goto done;}
#ifndef OMX_PRODUCTION_BUILD
    expected_atoms=calloc(nc,sizeof(*expected_atoms));
    if(!expected_atoms){st=OMX_E_MEMORY;goto done;}
    st=read_site_receipt(m,nc,scf->n_atom,expected_atoms,centers);
    if(st!=OMX_OK)goto done;
    st=OMX_E_GEOMETRY;
#endif
    for(col=0;col<nc;++col){
        atom=SIZE_MAX;
#ifndef OMX_PRODUCTION_BUILD
        atom=expected_atoms[col];
        memcpy(v,centers[col],sizeof(v));
#endif
        found=0;parity=2;
        for(i=0;i<n;++i){
            OMXInputComplex c=guides[i*nc+col];
            const OMXOrbital *orb=&basis->orbitals[i];
            if(!isfinite(c.real) || !isfinite(c.imag))goto done;
            if(c.real==0 && c.imag==0)continue;
            if(production && atom==SIZE_MAX)atom=orb->atom_index;
            if(orb->atom_index!=atom || atom>=scf->n_atom || orb->l<0)goto done;
            if(!found)parity=(size_t)(orb->l%2);
            else if(parity!=(size_t)(orb->l%2))goto done;
            ++found;
        }
        if(!found)goto done;
        if(!inversion_at(sp,atom)){
            if(!needs_proof || found!=1)goto done;
            pending=1;
        }
        if(production)memcpy(v,scf->positions_bohr[atom],sizeof(v));
        ++counts[atom];
        for(j=0;j<3;++j){
            if(!isfinite(v[j]) || !isfinite(scf->positions_bohr[atom][j]) ||
               fabs(v[j]-scf->positions_bohr[atom][j])>1e-9)goto done;
            centers[col][j]=v[j];
        }
    }
    for(i=0;i<sp->n_operations;++i)for(a=0;a<sp->n_atom;++a){
        b=sp->atom_map[i*sp->n_atom+a];
        if(b>=sp->n_atom || counts[a]!=counts[b])goto done;
    }
    st=OMX_OK;
done:
#ifndef OMX_PRODUCTION_BUILD
    free(expected_atoms);
    if(st==OMX_OK)st=omx_p1g23_fresh_file_ref_verify(&m->centers);
#endif
    if(st==OMX_OK){memcpy(out,centers,nc*sizeof(*out));if(needs_proof)*needs_proof=pending;}
    free(counts);free(centers);
    return st;
}

OMXStatus omx_p1g23_read_site_centers(
    const OMXP1G23FreshRunManifest *m,const OMXInputSCFOUT *scf,
    const OMXBasis *basis,const OMXSpglibResult *sp,
    const OMXInputComplex *guides,size_t cap,size_t nc,
    double (*out)[3],size_t out_capacity)
{
    return read_centers(m,scf,basis,sp,guides,cap,nc,out,out_capacity,NULL);
}

OMXStatus omx_p1g23_read_site_centers_candidate(
    const OMXP1G23FreshRunManifest *m,const OMXInputSCFOUT *scf,
    const OMXBasis *basis,const OMXSpglibResult *sp,
    const OMXInputComplex *guides,size_t cap,size_t nc,
    double (*out)[3],size_t out_capacity,int *needs_proof)
{
    if(!needs_proof)return OMX_E_NULL;
    return read_centers(m,scf,basis,sp,guides,cap,nc,out,out_capacity,needs_proof);
}
