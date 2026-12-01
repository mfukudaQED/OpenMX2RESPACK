/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_fresh_geometry.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* RESPACK v2024.08.04 GW kcheck/kcheck_trs, as independently
 * transcribed in tests/optin/verify_p1g3_real_wan_records.py.
 * Preserve the official +1/2 boundary convention, including TR. */
static double fold(double x,int tr)
{
    if(tr) {
        if(x>=1.499999)x-=2.0;
        if(x>=0.499999)x-=1.0;
        if(x< -1.500001)x+=2.0;
        if(x< -0.500001)x+=1.0;
        return -x;
    }
    if(x>1.500001)x-=2.0;
    if(x>0.500001)x-=1.0;
    if(x<= -1.499999)x+=2.0;
    if(x<= -0.499999)x+=1.0;
    return x;
}

/* Reproduce the official chiqw grid-index contract on native folded k.
 * est_nkbi uses the smallest nonzero magnitude, and make_index_kpt uses
 * an odd/even offset. The complete index inventory must be bijective.
 * The existing GW/chiqw duplicate cutoff is 1e-4 in fractional k. */
static OMXStatus omx_p1g23_check_chiqw_mesh(const OMXKPoint *k,size_t n,
    const size_t mesh[3],size_t *seen,size_t cap)
{
    size_t product=1;
    double step[3]={1.,1.,1.};
    const double tol=1e-6;
    if(!k || !mesh || !seen)return OMX_E_NULL;
    if(!n || cap<n)return OMX_E_RANGE;
    for(size_t d=0;d<3;++d){
        if(!mesh[d] || mesh[d]>10000 || product>SIZE_MAX/mesh[d])
            return OMX_E_UNSUPPORTED;
        product*=mesh[d];
    }
    if(product!=n)return OMX_E_GEOMETRY;
    for(size_t i=0;i<n;++i){
        seen[i]=SIZE_MAX;
        for(size_t d=0;d<3;++d){
            double q=k[i].fractional[d];
            if(!isfinite(q)||q<-.5-tol||q>.5+tol)return OMX_E_GEOMETRY;
            if(fabs(q)>=1e-7 && fabs(q)<step[d])step[d]=fabs(q);
        }
    }
    for(size_t d=0;d<3;++d)
        if(round(1./step[d])!=(double)mesh[d])return OMX_E_GEOMETRY;
    for(size_t i=0;i<n;++i){
        size_t flat=0;
        for(size_t d=0;d<3;++d){
            double q=k[i].fractional[d],m=(double)mesh[d];
            double iq=round(q*m);
            double ix=iq+(double)(mesh[d]/2)+(double)(mesh[d]%2);
            if(fabs(q-iq/m)>tol || ix<1. || ix>m)
                return OMX_E_GEOMETRY;
            flat=flat*mesh[d]+(size_t)ix-1;
        }
        if(flat>=n || seen[flat]!=SIZE_MAX)return OMX_E_DUPLICATE;
        seen[flat]=i;
    }
    return OMX_OK;
}

void omx_p1g23_fresh_geometry_free(OMXP1G23FreshGeometry *o)
{
    if(!o)return;
    free(o->view.operations);
    free(o->view.map);
    free(o->view.openmx_native_by_irr);
    free(o->view.irr_points);
    free(o->view.full_points);
    free(o->view.full_to_irr);
    free(o->win_index_by_full);
    memset(o,0,sizeof(*o));
}

OMXStatus omx_p1g23_fresh_geometry_build(
    const OMXP1G23Native12SourceSelection *s,
    const double (*native_k_frac)[3],size_t native_k_capacity,
    const OMXInputCWF *c,
    const OMXSpglibResult *spatial,int tr,OMXP1G23FreshGeometry *out)
{
    const double tol=1e-6;
    OMXP1G23FreshGeometry x={0};
    OMXSpglibKMap cross={0};
    OMXP1G23FullKSource *v=&x.view;
    size_t ni,nf,no,i,j,k,d,a,used=0,grid=1;
    size_t *seen=NULL,*counts=NULL;
    OMXStatus st=OMX_E_GEOMETRY;
    if(!s || !c || !spatial || !out)return OMX_E_NULL;
    if(out->view.operations || out->win_index_by_full)return OMX_E_RANGE;
    ni=s->n_respack_irr; nf=c->n_k;
    if(!ni || ni>nf || !c->n_cwf || !c->has_mp_grid ||
       !c->k_frac || !native_k_frac || !s->native_by_respack_irr ||
       native_k_capacity<s->n_openmx_native ||
       !spatial->operations || !spatial->n_operations ||
       (tr!=0 && tr!=1) || spatial->n_operations>SIZE_MAX/(1u+(size_t)tr))
        return OMX_E_RANGE;
    for(d=0;d<3;++d) {
        if(!c->mp_grid[d] || grid>SIZE_MAX/c->mp_grid[d])return OMX_E_RANGE;
        grid*=c->mp_grid[d];
    }
    if(grid!=nf)return OMX_E_GEOMETRY;
    no=spatial->n_operations*(1u+(size_t)tr);
    if(nf>SIZE_MAX/sizeof(OMXKPoint) || nf>SIZE_MAX/sizeof(OMXKMapEntry) ||
       nf>SIZE_MAX/sizeof(size_t) || no>SIZE_MAX/sizeof(OMXKSymmetry))
        return OMX_E_OVERFLOW;
    v->operations=calloc(no,sizeof(*v->operations));
    v->map=calloc(nf,sizeof(*v->map));
    v->openmx_native_by_irr=calloc(ni,sizeof(size_t));
    v->irr_points=calloc(ni,sizeof(*v->irr_points));
    v->full_points=calloc(nf,sizeof(*v->full_points));
    v->full_to_irr=calloc(nf,sizeof(size_t));
    x.win_index_by_full=calloc(nf,sizeof(size_t));
    seen=malloc(nf*sizeof(size_t)); counts=calloc(ni,sizeof(size_t));
    if(!v->operations || !v->map || !v->openmx_native_by_irr ||
       !v->irr_points || !v->full_points || !v->full_to_irr ||
       !x.win_index_by_full || !seen || !counts) {
        st=OMX_E_MEMORY;goto done;
    }
    for(k=0;k<nf;++k)seen[k]=SIZE_MAX;
    for(j=0;j<no;++j) {
        OMXKSymmetry op=spatial->operations[j/(1u+(size_t)tr)];
        if(op.time_reversal || omx_kmap_validate_symmetry(&op)!=OMX_OK)goto done;
        op.time_reversal=(int)(j%(1u+(size_t)tr));
        v->operations[j]=op;
    }
    for(i=0;i<ni;++i) {
        size_t id=s->native_by_respack_irr[i];
        if(id>=s->n_openmx_native)goto done;
        v->openmx_native_by_irr[i]=id;
        for(d=0;d<3;++d) {
            double q=native_k_frac[id][d];
            if(!isfinite(q) || fabs(q)>1.0)goto done;
            v->irr_points[i].fractional[d]=q;
        }
        for(j=0;j<no;++j) {
            const OMXKSymmetry *op=&v->operations[j];
            double target[3],raw[3];
            int64_t shift[3];
            size_t found=SIZE_MAX;
            for(d=0;d<3;++d) {
                double z=0.0,delta;
                for(a=0;a<3;++a)
                    z+=op->reciprocal_rotation[d][a]*v->irr_points[i].fractional[a];
                target[d]=fold(z,op->time_reversal);
                raw[d]=op->time_reversal?-z:z;
                delta=raw[d]-target[d];
                if(!isfinite(target[d]) || fabs(target[d])>0.500001 ||
                   fabs(delta-nearbyint(delta))>tol)goto done;
                shift[d]=(int64_t)nearbyint(delta);
            }
            /* Match the source .win set modulo reciprocal lattice vectors. */
            for(k=0;k<nf;++k) {
                for(d=0;d<3;++d) {
                    double q=c->k_frac[k][d],delta=target[d]-q;
                    if(!isfinite(q) || fabs(q)>1.0 ||
                       fabs(delta-nearbyint(delta))>tol)break;
                }
                if(d==3) {
                    if(found!=SIZE_MAX){st=OMX_E_DUPLICATE;goto done;}
                    found=k;
                }
            }
            if(found==SIZE_MAX)goto done;
            if(seen[found]!=SIZE_MAX) {
                if(v->full_to_irr[seen[found]]!=i){st=OMX_E_DUPLICATE;goto done;}
                continue;
            }
            if(used>=nf)goto done;
            seen[found]=used; x.win_index_by_full[used]=found;
            v->full_to_irr[used]=i;
            v->map[used].full_index=used;
            v->map[used].source_irr_index=i;
            v->map[used].symmetry_index=j;
            for(d=0;d<3;++d) {
                v->full_points[used].fractional[d]=target[d];
                v->map[used].bz_shift[d]=shift[d];
            }
            v->full_points[used].weight=1.0/(double)nf;
            ++used; ++counts[i];
        }
    }
    if(used!=nf)goto done;
    /* chiqw uses est_nkbi and make_index_kpt, not an arbitrary weighted
     * quadrature. Validate the actual expanded native mesh before I/O. */
    {
        OMXStatus grid_status=omx_p1g23_check_chiqw_mesh(
            v->full_points,nf,c->mp_grid,seen,nf);
        if(grid_status!=OMX_OK){st=grid_status;goto done;}
    }
    for(i=0;i<ni;++i) {
        if(!counts[i])goto done;
        v->irr_points[i].weight=(double)counts[i]/(double)nf;
    }
    v->n_operations=no; v->n_cwf=c->n_cwf;
    v->points=(OMXKPointSet){
        .n_irr=ni,.n_full=nf,.irreducible=v->irr_points,.irr_capacity=ni,
        .full=v->full_points,.full_capacity=nf,.full_to_irr=v->full_to_irr,
        .map_capacity=nf};
    st=omx_kmap_validate_full(&v->points,v->operations,no,v->map,nf,tol);
    if(st!=OMX_OK)goto done;
    /* Reuse the existing independent geometry builder for orbit coverage.
     * Its sorted witness is NOT the native first-operation witness. */
    st=omx_p1g3_spglib_build_kmap(spatial,v->irr_points,ni,v->full_points,nf,tr,tol,&cross);
    if(st!=OMX_OK)goto done;
    for(k=0;k<nf;++k)if(cross.full_to_irr[k]!=v->full_to_irr[k]) {
        st=OMX_E_GEOMETRY;goto done;
    }
    *out=x;
    memset(&x,0,sizeof(x));
done:
    free(seen);free(counts);
    omx_p1g3_spglib_kmap_free(&cross);
    omx_p1g23_fresh_geometry_free(&x);
    return st;
}
