/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_spglib_kmap.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Compare only physical fractional-space operations, not spglib's index. */
static int compare_operations(const void *pa,const void *pb)
{
    const OMXKSymmetry *a=(const OMXKSymmetry *)pa;
    const OMXKSymmetry *b=(const OMXKSymmetry *)pb;
    size_t i,j;
    for(i=0;i<3;++i)
        for(j=0;j<3;++j) {
            int x=a->reciprocal_rotation[i][j];
            int y=b->reciprocal_rotation[i][j];
            if(x<y)return -1;
            if(x>y)return 1;
        }
    for(i=0;i<3;++i) {
        double x=a->fractional_translation[i];
        double y=b->fractional_translation[i];
        if(x<y)return -1;
        if(x>y)return 1;
    }
    return a->time_reversal-b->time_reversal;
}

static int equivalent_op(const OMXKSymmetry *a,const OMXKSymmetry *b,
                         double tolerance)
{
    size_t i,j;
    if(a->time_reversal!=b->time_reversal)return 0;
    for(i=0;i<3;++i) {
        double dt=a->fractional_translation[i]-
                  b->fractional_translation[i];
        /* Integer translation changes the Bloch phase: pinned U may not be reused. */
        if(!isfinite(dt) || fabs(dt)>tolerance)return 0;
        for(j=0;j<3;++j)
            if(a->reciprocal_rotation[i][j]!=
               b->reciprocal_rotation[i][j])return 0;
    }
    return 1;
}

static OMXStatus prepare_ops(const OMXSpglibResult *src,
                             int with_tr,double tolerance,
                             OMXSpglibKMap *out)
{
    size_t i,j;
    size_t multiplier=with_tr?2:1;
    if(!src || !src->operations || !src->direct || !src->atom_map ||
       !src->n_atom || !src->n_operations ||
       src->n_operations>SIZE_MAX/multiplier ||
       src->n_operations*multiplier>SIZE_MAX/sizeof(*out->operations))
        return OMX_E_RANGE;
    out->n_operations=src->n_operations*multiplier;
    out->operations=(OMXKSymmetry *)calloc(
        out->n_operations,sizeof(*out->operations));
    if(!out->operations)return OMX_E_MEMORY;
    for(i=0;i<src->n_operations;++i) {
        OMXKSymmetry spatial=src->operations[i];
        OMXStatus st;
        if(spatial.time_reversal)return OMX_E_RANGE;
        for(j=0;j<3;++j) {
            double x=spatial.fractional_translation[j];
            if(!isfinite(x))return OMX_E_NONFINITE;
            x-=floor(x);
            if(x>1.0-tolerance)x=0.0;
            spatial.fractional_translation[j]=x;
        }
        st=omx_kmap_validate_symmetry(&spatial);
        if(st!=OMX_OK)return st;
        out->operations[multiplier*i]=spatial;
        if(with_tr) {
            spatial.time_reversal=1;
            out->operations[2*i+1]=spatial;
        }
    }
    qsort(out->operations,out->n_operations,
          sizeof(*out->operations),compare_operations);
    /* Operations may share R (centering), but not both R and tau/TR. */
    for(i=0;i<out->n_operations;++i)
        for(j=i+1;j<out->n_operations &&
              compare_operations(&out->operations[i],
                                 &out->operations[j])<=0;++j) {
            /* Once R differs no later operation can be equivalent. */
            size_t k,l;
            int same_rotation=1;
            for(k=0;k<3;++k)
                for(l=0;l<3;++l)
                    if(out->operations[i].reciprocal_rotation[k][l]!=
                       out->operations[j].reciprocal_rotation[k][l])
                        same_rotation=0;
            if(!same_rotation)break;
            if(equivalent_op(&out->operations[i],
                             &out->operations[j],tolerance))
                return OMX_E_DUPLICATE;
        }
    return OMX_OK;
}

void omx_p1g3_spglib_kmap_free(OMXSpglibKMap *out)
{
    if(!out)return;
    free(out->operations);
    free(out->entries);
    free(out->full_to_irr);
    *out=(OMXSpglibKMap){0};
}

void omx_p1g3_spglib_overlay_free(OMXP1G3SpglibSourceOverlay *out)
{
    if(!out)return;
    omx_p1g3_spglib_kmap_free(&out->mapping);
    out->view=(OMXP1G23FullKSource){0};
}

/*
 * Unique source orbit + canonical witness. Every source must own at least
 * one full-k point; no full point may be absent or belong to two sources.
 * The target list's original order is preserved exactly.
 */
OMXStatus omx_p1g3_spglib_build_kmap(
    const OMXSpglibResult *sym,
    const OMXKPoint *irr,size_t n_irr,
    const OMXKPoint *full,size_t n_full,
    int with_tr,double tolerance,OMXSpglibKMap *out)
{
    OMXSpglibKMap local={0};
    OMXStatus st=OMX_OK;
    size_t a,b,c,i,op_index;
    size_t *cover=NULL;
    if(!sym || !irr || !full || !out)return OMX_E_NULL;
    if(out->operations || out->entries || out->full_to_irr)
        return OMX_E_RANGE;
    if((with_tr!=0 && with_tr!=1) || n_irr==0 ||
       n_full<n_irr || n_full>SIZE_MAX/sizeof(*local.entries) ||
       n_full>SIZE_MAX/sizeof(*local.full_to_irr) ||
       n_irr>SIZE_MAX/sizeof(*cover) ||
       !isfinite(tolerance) || tolerance<=0.0 || tolerance>1e-6)
        return OMX_E_RANGE;
    st=prepare_ops(sym,with_tr,tolerance,&local);
    if(st!=OMX_OK)goto done;
    local.entries=(OMXKMapEntry *)calloc(n_full,sizeof(*local.entries));
    local.full_to_irr=(size_t *)malloc(n_full*sizeof(*local.full_to_irr));
    cover=(size_t *)calloc(n_irr,sizeof(*cover));
    if(!local.entries || !local.full_to_irr || !cover) {
        st=OMX_E_MEMORY;goto done;
    }
    for(i=0;i<n_full;++i)local.full_to_irr[i]=SIZE_MAX;
    for(a=0;a<n_irr;++a) {
        for(op_index=0;op_index<local.n_operations;++op_index) {
            const OMXKSymmetry *op=&local.operations[op_index];
            long double raw[3];
            int s=op->time_reversal?-1:1;
            for(b=0;b<3;++b) {
                raw[b]=0.0L;
                for(c=0;c<3;++c)
                    raw[b]+=(long double)op->reciprocal_rotation[b][c]*
                            (long double)irr[a].fractional[c];
                raw[b]*=(long double)s;
            }
            for(i=0;i<n_full;++i) {
                int64_t shift[3];
                for(b=0;b<3;++b) {
                    long double delta=raw[b]-
                               (long double)full[i].fractional[b];
                    long double nearest=nearbyintl(delta);
                    if(!isfinite(delta) ||
                       fabsl(delta-nearest)>(long double)tolerance ||
                       nearest>(long double)INT64_MAX/2 ||
                       nearest<(long double)INT64_MIN/2)break;
                    shift[b]=(int64_t)nearest;
                }
                if(b!=3)continue;
                if(local.full_to_irr[i]!=SIZE_MAX) {
                    if(local.full_to_irr[i]!=a) {
                        st=OMX_E_DUPLICATE;goto done;
                    }
                    /* First operation in sorted physical order wins. */
                    continue;
                }
                local.full_to_irr[i]=a;
                local.entries[i].full_index=i;
                local.entries[i].source_irr_index=a;
                local.entries[i].symmetry_index=op_index;
                for(b=0;b<3;++b)
                    local.entries[i].bz_shift[b]=shift[b];
                ++cover[a];
            }
        }
    }
    for(i=0;i<n_full;++i)
        if(local.full_to_irr[i]==SIZE_MAX) {
            st=OMX_E_GEOMETRY;goto done;
        }
    for(a=0;a<n_irr;++a)
        if(cover[a]==0) {
            st=OMX_E_GEOMETRY;goto done;
        }
    local.points=(OMXKPointSet){
        .n_irr=n_irr,.n_full=n_full,.irreducible=irr,
        .irr_capacity=n_irr,.full=full,.full_capacity=n_full,
        .full_to_irr=local.full_to_irr,.map_capacity=n_full
    };
    st=omx_kmap_validate_full(&local.points,local.operations,
                              local.n_operations,local.entries,n_full,
                              tolerance);
    if(st!=OMX_OK)goto done;
    *out=local;
    local=(OMXSpglibKMap){0};
done:
    free(cover);
    omx_p1g3_spglib_kmap_free(&local);
    return st;
}

OMXStatus omx_p1g3_spglib_rebind_fullk(
    const OMXSpglibResult *sym,
    const OMXP1G23FullKSource *original,
    int with_tr,double tolerance,
    OMXP1G3SpglibSourceOverlay *out)
{
    OMXP1G3SpglibSourceOverlay local={0};
    OMXStatus st;
    size_t *old_to_new=NULL;
    unsigned char *used=NULL;
    size_t i,j,n;
    if(!sym || !original || !out)return OMX_E_NULL;
    if(out->mapping.operations || out->mapping.entries ||
       out->mapping.full_to_irr || out->view.operations)
        return OMX_E_RANGE;
    if(!original->map || !original->operations ||
       !original->points.irreducible || !original->points.full ||
       !original->points.full_to_irr ||
       !original->unitaries_by_full_k)
        return OMX_E_NULL;
    st=omx_kmap_validate_full(&original->points,
            original->operations,original->n_operations,
            original->map,original->points.n_full,tolerance);
    if(st!=OMX_OK)return st;
    st=omx_p1g3_spglib_build_kmap(sym,
            original->points.irreducible,original->points.n_irr,
            original->points.full,original->points.n_full,
            with_tr,tolerance,&local.mapping);
    if(st!=OMX_OK)goto done;
    n=local.mapping.n_operations;
    if(original->n_operations!=n) {
        st=OMX_E_GEOMETRY;goto done;
    }
    old_to_new=(size_t *)calloc(n,sizeof(*old_to_new));
    used=(unsigned char *)calloc(n,1);
    if(!old_to_new || !used) {st=OMX_E_MEMORY;goto done;}
    /* Full physical symmetry-set equality, not just coverage of k. */
    for(i=0;i<n;++i) {
        size_t found=SIZE_MAX;
        for(j=0;j<n;++j)
            if(equivalent_op(&original->operations[i],
                             &local.mapping.operations[j],tolerance)) {
                if(found!=SIZE_MAX) {
                    st=OMX_E_DUPLICATE;goto done;
                }
                found=j;
            }
        if(found==SIZE_MAX || used[found]) {
            st=OMX_E_GEOMETRY;goto done;
        }
        used[found]=1;
        old_to_new[i]=found;
    }
    for(i=0;i<original->points.n_full;++i) {
        const OMXKMapEntry *p=&original->map[i];
        OMXKMapEntry *next=&local.mapping.entries[i];
        if(p->symmetry_index>=n ||
           p->source_irr_index!=local.mapping.full_to_irr[i]) {
            st=OMX_E_GEOMETRY;goto done;
        }
        *next=*p;
        next->symmetry_index=old_to_new[p->symmetry_index];
    }
    st=omx_kmap_validate_full(&local.mapping.points,
            local.mapping.operations,n,local.mapping.entries,
            local.mapping.points.n_full,tolerance);
    if(st!=OMX_OK)goto done;
    local.view=*original;
    local.view.points=local.mapping.points;
    local.view.operations=local.mapping.operations;
    local.view.n_operations=local.mapping.n_operations;
    local.view.map=local.mapping.entries;
    *out=local;
    local=(OMXP1G3SpglibSourceOverlay){0};
done:
    free(old_to_new);
    free(used);
    omx_p1g3_spglib_overlay_free(&local);
    return st;
}
