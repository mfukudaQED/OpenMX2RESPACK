/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_fullk_g.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static OMXStatus increment_count(const OMXGIndex *g,void *context)
{
    (void)g;
    (void)context;
    return OMX_OK;
}

void omx_p1g23_g_bundle_free(OMXP1G23GBundle *out)
{
    size_t i;
    if(!out)return;
    if(out->irr_values)
        for(i=0;i<out->n_irr;++i)free(out->irr_values[i]);
    if(out->full_values)
        for(i=0;i<out->n_full;++i)free(out->full_values[i]);
    free(out->irr_values);
    free(out->full_values);
    free(out->irr_g);
    free(out->full_g);
    *out=(OMXP1G23GBundle){0};
}

static OMXStatus one_point(const OMXInputSCFOUT *scf,
                           const OMXKPoint *point,double ecut,
                           size_t maximum,OMXGList *g,
                           OMXGIndex **data)
{
    OMXGCutoffRequest input={0};
    OMXStatus st;
    size_t count=0,got=0;
    size_t i;
    input.scf=scf;
    input.ecut_ry=ecut;
    for(i=0;i<3;++i)input.k_frac[i]=point->fractional[i];
    st=omx_g_cutoff_native_visit(&input,increment_count,NULL,&count);
    if(st!=OMX_OK)return st;
    if(!count || count>maximum || count>SIZE_MAX/sizeof(**data))
        return OMX_E_CAPACITY;
    *data=(OMXGIndex *)malloc(count*sizeof(**data));
    if(!*data)return OMX_E_MEMORY;
    input.g=*data;
    input.capacity=count;
    input.n_g=&got;
    st=omx_g_cutoff_native(&input);
    if(st!=OMX_OK)return st;
    if(got!=count)return OMX_E_GEOMETRY;
    *g=(OMXGList){*data,count,count};
    return OMX_OK;
}

OMXStatus omx_p1g23_build_g_bundle(
    const OMXP1G23GRequest *r,OMXP1G23GBundle *out)
{
    OMXP1G23GBundle result={0};
    const OMXP1G23FullKSource *source;
    OMXStatus st;
    size_t i,*permutation=NULL,max_g=0;
    if(!r || !out || !r->fullk || !r->scf)return OMX_E_NULL;
    if(out->irr_g || out->full_g || out->irr_values ||
       out->full_values)return OMX_E_RANGE;
    source=r->fullk;
    if(!isfinite(r->ecut_ry) || r->ecut_ry<=0 ||
       !r->max_g_per_k || (r->reverse_time_reversed_full_order!=0 &&
                            r->reverse_time_reversed_full_order!=1) ||
       !source->points.n_irr || !source->points.n_full ||
       !source->points.irreducible || !source->points.full ||
       !source->map || !source->operations ||
       source->points.n_irr>SIZE_MAX/sizeof(*result.irr_g) ||
       source->points.n_full>SIZE_MAX/sizeof(*result.full_g))
        return OMX_E_RANGE;
    st=omx_kmap_validate_full(&source->points,source->operations,
                              source->n_operations,source->map,
                              source->points.n_full,1e-9);
    if(st!=OMX_OK)return st;
    result.n_irr=source->points.n_irr;
    result.n_full=source->points.n_full;
    result.irr_g=(OMXGList *)calloc(result.n_irr,sizeof(*result.irr_g));
    result.full_g=(OMXGList *)calloc(result.n_full,sizeof(*result.full_g));
    result.irr_values=(OMXGIndex **)calloc(result.n_irr,
                                           sizeof(*result.irr_values));
    result.full_values=(OMXGIndex **)calloc(result.n_full,
                                            sizeof(*result.full_values));
    if(!result.irr_g || !result.full_g ||
       !result.irr_values || !result.full_values) {
        st=OMX_E_MEMORY;goto fail;
    }
    for(i=0;i<result.n_irr;++i) {
        st=one_point(r->scf,&source->points.irreducible[i],r->ecut_ry,
                     r->max_g_per_k,&result.irr_g[i],
                     &result.irr_values[i]);
        if(st!=OMX_OK)goto fail;
        if(result.total_irr_g>SIZE_MAX-result.irr_g[i].n_g) {
            st=OMX_E_OVERFLOW;goto fail;
        }
        result.total_irr_g+=result.irr_g[i].n_g;
        if(result.irr_g[i].n_g>max_g)max_g=result.irr_g[i].n_g;
    }
    for(i=0;i<result.n_full;++i) {
        const OMXKMapEntry *map=&source->map[i];
        OMXGList *target=&result.full_g[i];
        size_t j;
        st=one_point(r->scf,&source->points.full[i],r->ecut_ry,
                     r->max_g_per_k,target,&result.full_values[i]);
        if(st!=OMX_OK)goto fail;
        if(target->n_g!=result.irr_g[map->source_irr_index].n_g) {
            st=OMX_E_GEOMETRY;goto fail;
        }
        if(r->reverse_time_reversed_full_order &&
           source->operations[map->symmetry_index].time_reversal) {
            for(j=0;j<target->n_g/2;++j) {
                OMXGIndex tmp=result.full_values[i][j];
                result.full_values[i][j]=
                    result.full_values[i][target->n_g-1-j];
                result.full_values[i][target->n_g-1-j]=tmp;
            }
        }
        if(result.total_full_g>SIZE_MAX-target->n_g) {
            st=OMX_E_OVERFLOW;goto fail;
        }
        result.total_full_g+=target->n_g;
    }
    permutation=(size_t *)malloc(max_g*sizeof(*permutation));
    if(!permutation) {st=OMX_E_MEMORY;goto fail;}
    for(i=0;i<result.n_full;++i) {
        const OMXKMapEntry *map=&source->map[i];
        st=omx_kmap_build_g_permutation(
            &source->operations[map->symmetry_index],map->bz_shift,
            &result.irr_g[map->source_irr_index],&result.full_g[i],
            permutation,max_g);
        if(st!=OMX_OK)goto fail;
    }
    free(permutation);
    *out=result;
    return OMX_OK;
fail:
    free(permutation);
    omx_p1g23_g_bundle_free(&result);
    return st;
}
