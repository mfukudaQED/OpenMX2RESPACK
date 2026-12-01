/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g3_wan_full_stream.h"
#include "omx_respack_native_gate.h"

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <sys/types.h>

static OMXStatus stream_range(
    const OMXP1G3WANFullStream *r,size_t begin,size_t end,int header,int probe)
{
    OMXStatus status;
    size_t k, ng_max=0, count, max_elements, *expected_ng=NULL;
    double complex *scratch=NULL;
    if (!r || !r->points || !r->operations || !r->map ||
        !r->irreducible_g || !r->full_g ||
        !r->unitaries_by_full_k || !r->load_source ||
        !r->private_empty_scratch || !r->completed_records)
        return OMX_E_NULL;
    if(begin>end || end>r->points->n_full)return OMX_E_RANGE;
    if (r->n_cwf == 0 || r->n_cwf>(size_t)INT32_MAX/16u ||
        r->n_operations == 0)
        return OMX_E_RANGE;
    if (r->map_capacity < r->points->n_full ||
        r->irreducible_g_capacity < r->points->n_irr ||
        r->full_g_capacity < r->points->n_full ||
        r->unitary_count < r->points->n_full)
        return OMX_E_CAPACITY;

    status = omx_kmap_validate_full(
        r->points, r->operations, r->n_operations, r->map,
        r->map_capacity, 1.0e-9);
    if (status != OMX_OK)
        return status;
    if(!header && begin==end){
        if(fseeko(r->private_empty_scratch,0,SEEK_END)!=0 || ftello(r->private_empty_scratch)!=0)
            return OMX_E_RANGE;
        *r->completed_records=0;return OMX_OK;
    }
    if (end-begin > SIZE_MAX/sizeof(*expected_ng))
        return OMX_E_OVERFLOW;
    expected_ng = (size_t *)malloc((end-begin) * sizeof(*expected_ng));
    if (!expected_ng)
        return OMX_E_MEMORY;
    /* All metadata, available G permutations and unitary pointers first. */
    for (k=begin; k<end; ++k) {
        const OMXKMapEntry *entry = &r->map[k];
        const OMXGList *source_g =
            &r->irreducible_g[entry->source_irr_index];
        const OMXGList *full_g = &r->full_g[k];
        size_t n_g = source_g->n_g, *permutation=NULL;
        if (!r->unitaries_by_full_k[k] ||
            !n_g || n_g!=full_g->n_g ||
            n_g>(size_t)INT32_MAX/(16u*r->n_cwf) ||
            n_g>SIZE_MAX/sizeof(*permutation)) {
            status=OMX_E_RANGE;
            goto done;
        }
        permutation=(size_t *)malloc(n_g*sizeof(*permutation));
        if (!permutation) {
            status=OMX_E_MEMORY;
            goto done;
        }
        status=omx_kmap_build_g_permutation(
            &r->operations[entry->symmetry_index],
            entry->bz_shift,source_g,full_g,permutation,n_g);
        free(permutation);
        if (status != OMX_OK)
            goto done;
        expected_ng[k-begin]=n_g;
        if (n_g>ng_max) ng_max=n_g;
    }
    if (ng_max > SIZE_MAX/r->n_cwf) {
        status=OMX_E_OVERFLOW;
        goto done;
    }
    max_elements=ng_max*r->n_cwf;
    if (max_elements>SIZE_MAX/sizeof(*scratch)) {
        status=OMX_E_OVERFLOW;
        goto done;
    }
    scratch=(double complex *)malloc(max_elements*sizeof(*scratch));
    if (!scratch) {
        status=OMX_E_MEMORY;
        goto done;
    }
    /* Never overwrite or append to an existing/published native file. */
    if (fseeko(r->private_empty_scratch,(off_t)0,SEEK_END)!=0 ||
        ftello(r->private_empty_scratch)!=(off_t)0 ||
        fseeko(r->private_empty_scratch,(off_t)0,SEEK_SET)!=0) {
        status=OMX_E_RANGE;
        goto done;
    }
    if(header){
        status=omx_native_write_i32_record(
            r->private_empty_scratch,(int32_t)r->n_cwf);
        if(status!=OMX_OK)goto done;
    }
    for (k=begin; k<end; ++k) {
        const OMXKMapEntry *entry=&r->map[k];
        const OMXGList *source_g=
            &r->irreducible_g[entry->source_irr_index];
        const OMXGList *target_g=&r->full_g[k];
        const double complex *coefficient=NULL;
        size_t capacity=0;
        status=r->load_source(
            entry->source_irr_index, &coefficient, &capacity,
            r->source_context);
        if (status != OMX_OK)
            goto done;
        if (!coefficient || capacity<r->n_cwf*source_g->n_g) {
            status=OMX_E_CAPACITY;
            goto done;
        }
        status=omx_p1g3_expand_scalar_wan_k(
            &r->operations[entry->symmetry_index],entry->bz_shift,
            source_g,target_g,coefficient,r->n_cwf,
            r->unitaries_by_full_k[k],scratch,max_elements);
        if (status != OMX_OK)
            goto done;
        status=omx_respack_write_wan_k_record(
            r->private_empty_scratch,scratch,target_g->n_g,r->n_cwf);
        if (status != OMX_OK)
            goto done;
    }
    if (fflush(r->private_empty_scratch)!=0) {
        status=OMX_E_RANGE;
        goto done;
    }
    count=end-begin;
#ifndef OMX_PRODUCTION_BUILD
    if(probe){
        count=0;
        status=omx_respack_probe_wan_records(
            r->private_empty_scratch,expected_ng,end-begin,r->n_cwf,&count);
        if(status!=OMX_OK || count!=end-begin){
            if(status==OMX_OK)status=OMX_E_RANGE;
            goto done;
        }
    }
#else
    (void)probe;
#endif
    *r->completed_records=count;
done:
    free(expected_ng);
    free(scratch);
    return status;
}

#ifndef OMX_PRODUCTION_BUILD
OMXStatus omx_p1g3_stream_scalar_wan_full(const OMXP1G3WANFullStream *r)
{
    if(!r||!r->points)return OMX_E_NULL;
    return stream_range(r,0,r->points->n_full,1,1);
}
#endif

OMXStatus omx_p1g3_stream_scalar_wan_range(const OMXP1G3WANFullStream *r,
    size_t begin,size_t end)
{
    return stream_range(r,begin,end,0,0);
}
