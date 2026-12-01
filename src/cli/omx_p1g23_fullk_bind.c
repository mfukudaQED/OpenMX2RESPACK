/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_fullk_bind.h"

#include <stdint.h>

OMXStatus omx_p1g23_bind_fullk_serial(
    const OMXP1G23SerialRequest *s,
    const OMXP1G23FullKSource *k,
    const OMXP1G23GBundle *g,
    size_t n_native,
    OMXP1G23SerialRequest *out)
{
    OMXP1G23SerialRequest local;
    size_t i;
    if(!s || !k || !g || !out)return OMX_E_NULL;
    if(out==s || !k->points.n_irr || !k->points.n_full ||
       !k->operations || !k->map || !k->unitaries_by_full_k ||
       !k->openmx_native_by_irr || !k->n_cwf ||
       !g->irr_g || !g->full_g || !n_native ||
       g->n_irr!=k->points.n_irr ||
       g->n_full!=k->points.n_full ||
       s->n_cwf!=k->n_cwf ||
       s->source_view_count!=k->points.n_irr ||
       s->source_request_count!=k->points.n_irr ||
       s->source_window_count!=k->points.n_irr ||
       !s->source_views || !s->source_requests ||
       !s->source_windows)
        return OMX_E_RANGE;
    for(i=0;i<k->points.n_irr;++i) {
        const OMXP1G2GStreamRequest *native=s->source_requests[i].source;
        if(!native || !g->irr_g[i].g ||
           k->openmx_native_by_irr[i]>=n_native ||
           s->source_views[i].source_k_index0!=
               k->openmx_native_by_irr[i] ||
           native->source_k_index0!=k->openmx_native_by_irr[i] ||
           native->source_n_irr!=n_native)
            return OMX_E_RANGE;
    }
    for(i=0;i<k->points.n_full;++i)
        if(!g->full_g[i].g || !k->unitaries_by_full_k[i])
            return OMX_E_NULL;
    local=*s;
    local.points=&k->points;
    local.operations=k->operations;
    local.n_operations=k->n_operations;
    local.map=k->map;
    local.map_capacity=k->points.n_full;
    local.irreducible_g=g->irr_g;
    local.irreducible_g_capacity=g->n_irr;
    local.full_g=g->full_g;
    local.full_g_capacity=g->n_full;
    local.unitaries_by_full_k=k->unitaries_by_full_k;
    local.unitary_count=k->points.n_full;
    local.source_index.native_by_respack_irr=k->openmx_native_by_irr;
    local.source_index.mapping_capacity=k->points.n_irr;
    local.source_index.n_openmx_native=n_native;
    *out=local;
    return OMX_OK;
}
