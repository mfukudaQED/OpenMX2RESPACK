/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_source_index.h"

#include <stdint.h>

OMXStatus omx_p1g23_source_index_validate(
    const OMXP1G23SourceIndexMap *mapping,
    const OMXP1G2SourceKView *views, size_t n_irr)
{
    size_t i,j,total;
    const size_t *ids;
    if(!mapping || !views) return OMX_E_NULL;
    if(n_irr==0) return OMX_E_RANGE;
    ids=mapping->native_by_respack_irr;
    if(!ids) {
        if(mapping->mapping_capacity!=0 ||
           mapping->n_openmx_native!=0)
            return OMX_E_RANGE;
        for(i=0;i<n_irr;++i)
            if(views[i].source_k_index0!=i) return OMX_E_RANGE;
        return OMX_OK;
    }
    total=mapping->n_openmx_native;
    if(total==0 || mapping->mapping_capacity<n_irr ||
       n_irr>total)
        return OMX_E_CAPACITY;
    for(i=0;i<n_irr;++i) {
        if(ids[i]>=total || views[i].source_k_index0!=ids[i])
            return OMX_E_RANGE;
        for(j=0;j<i;++j)
            if(ids[i]==ids[j]) return OMX_E_DUPLICATE;
    }
    return OMX_OK;
}
