/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_spglib.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>

static double wrap(double value)
{
    return value-floor(value);
}

OMXStatus omx_spglib_write_respack_symmetry(
    const OMXSpglibResult *r,FILE *f,
    int max_denom,double tolerance)
{
    size_t i,j,k;
    int denom=0,trial;
    if(!r || !f)return OMX_E_NULL;
    if(!r->operations || !r->direct ||
       !r->n_operations || r->n_operations>INT_MAX ||
       max_denom<=0 || max_denom>1000000 ||
       !isfinite(tolerance) || tolerance<=0 ||
       tolerance>1e-7)
        return OMX_E_RANGE;
    if(ftell(f)!=0 || ferror(f))return OMX_E_RANGE;
    /* A single rational denominator must represent every nonsymmorphic
     * fractional translation without silent rounding or truncation. */
    for(i=0;i<r->n_operations;++i) {
        const OMXKSymmetry *op=&r->operations[i];
        if(op->time_reversal!=0 ||
           omx_kmap_validate_symmetry(op)!=OMX_OK)
            return OMX_E_GEOMETRY;
        for(j=0;j<3;++j)
            if(!isfinite(op->fractional_translation[j]))
                return OMX_E_NONFINITE;
    }
    for(trial=1;trial<=max_denom;++trial) {
        int match=1;
        for(i=0;i<r->n_operations && match;++i)
            for(j=0;j<3;++j) {
                const double t=wrap(r->operations[i].
                                    fractional_translation[j]);
                if(fabs(t*trial-nearbyint(t*trial))>
                   tolerance*trial) {
                    match=0;break;
                }
            }
        if(match) {denom=trial;break;}
    }
    if(!denom)return OMX_E_UNSUPPORTED;
    if(fprintf(f,"%zu\n%d\n",r->n_operations,denom)<0)
        return OMX_E_RANGE;
    for(i=0;i<r->n_operations;++i) {
        const OMXKSymmetry *op=&r->operations[i];
        int64_t tau[3];
        for(j=0;j<3;++j) {
            double t=wrap(op->fractional_translation[j]);
            tau[j]=(int64_t)llround(t*(double)denom);
            if(tau[j]==denom)tau[j]=0;
        }
        for(j=0;j<3;++j)
            for(k=0;k<3;++k) {
                const int printed=fprintf(f,"%d%s",
                    op->reciprocal_rotation[k][j],
                    (j==2 && k==2)?"\n":" ");
                if(printed<0)return OMX_E_RANGE;
            }
        if(fprintf(f,"%lld %lld %lld\n",
            (long long)tau[0],(long long)tau[1],
            (long long)tau[2])<0)return OMX_E_RANGE;
    }
    if(fflush(f)!=0 || ferror(f))return OMX_E_RANGE;
    return OMX_OK;
}
