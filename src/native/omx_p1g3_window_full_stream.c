/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g3_window_full_stream.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <sys/types.h>

/* Source CWF unitarity and full-k mixing use the existing C2 1e-8 Gate. */
static const double tolerance = 1.0e-8;

static int finite_number(double complex value)
{
    return isfinite(creal(value)) && isfinite(cimag(value));
}

static OMXStatus validate_columns(const double complex *values,
                                  size_t n_row, size_t n_col)
{
    size_t i, a, b;
    if (!values || !n_row || !n_col || n_col>n_row)
        return OMX_E_RANGE;
    for (i=0;i<n_row*n_col;++i)
        if (!finite_number(values[i]))
            return OMX_E_NONFINITE;
    for (a=0;a<n_col;++a) {
        for (b=0;b<n_col;++b) {
            double complex overlap=0.0;
            for (i=0;i<n_row;++i)
                overlap+=conj(values[i*n_col+a])*values[i*n_col+b];
            if (!finite_number(overlap) ||
                cabs(overlap-(a==b ? 1.0 : 0.0))>tolerance)
                return OMX_E_GEOMETRY;
        }
    }
    return OMX_OK;
}

static OMXStatus check_one(const OMXP1G3WindowFullStream *r, size_t full_k,
                           OMXP1G3SourceWindow *source)
{
    OMXStatus st;
    size_t irr=r->map[full_k].source_irr_index;
    const double complex *u=r->unitaries_by_full_k[full_k];
    if (!u) return OMX_E_NULL;
    *source=(OMXP1G3SourceWindow){0};
    st=r->load_source(irr,source,r->source_context);
    if (st!=OMX_OK) return st;
    if (!source->t_window_cwf || source->n_window<r->n_cwf ||
        source->n_excluded>=r->n_ks ||
        source->n_window>r->n_ks-source->n_excluded ||
        source->n_window>SIZE_MAX/r->n_cwf ||
        source->t_capacity<source->n_window*r->n_cwf)
        return OMX_E_CAPACITY;
    st=validate_columns(source->t_window_cwf,source->n_window,r->n_cwf);
    if (st!=OMX_OK) return st;
    return validate_columns(u,r->n_cwf,r->n_cwf);
}

static int empty_private(FILE *f)
{
    return f && fseeko(f,0,SEEK_END)==0 &&
           ftello(f)==(off_t)0 &&
           fseeko(f,0,SEEK_SET)==0;
}

static OMXStatus stream_range(
    const OMXP1G3WindowFullStream *r,size_t begin,size_t end,int header)
{
    OMXStatus st;
    size_t full_k, w, a, b;
    size_t max_window=0;
    double complex *row=NULL;
    if (!r || !r->points || !r->operations || !r->map ||
        !r->unitaries_by_full_k || !r->load_source ||
        !r->completed_full_k || !r->private_empty_umat ||
        !r->private_empty_nsnb || r->private_empty_umat==r->private_empty_nsnb)
        return OMX_E_NULL;
    if(begin>end || end>r->points->n_full)return OMX_E_RANGE;
    if (!r->n_ks || !r->n_cwf || r->n_cwf>r->n_ks ||
        r->n_cwf>SIZE_MAX/r->n_cwf ||
        r->map_capacity<r->points->n_full ||
        r->unitary_count<r->points->n_full)
        return OMX_E_CAPACITY;
    st=omx_kmap_validate_full(r->points,r->operations,r->n_operations,
                             r->map,r->map_capacity,1.0e-9);
    if (st!=OMX_OK) return st;
    if (!empty_private(r->private_empty_umat) ||
        !empty_private(r->private_empty_nsnb))
        return OMX_E_RANGE;
    if(!header && begin==end){*r->completed_full_k=0;return OMX_OK;}

    /*
     * Validate every mapping, source T, and full-k U before writing.
     * The source callback must supply immutable data throughout this call.
     */
    for (full_k=begin;full_k<end;++full_k) {
        OMXP1G3SourceWindow source;
        st=check_one(r,full_k,&source);
        if (st!=OMX_OK) return st;
        if (source.n_window>max_window) max_window=source.n_window;
    }
    if (max_window>SIZE_MAX/r->n_cwf ||
        max_window*r->n_cwf>SIZE_MAX/sizeof(*row))
        return OMX_E_OVERFLOW;
    row=(double complex *)malloc(max_window*r->n_cwf*sizeof(*row));
    if (!row) return OMX_E_MEMORY;
    if (header && fprintf(r->private_empty_umat,"%zu\n",r->n_cwf)<0) {
        st=OMX_E_RANGE;
        goto done;
    }
    for (full_k=begin;full_k<end;++full_k) {
        OMXP1G3SourceWindow source;
        const OMXKMapEntry *entry=&r->map[full_k];
        const OMXKSymmetry *op=&r->operations[entry->symmetry_index];
        const double complex *u=r->unitaries_by_full_k[full_k];
        st=check_one(r,full_k,&source);
        if (st!=OMX_OK) goto done;
        if (fprintf(r->private_empty_nsnb,"%zu %zu\n",
                    source.n_excluded,source.n_window)<0) {
            st=OMX_E_RANGE;
            goto done;
        }
        for (w=0;w<source.n_window;++w) {
            for (a=0;a<r->n_cwf;++a) {
                double complex value=0.0;
                for (b=0;b<r->n_cwf;++b) {
                    double complex t=source.t_window_cwf[w*r->n_cwf+b];
                    if (op->time_reversal) t=conj(t);
                    value+=t*u[b*r->n_cwf+a];
                }
                if (!finite_number(value)) {
                    st=OMX_E_NONFINITE;
                    goto done;
                }
                row[w*r->n_cwf+a]=value;
                if (fprintf(r->private_empty_umat," (%.17e,%.17e)",
                            creal(value),cimag(value))<0) {
                    st=OMX_E_RANGE;
                    goto done;
                }
            }
            if (fputc('\n',r->private_empty_umat)==EOF) {
                st=OMX_E_RANGE;
                goto done;
            }
        }
        st=validate_columns(row,source.n_window,r->n_cwf);
        if (st!=OMX_OK) goto done;
    }
    if (fflush(r->private_empty_umat)!=0 ||
        fflush(r->private_empty_nsnb)!=0 ||
        ferror(r->private_empty_umat) || ferror(r->private_empty_nsnb)) {
        st=OMX_E_RANGE;
        goto done;
    }
    *r->completed_full_k=end-begin;
    st=OMX_OK;
done:
    free(row);
    return st;
}

OMXStatus omx_p1g3_stream_scalar_window_full(const OMXP1G3WindowFullStream *r)
{
    if(!r||!r->points)return OMX_E_NULL;
    return stream_range(r,0,r->points->n_full,1);
}

OMXStatus omx_p1g3_stream_scalar_window_range(const OMXP1G3WindowFullStream *r,
    size_t begin,size_t end)
{
    return stream_range(r,begin,end,0);
}
