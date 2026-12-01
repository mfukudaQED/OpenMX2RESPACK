/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#define _POSIX_C_SOURCE 200809L
#include "omx_private_scratch.h"
#include "omx_p1g23_serial_driver.h"

#include "omx_native.h"
#include "omx_respack_native_gate.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

typedef struct {
    OMXGIndex g;
    size_t index;
} GKey;

typedef struct {
    const OMXP1G23SerialRequest *r;
    size_t irr, next_row, next_tile, n_g;
    GKey *keys;
    unsigned char *seen;
    double complex *ks;  /* [nKS][nG_native] */
    double complex *cwf; /* [nCWF][nG_native] */
} TileBuffer;


static int compare_g(const OMXGIndex *a,const OMXGIndex *b)
{
    size_t j;
    for (j=0;j<3;++j) {
        if (a->v[j]<b->v[j]) return -1;
        if (a->v[j]>b->v[j]) return 1;
    }
    return 0;
}

static int compare_key(const void *a,const void *b)
{
    return compare_g(&((const GKey *)a)->g,&((const GKey *)b)->g);
}

static int empty_private(FILE *f)
{
    return f && fseeko(f,0,SEEK_END)==0 && ftello(f)==(off_t)0 &&
           fseeko(f,0,SEEK_SET)==0;
}

static int finite_complex(double complex x)
{
    return isfinite(creal(x)) && isfinite(cimag(x));
}

static OMXStatus source_contract(const OMXP1G23SerialRequest *r,size_t i,const char *expected_sha)
{
    const OMXP1G2GWindowedRequest *v=&r->source_requests[i];
    const OMXP1G2GStreamRequest *s=v->source;
    const OMXP1G3SourceWindow *w=&r->source_windows[i];
    const OMXP1G2SourceKView *sv=&r->source_views[i];
    char error[128];
    OMXStatus verified;
    size_t b, c;
    if (!s || !s->c_original || !s->q_original ||
        !s->original_energy_ha || !s->original_source_band_ids0 ||
        !w->t_window_cwf || !s->scf || !s->input || !s->species_pao)
        return OMX_E_NULL;
    if (s->source_k_index0!=sv->source_k_index0 ||
        s->source_n_irr!=(r->source_index.native_by_respack_irr ?
            r->source_index.n_openmx_native : r->points->n_irr) ||
        s->source_band_start1!=1 || s->source_spin!=0 ||
        s->n_selected!=r->n_ks || s->n_shadow!=0 ||
        s->n_cwf!=r->n_cwf || s->n_ao<r->n_ks ||
        s->original_ids_capacity<r->n_ks ||
        s->original_energy_capacity<r->n_ks ||
        !s->tile_g || !s->max_g_work_bytes ||
        w->n_excluded!=v->original_cwf_window.band_start ||
        w->n_window!=v->original_cwf_window.n_window_band ||
        w->n_window<r->n_cwf ||
        w->n_excluded>r->n_ks ||
        w->n_window>r->n_ks-w->n_excluded ||
        w->n_window>SIZE_MAX/r->n_cwf ||
        w->t_capacity<w->n_window*r->n_cwf)
        return OMX_E_RANGE;
    for (b=0;b<3;++b) {
        if (!isfinite(s->k_frac[b]) ||
            fabs(s->k_frac[b]-r->points->irreducible[i].fractional[b])>1e-9)
            return OMX_E_GEOMETRY;
    }
    verified=omx_p1g2_source_k_validate(sv,s->scf,error,sizeof(error));
    if (verified!=OMX_OK) return verified;
    if (sv->source_k_index0!=(r->source_index.native_by_respack_irr ?
            r->source_index.native_by_respack_irr[i] : i) ||
        sv->n_ao!=s->n_ao ||
        sv->n_source_band!=r->n_ks ||
        sv->n_selected_band!=r->n_ks ||
        sv->n_window_band!=w->n_window || sv->n_cwf!=r->n_cwf ||
        !expected_sha || strcmp(sv->run_manifest_sha256,expected_sha)!=0)
        return OMX_E_RANGE;
    for (b=0;b<3;++b)
        if (fabs(sv->k_frac[b]-s->k_frac[b])>1e-12)
            return OMX_E_GEOMETRY;
    for (b=0;b<r->n_ks;++b)
        if (s->original_source_band_ids0[b]!=b ||
            sv->selected_source_band_ids0[b]!=b ||
            !isfinite(s->original_energy_ha[b]) ||
            sv->source_energy_ha[b]!=s->original_energy_ha[b])
            return OMX_E_RANGE;
    for (b=0;b<w->n_window;++b)
        if (sv->window_source_band_ids0[b]!=w->n_excluded+b)
            return OMX_E_RANGE;
    if (s->n_ao>SIZE_MAX/r->n_ks) return OMX_E_OVERFLOW;
    for (b=0;b<s->n_ao*r->n_ks;++b)
        if (sv->source_c_ao_band[b].real!=s->c_original[b].real ||
            sv->source_c_ao_band[b].imag!=s->c_original[b].imag)
            return OMX_E_GEOMETRY;
    /*
     * T and the producer's Q must represent the SAME original KS gauge.
     * This is an internal handoff check, not external source attestation.
     */
    for (b=0;b<w->n_window;++b)
        for (c=0;c<r->n_cwf;++c) {
            const OMXInputComplex q=s->q_original[b*r->n_cwf+c];
            const double complex t=w->t_window_cwf[b*r->n_cwf+c];
            if (!finite_complex(t) || !isfinite(q.real) || !isfinite(q.imag) ||
                cabs(t-(q.real+I*q.imag))>1e-10)
                return OMX_E_GEOMETRY;
        }
    return OMX_OK;
}

static OMXStatus collect_tile(const OMXP1G2NativeGTileView *v,void *context)
{
    TileBuffer *t=(TileBuffer *)context;
    const OMXP1G23SerialRequest *r=t->r;
    const OMXP1G2GStreamRequest *s=r->source_requests[t->irr].source;
    const OMXP1G3SourceWindow *w=&r->source_windows[t->irr];
    size_t row,b;
    if (!v || !v->g || !v->ks_original_gb || !v->cwf_ga)
        return OMX_E_NULL;
    if (!v->n_g || v->source_k_index0!=s->source_k_index0 ||
        v->source_n_irr!=s->source_n_irr ||
        v->source_band_start1!=1 || v->source_spin!=0 ||
        v->n_original_band!=r->n_ks || v->n_cwf!=r->n_cwf ||
        v->n_shadow!=0 || v->n_ao!=s->n_ao ||
        v->g_offset0!=t->next_row || v->tile_index0!=t->next_tile ||
        v->n_g>t->n_g-t->next_row ||
        v->original_cwf_window.band_start!=w->n_excluded ||
        v->original_cwf_window.n_window_band!=w->n_window ||
        v->original_source_band_ids0!=s->original_source_band_ids0 ||
        v->original_energy_ha!=s->original_energy_ha)
        return OMX_E_RANGE;
    for (b=0;b<3;++b)
        if (fabs(v->k_frac[b]-s->k_frac[b])>1e-12)
            return OMX_E_GEOMETRY;
    for (row=0;row<v->n_g;++row) {
        GKey key={v->g[row],0};
        GKey *mapped=(GKey *)bsearch(&key,t->keys,t->n_g,
                                    sizeof(*t->keys),compare_key);
        size_t g;
        if (!mapped || t->seen[mapped->index])
            return OMX_E_DUPLICATE;
        g=mapped->index;
        t->seen[g]=1;
        for (b=0;b<r->n_ks;++b) {
            OMXInputComplex z=v->ks_original_gb[row*r->n_ks+b];
            if (!isfinite(z.real) || !isfinite(z.imag))
                return OMX_E_NONFINITE;
            t->ks[b*t->n_g+g]=z.real+I*z.imag;
        }
        for (b=0;b<r->n_cwf;++b) {
            OMXInputComplex z=v->cwf_ga[row*r->n_cwf+b];
            if (!isfinite(z.real) || !isfinite(z.imag))
                return OMX_E_NONFINITE;
            t->cwf[b*t->n_g+g]=z.real+I*z.imag;
        }
    }
    t->next_row+=v->n_g;
    ++t->next_tile;
    return OMX_OK;
}

static OMXStatus emit_one(const OMXP1G23SerialRequest *r,FILE *spool,
                          off_t *offset,size_t irr)
{
    const OMXGList *g=&r->irreducible_g[irr];
    TileBuffer t={0};
    OMXP1G2GStreamRequest source=*r->source_requests[irr].source;
    OMXP1G2GWindowedRequest v=r->source_requests[irr];
    OMXP1G2GStreamResult result={0};
    OMXStatus st=OMX_OK;
    size_t row,b;
    if (g->n_g>SIZE_MAX/r->n_ks ||
        g->n_g>SIZE_MAX/r->n_cwf ||
        g->n_g>SIZE_MAX/sizeof(*t.keys) ||
        g->n_g*r->n_ks>SIZE_MAX/sizeof(*t.ks) ||
        g->n_g*r->n_cwf>SIZE_MAX/sizeof(*t.cwf))
        return OMX_E_OVERFLOW;
    t.r=r;t.irr=irr;t.n_g=g->n_g;
    t.keys=(GKey *)malloc(g->n_g*sizeof(*t.keys));
    t.seen=(unsigned char *)calloc(g->n_g,1);
    t.ks=(double complex *)malloc(g->n_g*r->n_ks*sizeof(*t.ks));
    t.cwf=(double complex *)malloc(g->n_g*r->n_cwf*sizeof(*t.cwf));
    if (!t.keys || !t.seen || !t.ks || !t.cwf) {
        st=OMX_E_MEMORY;
        goto done;
    }
    for (row=0;row<g->n_g;++row) {
        t.keys[row].g=g->g[row];
        t.keys[row].index=row;
    }
    qsort(t.keys,g->n_g,sizeof(*t.keys),compare_key);
    for (row=1;row<g->n_g;++row)
        if (compare_key(&t.keys[row-1],&t.keys[row])==0) {
            st=OMX_E_DUPLICATE;
            goto done;
        }
    source.sink=collect_tile;
    source.sink_user=&t;
    v.source=&source;
    st=r->test_only_producer ?
        r->test_only_producer(&v,&result) :
        omx_p1g2_native_g_stream_windowed(&v,&result);
    if (st!=OMX_OK) goto done;
    if (t.next_row!=g->n_g || result.n_g!=g->n_g ||
        result.n_tile!=t.next_tile) {
        st=OMX_E_RANGE;
        goto done;
    }
    for (row=0;row<g->n_g;++row)
        if (!t.seen[row]) {st=OMX_E_RANGE;goto done;}
    if (fprintf(r->private_nkm,"%zu\n",g->n_g)<0 ||
        fprintf(r->private_kg,"%zu\n",g->n_g)<0) {
        st=OMX_E_RANGE;
        goto done;
    }
    for (row=0;row<g->n_g;++row) {
        const OMXGIndex *ig=&g->g[row];
        if (fprintf(r->private_kg,"%lld %lld %lld\n",
                    (long long)ig->v[0],(long long)ig->v[1],
                    (long long)ig->v[2])<0) {
            st=OMX_E_RANGE;
            goto done;
        }
    }
    for (b=0;b<r->n_ks;++b) {
        st=omx_native_write_complex128_record(
            r->private_wfn,t.ks+b*g->n_g,g->n_g);
        if (st!=OMX_OK) goto done;
    }
    *offset=ftello(spool);
    if (*offset<0 ||
        fwrite(t.cwf,sizeof(*t.cwf),g->n_g*r->n_cwf,spool)!=
        g->n_g*r->n_cwf) {
        st=OMX_E_RANGE;
        goto done;
    }
done:
    free(t.keys);free(t.seen);free(t.ks);free(t.cwf);
    return st;
}

OMXStatus omx_p1g23_emit_irr_range(const OMXP1G23SerialRequest *r,
    size_t begin,size_t end,const char *sha,FILE *spool,size_t *completed)
{
    FILE *streams[4];
    size_t n,i,j;
    OMXStatus st;
    off_t offset;
    if(!r || !r->points || !sha || !completed)return OMX_E_NULL;
    n=r->points->n_irr;
#ifdef OMX_PRODUCTION_BUILD
    if(!omx_session_ref_valid(sha) ||
#else
    if(strlen(sha)!=64 || strspn(sha,"0123456789abcdef")!=64 ||
#endif
       !n || begin>end || end>n || !r->n_ks || !r->n_cwf ||
       r->n_cwf>r->n_ks || !r->points->irreducible ||
       r->points->irr_capacity<n)return OMX_E_RANGE;
    streams[0]=r->private_wfn;streams[1]=r->private_kg;
    streams[2]=r->private_nkm;streams[3]=spool;
    for(i=0;i<4;++i){
        if(!empty_private(streams[i]))return OMX_E_RANGE;
        for(j=0;j<i;++j)if(streams[i]==streams[j])return OMX_E_DUPLICATE;
    }
    if(begin!=end){
        if(!r->source_views || !r->source_requests || !r->source_windows ||
           !r->irreducible_g || r->source_view_count<n ||
           r->source_request_count<n || r->source_window_count<n ||
           r->irreducible_g_capacity<n)return OMX_E_CAPACITY;
        if(r->source_index.native_by_respack_irr &&
           (r->source_index.mapping_capacity<n || !r->source_index.n_openmx_native))
            return OMX_E_CAPACITY;
        for(i=begin;i<end;++i){
            const OMXGList *g=&r->irreducible_g[i];
            if(!g->g || !g->n_g || g->capacity<g->n_g)return OMX_E_RANGE;
            if(r->source_index.native_by_respack_irr &&
               r->source_index.native_by_respack_irr[i]>=r->source_index.n_openmx_native)
                return OMX_E_RANGE;
            st=source_contract(r,i,sha);if(st!=OMX_OK)return st;
        }
        for(i=begin;i<end;++i){
            st=emit_one(r,spool,&offset,i);if(st!=OMX_OK)return st;
        }
    }
    for(i=0;i<4;++i)if(fflush(streams[i])!=0)return OMX_E_RANGE;
    *completed=end-begin;
    return OMX_OK;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_serial_writer.inc"
#endif
