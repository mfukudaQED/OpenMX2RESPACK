/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_g_stream.h"

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const OMXP1G2GStreamRequest *r;
    OMXP1G2GStreamResult work;
    OMXGIndex *g;
    OMXInputComplex *b,*ks,*cwf,*shadow;
    size_t used,emitted;
    OMXBandWindow original_cwf_window;
} StreamContext;

static int multiply(size_t a,size_t b,size_t *out)
{
    if(!out || !a || !b || a>SIZE_MAX/b)return 0;
    *out=a*b;
    return 1;
}
static int add(size_t a,size_t b,size_t *out)
{
    if(!out || a>SIZE_MAX-b)return 0;
    *out=a+b;
    return 1;
}
static void *allocate(size_t n,size_t bytes)
{
    if(!n || !bytes || n>SIZE_MAX/bytes)return NULL;
    return calloc(n,bytes);
}

/* Hash raw complex pairs in source G-major order. No canonical G order. */
static void hash_bytes(unsigned long long *digest,const void *p,size_t length)
{
    const unsigned char *b=(const unsigned char *)p;
    for(size_t i=0;i<length;++i) {
        *digest^=(unsigned long long)b[i];
        *digest*=UINT64_C(1099511628211);
    }
}

static OMXStatus flush(StreamContext *ctx)
{
    const OMXP1G2GStreamRequest *r=ctx->r;
    OMXGList gl={ctx->g,ctx->used,r->tile_g};
    OMXPAOPWBuild build={0};
    OMXPWTile original={0};
    OMXPWKSOnlyTile shadow={0};
    OMXStatus st;
    if(!ctx->used)return OMX_OK;
    build.scf=r->scf;
    build.input=r->input;
    build.species_pao=r->species_pao;
    build.pao_capacity=r->n_species;
    build.g_list=&gl;
    for(size_t i=0;i<3;++i)build.k_frac[i]=r->k_frac[i];
    build.b_ga=ctx->b;
    build.b_capacity=r->tile_g*r->n_ao;
    st=omx_pao_pw_build(&build);
    if(st!=OMX_OK)return st;

    original.n_g=ctx->used;
    original.n_ao=r->n_ao;
    original.n_band=r->n_selected;
    original.n_cwf=r->n_cwf;
    original.window=ctx->original_cwf_window;
    original.b_ga=ctx->b;
    original.b_capacity=r->tile_g*r->n_ao;
    original.c_ab=r->c_original;
    original.c_capacity=r->n_ao*r->n_selected;
    original.t_wa=r->q_original;
    original.t_capacity=ctx->original_cwf_window.n_window_band*r->n_cwf;
    original.ks_gb=ctx->ks;
    original.ks_capacity=r->tile_g*r->n_selected;
    original.cwf_ga=ctx->cwf;
    original.cwf_capacity=r->tile_g*r->n_cwf;
    st=omx_pw_project_tile(&original);
    if(st!=OMX_OK)return st;
    if(r->n_shadow) {
        shadow.n_g=ctx->used;
        shadow.n_ao=r->n_ao;
        shadow.n_band=r->n_shadow;
        shadow.b_ga=ctx->b;
        shadow.b_capacity=r->tile_g*r->n_ao;
        shadow.c_ab=r->c_shadow;
        shadow.c_capacity=r->n_ao*r->n_shadow;
        shadow.ks_gb=ctx->shadow;
        shadow.ks_capacity=r->tile_g*r->n_shadow;
        st=omx_pw_project_ks_only_tile(&shadow);
        if(st!=OMX_OK)return st;
    }
    for(size_t g=0;g<ctx->used;++g) {
        for(size_t a=0;a<r->n_cwf;++a) {
            double complex direct=0.0;
            for(size_t mu=0;mu<r->n_ao;++mu) {
                double complex phi=0.0;
                for(size_t band=0;band<ctx->original_cwf_window.n_window_band;
                    ++band) {
                    OMXInputComplex x=r->c_original[
                        mu*r->n_selected+
                        ctx->original_cwf_window.band_start+band];
                    OMXInputComplex q=r->q_original[band*r->n_cwf+a];
                    phi+=(x.real+I*x.imag)*(q.real+I*q.imag);
                }
                {
                    OMXInputComplex x=ctx->b[g*r->n_ao+mu];
                    direct+=(x.real+I*x.imag)*phi;
                }
            }
            {
                OMXInputComplex x=ctx->cwf[g*r->n_cwf+a];
                double d=cabs(direct-(x.real+I*x.imag));
                if(!isfinite(d))return OMX_E_NONFINITE;
                if(d>ctx->work.max_cwf_assoc_delta)
                    ctx->work.max_cwf_assoc_delta=d;
            }
        }
        hash_bytes(&ctx->work.digest,&ctx->g[g],sizeof(*ctx->g));
        hash_bytes(&ctx->work.digest,ctx->b+g*r->n_ao,
                   r->n_ao*sizeof(*ctx->b));
        hash_bytes(&ctx->work.digest,ctx->ks+g*r->n_selected,
                   r->n_selected*sizeof(*ctx->ks));
        hash_bytes(&ctx->work.digest,ctx->cwf+g*r->n_cwf,
                   r->n_cwf*sizeof(*ctx->cwf));
        if(r->n_shadow)
            hash_bytes(&ctx->work.digest,ctx->shadow+g*r->n_shadow,
                       r->n_shadow*sizeof(*ctx->shadow));
    }
    if(r->sink) {
        OMXP1G2NativeGTileView view={0};
        view.source_k_index0=r->source_k_index0;
        view.source_n_irr=r->source_n_irr;
        view.source_band_start1=r->source_band_start1;
        for(size_t j=0;j<3;++j)view.k_frac[j]=r->k_frac[j];
        view.ecut_ry=r->ecut_ry;
        view.tile_index0=ctx->work.n_tile;
        view.g_offset0=ctx->emitted;
        view.n_g=ctx->used;
        view.n_ao=r->n_ao;
        view.n_original_band=r->n_selected;
        view.n_cwf=r->n_cwf;
        view.n_shadow=r->n_shadow;
        view.g=ctx->g;
        view.b_ga=ctx->b;
        view.ks_original_gb=ctx->ks;
        view.cwf_ga=ctx->cwf;
        view.ks_shadow_gb=r->n_shadow?ctx->shadow:NULL;
        view.source_spin=r->source_spin;
        view.original_source_band_ids0=r->original_source_band_ids0;
        view.original_energy_ha=r->original_energy_ha;
        view.shadow_source_band_ids0=r->n_shadow ?
            r->shadow_source_band_ids0:NULL;
        view.shadow_energy_ha=r->n_shadow ?
            r->shadow_energy_ha:NULL;
        view.original_cwf_window=ctx->original_cwf_window;
        st=r->sink(&view,r->sink_user);
        if(st!=OMX_OK)return st;
    }
    ctx->emitted+=ctx->used;
    ctx->work.n_tile++;
    ctx->used=0;
    return OMX_OK;
}

static OMXStatus visit_g(const OMXGIndex *g,void *opaque)
{
    StreamContext *ctx=(StreamContext *)opaque;
    ctx->g[ctx->used++]=*g;
    return ctx->used==ctx->r->tile_g ? flush(ctx) : OMX_OK;
}

static OMXStatus stream_windowed(const OMXP1G2GStreamRequest *r,
                                 OMXBandWindow window,
                                 OMXP1G2GStreamResult *result)
{
    StreamContext ctx={0};
    OMXGCutoffRequest cutoff={0};
    OMXStatus st=OMX_OK;
    size_t b=0,orig=0,cwf=0,shadow=0,total=0,row=0,temp=0;
    if(!r || !result || !r->scf || !r->input || !r->species_pao ||
       !r->c_original || !r->q_original || !r->tile_g ||
       !r->n_ao || !r->n_selected || !r->n_cwf ||
       window.n_window_band<r->n_cwf ||
       window.band_start>=r->n_selected ||
       window.n_window_band>r->n_selected-window.band_start ||
       !r->max_g_work_bytes ||
       (r->n_shadow && !r->c_shadow) ||
       r->n_shadow>r->n_ao || !r->n_species)
        return OMX_E_RANGE;
    if(r->sink &&
       (!r->source_n_irr || r->source_k_index0>=r->source_n_irr ||
        !r->source_band_start1 ||
        r->source_band_start1>SIZE_MAX-r->n_selected+1 ||
        r->source_band_start1+r->n_selected-1>r->n_ao))
        return OMX_E_RANGE;
    if(r->sink) {
        if(!r->original_source_band_ids0 || !r->original_energy_ha ||
           r->original_ids_capacity<r->n_selected ||
           r->original_energy_capacity<r->n_selected ||
           (r->n_shadow &&
            (!r->shadow_source_band_ids0 || !r->shadow_energy_ha ||
             r->shadow_ids_capacity<r->n_shadow ||
             r->shadow_energy_capacity<r->n_shadow)))
            return OMX_E_CAPACITY;
        /* This C11 source kernel has a contiguous native hard window
         * and shadow 0..nShadow-1; noncontiguous bands fail closed. */
        for(size_t j=0;j<r->n_selected;++j) {
            size_t expected=r->source_band_start1-1+j;
            if(r->original_source_band_ids0[j]!=expected ||
               !isfinite(r->original_energy_ha[j]))
                return OMX_E_RANGE;
        }
        for(size_t j=0;j<r->n_shadow;++j)
            if(r->shadow_source_band_ids0[j]!=j ||
               !isfinite(r->shadow_energy_ha[j]))
                return OMX_E_RANGE;
    }
    if(!multiply(r->n_ao,r->n_selected,&temp) ||
       temp>SIZE_MAX/sizeof(OMXInputComplex) ||
       !multiply(window.n_window_band,r->n_cwf,&temp) ||
       temp>SIZE_MAX/sizeof(OMXInputComplex) ||
       (r->n_shadow &&
        (!multiply(r->n_ao,r->n_shadow,&temp) ||
         temp>SIZE_MAX/sizeof(OMXInputComplex))))
        return OMX_E_OVERFLOW;
    if(!multiply(r->tile_g,r->n_ao,&b) ||
       !multiply(r->tile_g,r->n_selected,&orig) ||
       !multiply(r->tile_g,r->n_cwf,&cwf) ||
       (r->n_shadow && !multiply(r->tile_g,r->n_shadow,&shadow)))
        return OMX_E_OVERFLOW;
    /* Two B[G,AO] buffers include the internal PAO temporary. */
    if(!multiply(b,2,&row) ||
       !add(row,orig,&row) ||
       !add(row,cwf,&row) ||
       !add(row,shadow,&row) ||
       !multiply(row,sizeof(OMXInputComplex),&total) ||
       !multiply(r->tile_g,sizeof(OMXGIndex),&temp) ||
       !add(total,temp,&total))
        return OMX_E_OVERFLOW;
    if(total>r->max_g_work_bytes)return OMX_E_CAPACITY;
    ctx.r=r;
    ctx.original_cwf_window=window;
    ctx.work.digest=UINT64_C(14695981039346656037);
    ctx.work.peak_g_work_bytes=total;
    ctx.g=allocate(r->tile_g,sizeof(*ctx.g));
    ctx.b=allocate(b,sizeof(*ctx.b));
    ctx.ks=allocate(orig,sizeof(*ctx.ks));
    ctx.cwf=allocate(cwf,sizeof(*ctx.cwf));
    if(r->n_shadow)ctx.shadow=allocate(shadow,sizeof(*ctx.shadow));
    if(!ctx.g || !ctx.b || !ctx.ks || !ctx.cwf ||
       (r->n_shadow && !ctx.shadow)){st=OMX_E_MEMORY;goto done;}
    cutoff.scf=r->scf;
    for(size_t i=0;i<3;++i)cutoff.k_frac[i]=r->k_frac[i];
    cutoff.ecut_ry=r->ecut_ry;
    st=omx_g_cutoff_native_visit(&cutoff,visit_g,&ctx,&ctx.work.n_g);
    if(st!=OMX_OK)goto done;
    st=flush(&ctx);
    if(st!=OMX_OK)goto done;
    *result=ctx.work;
done:
    free(ctx.g);free(ctx.b);free(ctx.ks);free(ctx.cwf);free(ctx.shadow);
    return st;
}

OMXStatus omx_p1g2_native_g_stream(
    const OMXP1G2GStreamRequest *r, OMXP1G2GStreamResult *result)
{
    if(!r)return OMX_E_NULL;
    return stream_windowed(r,(OMXBandWindow){0,r->n_selected},result);
}

OMXStatus omx_p1g2_native_g_stream_windowed(
    const OMXP1G2GWindowedRequest *v, OMXP1G2GStreamResult *result)
{
    if(!v || !v->source)return OMX_E_NULL;
    return stream_windowed(v->source,v->original_cwf_window,result);
}
