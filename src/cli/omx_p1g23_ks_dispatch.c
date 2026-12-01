/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_ks_dispatch.h"
#include <math.h>
#include <string.h>
#include <sys/resource.h>

static int digest(const char *s)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    if(!s || strlen(s)!=64)return 0;
    for(size_t i=0;i<64;++i)
        if(!((s[i]>='0' && s[i]<='9')||(s[i]>='a' && s[i]<='f')))return 0;
    return 1;
#endif
}
static int generated(OMXP1G23KSBackend b)
{
    return b==OMX_P1G23_KS_ZHEGVD_V2 || b==OMX_P1G23_KS_OPENMX_ELPA2_V3;
}
static int identity(const OMXELPA2Source *a,const OMXELPA2Source *b,
                    OMXP1G23KSBackend backend)
{
    if(!a || !b || a->input_sha256[64] || b->input_sha256[64] ||
       a->scfout_sha256[64] || b->scfout_sha256[64] ||
       !digest(a->input_sha256) || !digest(a->scfout_sha256) ||
       memcmp(a->input_sha256,b->input_sha256,65) ||
       memcmp(a->scfout_sha256,b->scfout_sha256,65) ||
       a->native_k0!=b->native_k0)return 0;
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3 &&
       (a->contract_sha256[64] || b->contract_sha256[64] ||
        !digest(a->contract_sha256) ||
        memcmp(a->contract_sha256,b->contract_sha256,65)))return 0;
    if(backend==OMX_P1G23_KS_ZHEGVD_V2 &&
       (a->contract_sha256[0] || b->contract_sha256[0]))return 0;
    for(size_t i=0;i<3;++i)
        if(!isfinite(a->k_frac[i]) || a->k_frac[i]!=b->k_frac[i])return 0;
    return 1;
}
static int is_gamma_source(const OMXELPA2Source *s)
{
    return s && s->k_frac[0]==0 && s->k_frac[1]==0 && s->k_frac[2]==0;
}
#ifdef OMX_ENABLE_LAPACK_DIRECT
static OMXKSLapackSource lapack_source(const OMXELPA2Source *s)
{
    OMXKSLapackSource x={0};
    memcpy(x.input_sha256,s->input_sha256,65);
    memcpy(x.scfout_sha256,s->scfout_sha256,65);
    memcpy(x.k_frac,s->k_frac,sizeof(x.k_frac));
    x.native_k0=s->native_k0;
    return x;
}
#endif
static int add_product(size_t *total,size_t a,size_t b)
{
    if(a && b>SIZE_MAX/a)return 0;
    size_t x=a*b;
    if(x>SIZE_MAX-*total)return 0;
    *total+=x;return 1;
}
OMXStatus omx_p1g23_solver_live_bytes(size_t n,size_t nc,size_t owners,size_t *out)
{
    size_t nn,one=0,total=0;
    struct rusage usage;
    if(!out || !n || !nc || nc>n || !owners || n>SIZE_MAX/n)
        return OMX_E_RANGE;
    nn=n*n;
    /* C/S plus AMN/Q/Phi/T/H_CWF; bound nc by n, include IDs/E/W. */
    if(!add_product(&one,nn,7*sizeof(OMXInputComplex)) ||
       !add_product(&one,n,2*sizeof(double)+2*sizeof(size_t)) ||
       !add_product(&total,one,owners) ||
       !add_product(&total,nn,4*sizeof(OMXInputComplex)) ||
       !add_product(&total,n,2*sizeof(double)+sizeof(size_t)))
        return OMX_E_OVERFLOW;
    /* Peak RSS is additional conservative headroom, not a total RSS guarantee. */
    if(getrusage(RUSAGE_SELF,&usage)!=0 || usage.ru_maxrss<0 ||
       !add_product(&total,(size_t)usage.ru_maxrss,1024))
        return OMX_E_MEMORY;
    *out=total;return OMX_OK;
}
OMXStatus omx_p1g23_ks_dispatch(const OMXP1G23KSDispatchRequest *r,
                               OMXP1G23KSDispatchDiagnostics *out)
{
    OMXP1G23KSDispatchDiagnostics d={.backend=OMX_P1G23_KS_FILE_V1};
    OMXStatus st=OMX_E_UNSUPPORTED;
    if(!r || !out)return OMX_E_NULL;
    if(!generated(r->backend))return OMX_E_UNSUPPORTED;
    if(!identity(r->full.source,r->full.expected_source,r->backend))
        return OMX_E_GEOMETRY;
    d.backend=r->backend;
    if(r->backend==OMX_P1G23_KS_ZHEGVD_V2){
#ifdef OMX_ENABLE_LAPACK_DIRECT
        OMXKSLapackSource a=lapack_source(r->full.source);
        OMXKSLapackSource b=lapack_source(r->full.expected_source);
        OMXKSLapackOptin x={
            .n_ao=r->full.n_ao,.n_band=r->full.n_ao,
            .h_raw=r->full.h_raw,.s_raw=r->full.s_raw,
            .h_capacity=r->full.h_capacity,.s_capacity=r->full.s_capacity,
            .band_ids0=r->full.band_ids0,.ids_capacity=r->full.ids_capacity,
            .source=&a,.expected_source=&b,
            .c_ao_band=r->full.c_ao_band,.c_capacity=r->full.c_capacity,
            .energy_ha=r->full.energy_ha,.energy_capacity=r->full.energy_capacity,
            .hermitian_tol=1e-8
        };
        st=omx_ks_lapack_optin_solve(&x,&d.lapack);
#endif
    }else{
#ifdef OMX_ENABLE_ELPA2_DIRECT
        OMXELPA2Request x=r->full;
        if(!r->rank_limit_bytes || r->live_bytes>=r->rank_limit_bytes)
            return OMX_E_MEMORY;
        size_t remaining=r->rank_limit_bytes-r->live_bytes;
        if(x.work_limit_bytes>remaining)x.work_limit_bytes=remaining;
        st=omx_ks_openmx_elpa2_optin_solve(&x,&d.elpa2);
#endif
    }
    if(st==OMX_OK)*out=d;
    return st;
}
OMXStatus omx_p1g23_gamma_cache_set(OMXP1G23GammaCache *cache,
    const OMXP1G23KSDispatchDiagnostics *d,const char *manifest,size_t n)
{
    OMXP1G23GammaCache x={0};
    if(!cache || !d || !manifest)return OMX_E_NULL;
    if(cache->valid || !generated(d->backend) || !n || !digest(manifest))
        return OMX_E_GEOMETRY;
    if(d->backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
        if(d->elpa2.n_ao!=n || d->elpa2.n_band!=n)return OMX_E_GEOMETRY;
        x.source=d->elpa2.source;
    }else{
        if(d->lapack.n_band!=n)return OMX_E_GEOMETRY;
        memcpy(x.source.input_sha256,d->lapack.source.input_sha256,65);
        memcpy(x.source.scfout_sha256,d->lapack.source.scfout_sha256,65);
        memcpy(x.source.k_frac,d->lapack.source.k_frac,sizeof(x.source.k_frac));
        x.source.native_k0=d->lapack.source.native_k0;
    }
    if(!is_gamma_source(&x.source) || !identity(&x.source,&x.source,d->backend))
        return OMX_E_GEOMETRY;
    x.valid=1;x.backend=d->backend;x.n_band=n;
    memcpy(x.manifest_sha256,manifest,65);
    *cache=x;
    return OMX_OK;
}
OMXStatus omx_p1g23_gamma_cache_check(const OMXP1G23GammaCache *c,
    OMXP1G23KSBackend backend,const OMXELPA2Source *source,
    const char *manifest,size_t n)
{
    if(!c || !source || !manifest)return OMX_E_NULL;
    if(c->valid!=1 || !generated(backend) || c->backend!=backend ||
       !n || c->n_band!=n || !digest(manifest) ||
       memcmp(c->manifest_sha256,manifest,65) ||
       !is_gamma_source(source) || !identity(&c->source,source,backend))
        return OMX_E_GEOMETRY;
    return OMX_OK;
}
