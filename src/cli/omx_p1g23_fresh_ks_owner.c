/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_fresh_ks_owner.h"
#include "omx_failure_diag.h"
#include "omx_p1g2_fresh_native_ks_binary.h"
#ifdef OMX_ENABLE_LAPACK_DIRECT
#include "omx_ks_lapack_optin.h"
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef OMX_PRODUCTION_BUILD
#include <omp.h>
#endif

void omx_p1g23_fresh_ks_owner_free(OMXP1G23FreshKSOwner *o)
{
    if(!o)return;
    free(o->c);free(o->s);free(o->amn);free(o->q);free(o->phi);free(o->h_cwf);
    free(o->energy);free(o->weights);free(o->selected_ids);free(o->window_ids);
    free(o->t);
    memset(o,0,sizeof(*o));
}

OMXStatus omx_p1g23_fresh_ks_owner_build(
    const OMXP1G23FreshKSOwnerRequest *r, OMXP1G23FreshKSOwner *out,
    char *error,size_t capacity)
{
    OMXP1G23FreshKSOwner x={0};
    const OMXP1G2FreshSCFSession *s;
#ifndef OMX_PRODUCTION_BUILD
    OMXP1G2FreshNativeKSFiles files={0};
#endif
    OMXBlochBuild bloch={0};
    OMXBlochDiagnostics bd={0};
    OMXP1G2FreshHSKSBind bind={0};
    OMXInputComplex *h=NULL;
    OMXStatus st=OMX_E_RANGE;
    size_t n,nb,nc,n2,ncb,nca,ncc,unused;
    OMXP1G23KSBackend backend;
    int generated;
    if(error && capacity)error[0]='\0';
    if(!r || !out || !r->session || !r->identity ||
       !r->producer_scfout_sha256 || !r->producer_ks_source_sha256 ||
       !r->species_pao ||
       !r->run_manifest_sha256)return OMX_E_NULL;
    if(out->c || out->view.ks)return OMX_E_RANGE;
    backend=r->backend;
    if(backend==OMX_P1G23_KS_FILE_V1 && r->lapack_direct)backend=OMX_P1G23_KS_ZHEGVD_V2;
    if(backend!=OMX_P1G23_KS_FILE_V1 && backend!=OMX_P1G23_KS_ZHEGVD_V2 &&
       backend!=OMX_P1G23_KS_OPENMX_ELPA2_V3)return OMX_E_UNSUPPORTED;
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3 && r->lapack_direct)return OMX_E_GEOMETRY;
    generated=backend!=OMX_P1G23_KS_FILE_V1;
#ifdef OMX_PRODUCTION_BUILD
    if(!generated)return OMX_E_UNSUPPORTED;
#endif
    if(!generated && (!r->evec_path || !r->eigen_path))return OMX_E_NULL;
#ifndef OMX_ENABLE_ELPA2_DIRECT
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3)return OMX_E_UNSUPPORTED;
#endif
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3 && (!r->expected_solver_source || !r->gamma_cache || !r->gamma_cache->valid || !r->solver_live_bytes))return OMX_E_NULL;
#ifndef OMX_ENABLE_LAPACK_DIRECT
    if(generated)return OMX_E_UNSUPPORTED;
#endif
    if(generated && (r->evec_path || r->eigen_path))return OMX_E_GEOMETRY;
    s=r->session;
    if(!s->input || !s->fresh_scfout || !s->source_k_frac ||
       !s->fresh_scfout_sha256 || !s->fresh_ks_source_sha256)
        return OMX_E_NULL;
    /* Producer identity is separate evidence, not copied from session. */
    if(strcmp(r->producer_scfout_sha256,s->fresh_scfout_sha256) ||
       strcmp(r->producer_ks_source_sha256,s->fresh_ks_source_sha256))
        return OMX_E_GEOMETRY;
    n=s->input->n_ao; nb=s->n_gamma_band; nc=r->n_cwf;
    if(!n || !nb || nb!=n || !nc || nc>nb ||
       r->native_id>=s->n_k || s->k_capacity<s->n_k ||
       r->n_species!=s->input->n_species || !r->n_species ||
       !isfinite(r->pw_cutoff_ry) || r->pw_cutoff_ry<=0 ||
       !r->tile_g || !r->max_g_work_bytes)return OMX_E_RANGE;
    if(omx_checked_multiply(n,n,&n2)!=OMX_OK ||
       omx_checked_multiply(nb,nc,&ncb)!=OMX_OK ||
       omx_checked_multiply(n,nc,&nca)!=OMX_OK ||
       omx_checked_multiply(nc,nc,&ncc)!=OMX_OK ||
       omx_checked_multiply(n2,sizeof(*x.c),&unused)!=OMX_OK ||
       omx_checked_multiply(ncb,sizeof(*x.t),&unused)!=OMX_OK)
        return OMX_E_OVERFLOW;
    x.c=calloc(n2,sizeof(*x.c)); x.s=calloc(n2,sizeof(*x.s));
    h=calloc(n2,sizeof(*h)); x.energy=calloc(nb,sizeof(*x.energy));
    x.weights=calloc(nb,sizeof(*x.weights));
    x.amn=calloc(ncb,sizeof(*x.amn)); x.q=calloc(ncb,sizeof(*x.q));
    x.phi=calloc(nca,sizeof(*x.phi)); x.h_cwf=calloc(ncc,sizeof(*x.h_cwf));
    x.selected_ids=calloc(nb,sizeof(*x.selected_ids));
    x.window_ids=calloc(nb,sizeof(*x.window_ids));
    x.t=calloc(ncb,sizeof(*x.t));
    if(!x.c || !x.s || !h || !x.energy || !x.weights || !x.amn ||
       !x.q || !x.phi || !x.h_cwf || !x.selected_ids || !x.window_ids || !x.t) {
        st=OMX_E_MEMORY;goto done;
    }
#ifndef OMX_PRODUCTION_BUILD
    files=(OMXP1G2FreshNativeKSFiles){
        .evec_path=r->evec_path,.eigen_ha_path=r->eigen_path,.n_ao=n,.n_band=nb,
        .c_ao_band=x.c,.c_capacity=n2,.energy_ha=x.energy,.energy_capacity=nb};
    if(!generated){
        st=omx_p1g2_fresh_native_ks_read(&files,error,capacity);
        if(st!=OMX_OK)goto done;
    }
#endif
    bloch=(OMXBlochBuild){.scf=s->fresh_scfout,.h_k=h,.s_k=x.s,
                           .h_capacity=n2,.s_capacity=n2};
    memcpy(bloch.k_frac,s->source_k_frac[r->native_id],sizeof(bloch.k_frac));
#ifdef OMX_PRODUCTION_BUILD
    if(r->covariant_raw){
        bloch.scf=r->covariant_raw;
        st=omx_bloch_build(&bloch,&bd);
        if(st!=OMX_OK)goto done;
        if(bd.max_h_hermiticity>1e-8||bd.max_s_hermiticity>1e-8){
            st=OMX_E_GEOMETRY;goto done;
        }
        bloch.scf=s->fresh_scfout;
    }
#endif
    st=omx_bloch_build(&bloch,&bd);
    if(st!=OMX_OK){OMX_FAILURE_DIAG("KS_OWNER_FAILURE native=%zu stage=bloch status=%d\n",r->native_id,(int)st);goto done;}
#ifdef OMX_ENABLE_LAPACK_DIRECT
    if(generated){
        OMXELPA2Source src={0},expected={0};
        OMXP1G23KSDispatchDiagnostics diag={.backend=OMX_P1G23_KS_FILE_V1};
#ifdef OMX_PRODUCTION_BUILD
        if(!omx_session_ref_valid(s->fresh_dat_sha256) ||
           !omx_session_ref_valid(s->fresh_scfout_sha256)){st=OMX_E_GEOMETRY;goto done;}
#else
        if(!s->fresh_dat_sha256 || strlen(s->fresh_dat_sha256)!=64 ||
           strlen(s->fresh_scfout_sha256)!=64){st=OMX_E_GEOMETRY;goto done;}
#endif
        memcpy(src.input_sha256,s->fresh_dat_sha256,65);
        memcpy(src.scfout_sha256,s->fresh_scfout_sha256,65);
        src.native_k0=r->native_id;
        memcpy(src.k_frac,bloch.k_frac,sizeof(src.k_frac));
        if(r->expected_solver_source){
            expected=*r->expected_solver_source;
            if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3)
                memcpy(src.contract_sha256,r->gamma_cache->source.contract_sha256,65);
        }else{
#ifdef OMX_PRODUCTION_BUILD
            if(!omx_session_ref_valid(r->identity->fresh_dat_sha256) ||
               !omx_session_ref_valid(r->identity->fresh_scfout_sha256)){
#else
            if(!r->identity->fresh_dat_sha256 || strlen(r->identity->fresh_dat_sha256)!=64 ||
               !r->identity->fresh_scfout_sha256 || strlen(r->identity->fresh_scfout_sha256)!=64){
#endif
                st=OMX_E_GEOMETRY;goto done;
            }
            memcpy(expected.input_sha256,r->identity->fresh_dat_sha256,65);
            memcpy(expected.scfout_sha256,r->identity->fresh_scfout_sha256,65);
            expected.native_k0=r->native_id;
            memcpy(expected.k_frac,s->source_k_frac[r->native_id],sizeof(expected.k_frac));
        }
        if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
            OMXELPA2Source expected_gamma=expected;
            expected_gamma.native_k0=r->gamma_native_id;
            memset(expected_gamma.k_frac,0,sizeof(expected_gamma.k_frac));
            st=omx_p1g23_gamma_cache_check(r->gamma_cache,backend,&expected_gamma,
                r->run_manifest_sha256,nb);
            if(st!=OMX_OK)goto done;
            if((r->native_id==r->gamma_native_id)!=!!r->cached_gamma_c){
                st=OMX_E_GEOMETRY;goto done;
            }
        }
        if(r->cached_gamma_c){
            if(bloch.k_frac[0]!=0 || bloch.k_frac[1]!=0 || bloch.k_frac[2]!=0){
                st=OMX_E_GEOMETRY;goto done;
            }
            if(r->gamma_cache){
                st=omx_p1g23_gamma_cache_check(r->gamma_cache,backend,&expected,
                    r->run_manifest_sha256,nb);
                if(st!=OMX_OK)goto done;
            }else if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){st=OMX_E_GEOMETRY;goto done;}
            memcpy(x.c,r->cached_gamma_c,n2*sizeof(*x.c));
            memcpy(x.energy,s->gamma_energy_ha,nb*sizeof(*x.energy));
        }else{
            for(size_t i=0;i<nb;++i)x.selected_ids[i]=i;
            OMXP1G23KSDispatchRequest request={.backend=backend,
                .rank_limit_bytes=r->max_g_work_bytes,.live_bytes=r->solver_live_bytes,
                .full={.n_ao=n,.h_raw=h,.s_raw=x.s,.h_capacity=n2,.s_capacity=n2,
                .band_ids0=x.selected_ids,.ids_capacity=nb,.source=&src,.expected_source=&expected,
                .c_ao_band=x.c,.c_capacity=n2,.energy_ha=x.energy,.energy_capacity=nb,
#ifdef OMX_PRODUCTION_BUILD
                .requested_threads=omp_get_max_threads(),
#else
                .requested_threads=4,
#endif
                .work_limit_bytes=r->max_g_work_bytes}};
            st=omx_p1g23_ks_dispatch(&request,&diag);
            if(st!=OMX_OK){
#ifdef OMX_PRODUCTION_BUILD
                fprintf(stderr,"KS error: native=%zu stage=dispatch status=%d\n",r->native_id,(int)st);
#endif
                OMX_FAILURE_DIAG("KS_OWNER_FAILURE native=%zu stage=dispatch status=%d\n",r->native_id,(int)st);goto done;
            }
#ifndef OMX_PRODUCTION_BUILD
            if(backend==OMX_P1G23_KS_ZHEGVD_V2)
                printf("LAPACK_NATIVE_K %zu RAW_GRAM %.12g RAW_RESIDUAL %.12g HERM_GRAM %.12g HERM_RESIDUAL %.12g\n",
                    r->native_id,diag.lapack.raw_orth_max,diag.lapack.raw_residual_upper_max,
                    diag.lapack.hermitian_orth_max,diag.lapack.hermitian_residual_upper_max);
            else printf("ELPA2_NATIVE_K %zu RAW_GRAM %.12g RAW_RESIDUAL %.12g NBLK %d TEAM %d WORK %zu LIVE %zu\n",
                    r->native_id,diag.elpa2.raw_s_gram,diag.elpa2.raw_residual,diag.elpa2.nblk,
                    diag.elpa2.observed_team,diag.elpa2.explicit_workspace_bytes,r->solver_live_bytes);
#endif
        }
    }
#endif
#ifdef OMX_PRODUCTION_BUILD
    if(r->covariant_group&&!r->cached_gamma_c){
        st=omx_covariant_multiplets(s->fresh_scfout,r->covariant_crystal,
            r->covariant_basis,r->covariant_group,bloch.k_frac,h,x.s,x.c,
            x.energy,r->max_g_work_bytes);
        if(st!=OMX_OK){
            fprintf(stderr,"COVARIANT multiplet error: native=%zu status=%d\n",
                r->native_id,(int)st);goto done;
        }
    }
#endif
    x.ks=(OMXP1G2FreshKSAtK){
        .fresh_scfout_sha256=r->producer_scfout_sha256,
        .fresh_ks_source_sha256=r->producer_ks_source_sha256,
        .native_k_index=r->native_id,.n_ao=n,.n_band=nb,
        .raw_s=x.s,.ks_c=x.c,.raw_s_capacity=n2,.ks_capacity=n2,
        .energy_ha=x.energy,.energy_capacity=nb};
    memcpy(x.ks.k_frac,bloch.k_frac,sizeof(x.ks.k_frac));
    x.cwf=(OMXP1G2FreshSCFKSOutputs){
        .window_weights=x.weights,.weights_capacity=nb,
        .weighted_amn=x.amn,.polar_q=x.q,.cwf_ao=x.phi,.h_cwf=x.h_cwf,
        .amn_capacity=ncb,.q_capacity=ncb,.cwf_capacity=nca,.h_capacity=ncc,
        .accepted_window=&x.window,.accepted_native_k_index=&x.accepted_k,
        .diagnostics=&x.diagnostics};
    bind=(OMXP1G2FreshHSKSBind){.manifest=r->identity,.session=s,.ks_at_k=&x.ks,
        .n_cwf=nc,.outputs=&x.cwf,.s_match_tol=r->s_match_tol,
        .relative_residual_tol=r->relative_residual_tol};
    st=omx_p1g2_fresh_hs_ks_bind_separate(&bind,1e-8,&x.physical);
    if(st!=OMX_OK){
#ifdef OMX_PRODUCTION_BUILD
        fprintf(stderr,"KS/CWF error: native=%zu stage=HS_CWF_binding status=%d\n",r->native_id,(int)st);
#endif
        OMX_FAILURE_DIAG("KS_OWNER_FAILURE native=%zu stage=HS_CWF_binding status=%d\n",r->native_id,(int)st);goto done;
    }
#ifdef OMX_PRODUCTION_BUILD
    if(r->covariant_group){
        st=omx_covariant_projector(n,nc,x.energy,x.window,x.weights,x.c,x.q,
            x.amn,r->max_g_work_bytes);
        if(st!=OMX_OK){
            fprintf(stderr,"COVARIANT projector error: native=%zu status=%d\n",
                r->native_id,(int)st);goto done;
        }
    }
#endif
    x.view=(OMXP1G23FreshSourceViewInput){
        .session=s,.species_pao=r->species_pao,.n_species=r->n_species,
        .n_cwf=nc,.run_manifest_sha256=r->run_manifest_sha256,
        .pw_cutoff_ry=r->pw_cutoff_ry,.tile_g=r->tile_g,
        .max_g_work_bytes=r->max_g_work_bytes,
        .selected_band_ids0=x.selected_ids,.selected_ids_capacity=nb,
        .window_band_ids0=x.window_ids,.window_ids_capacity=nb,
        .t_window_cwf=x.t,.t_capacity=ncb};
    *out=x;
    /* Fix self references only after placing the owner at its final address. */
    out->cwf.accepted_window=&out->window;
    out->cwf.accepted_native_k_index=&out->accepted_k;
    out->cwf.diagnostics=&out->diagnostics;
    out->view.ks=&out->ks;out->view.cwf=&out->cwf;
    memset(&x,0,sizeof(x));
done:
    free(h);
    omx_p1g23_fresh_ks_owner_free(&x);
    return st;
}
