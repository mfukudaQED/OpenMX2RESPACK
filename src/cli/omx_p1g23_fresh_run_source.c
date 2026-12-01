/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#include "omx_p1g23_fresh_run_source.h"

#include "omx_p1g2_native_k_index.h"
#include "omx_p1g2_fresh_native_ks_binary.h"
#ifdef OMX_ENABLE_LAPACK_DIRECT
#include "omx_ks_lapack_optin.h"
#include "omx_bloch.h"
#endif
#ifdef OMX_PRODUCTION_BUILD
#include "omx_p1g3_spglib.h"
#include "omx_covariant.h"
#include <omp.h>
#endif

#include <math.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static OMXStatus reject(OMXStatus code,char *error,size_t capacity,
                        const char *reason)
{
    if (error && capacity) (void)snprintf(error,capacity,
                                         "fresh source: %s",reason);
    return code;
}

void omx_p1g23_fresh_run_source_free(OMXP1G23FreshRunSelection *value)
{
    if (!value) return;
    omx_p1g23_native12_selection_free(&value->selection);
    free(value->native_k_frac);
    free(value->gamma_energy_ha);
    free(value->gamma_c);
    memset(value,0,sizeof(*value));
}

static int same_path(const char *a,const char *b)
{
    return a && b && strcmp(a,b)==0;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_ks_files.inc"
#endif

/* v6's native root is a direct child of one actual calculation
 * directory. Reject a manifest that mixes otherwise valid run files.
 * Canonical directory membership is only a necessary condition;
 * it does not certify the executed ELF or physical KS/CWF gauge. */
static int path_parent(const char *path,char parent[PATH_MAX])
{
    char *slash;
    if(!path || !realpath(path,parent))return 0;
    slash=strrchr(parent,'/');
    if(!slash || slash==parent)return 0;
    *slash='\0';
    return 1;
}

static int in_same_run(const OMXP1G23FreshRunManifest *m)
{
    char root[PATH_MAX],p[PATH_MAX],q[PATH_MAX],r[PATH_MAX],native_root[PATH_MAX]={0};
    const OMXP1G23FreshFileRef *direct[]={&m->input,&m->source_out,
        &m->cwf_amn,&m->cwf_eig,&m->cwf_win};
    size_t i;
    if(!path_parent(m->scfout.path,root))return 0;
    for(i=0;i<sizeof(direct)/sizeof(direct[0]);++i)
        if(!path_parent(direct[i]->path,p) || strcmp(root,p))return 0;
    if(m->production && m->auto_metadata &&
       (!path_parent(m->ks_source.path,p) || strcmp(root,p)))return 0;
    if(m->production && m->production_mmn.path &&
       (!path_parent(m->production_mmn.path,p) || strcmp(root,p)))return 0;
    if(omx_p1g23_manifest_generated(m))return 1;
    for(i=0;i<=m->n_selected;++i) {
        const OMXP1G23FreshKFileSet *set=
            i<m->n_selected?&m->selected[i]:&m->gamma;
        if(!path_parent(set->meta.path,p) ||
           !path_parent(set->evec.path,q) || strcmp(p,q) ||
           !path_parent(set->eigen_ha.path,q) || strcmp(p,q) ||
           !path_parent(p,q) || !path_parent(q,r) || strcmp(root,r))
            return 0;
        if(i==0) memcpy(native_root,q,strlen(q)+1);
        else if(strcmp(native_root,q)) return 0;
    }
    return 1;
}

static OMXStatus check_pao(const OMXP1G23FreshRunManifest *m,
                           const OMXConfig *c,const OMXInputOpenMX *input)
{
    size_t i,j;
    char path[4096];
    if ((!m->production && m->n_pao!=input->n_species) ||
        (m->production && (!m->n_pao || m->n_pao>input->n_species)))
        return OMX_E_GEOMETRY;
    for (i=0;i<input->n_species;++i) {
        int n;
        int matches=0;
        if (!input->species[i].pao_stem) return OMX_E_NULL;
        n=snprintf(path,sizeof(path),"%s/%s.pao",
                   c->input.pao_directory,input->species[i].pao_stem);
        if (n<=0 || (size_t)n>=sizeof(path)) return OMX_E_CAPACITY;
        for (j=0;j<m->n_pao;++j)
            if (same_path(path,m->pao[j].path)) ++matches;
        if (matches!=1) return OMX_E_GEOMETRY;
    }
    return OMX_OK;
}

#ifdef OMX_ENABLE_LAPACK_DIRECT
/* Bind rounded native coordinates to the explicit WIN list first.
 * Periodic images are equivalent, but a rounded source row must have
 * exactly one match and two native rows must never claim the same row.
 * The pinned OpenMX/RESPACK mesh adapter still requires its uniform grid;
 * an arbitrary non-mesh list is not silently certified for native output. */
static OMXStatus recover_coords(const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    OMXP1G23FreshRunSelection *s,size_t count)
{
    const double printed_tol=5.01e-6,win_tol=1e-8;
    OMXStatus st=OMX_E_GEOMETRY;
    unsigned char *used=NULL;
    size_t i,j,d;
    if(!input || !cwf || !s || !s->native_k_frac || !cwf->k_frac)
        return OMX_E_NULL;
    if(!count || count>cwf->n_k)return OMX_E_RANGE;
    for(d=0;d<3;++d)
        if(!input->kgrid[d] || input->kgrid[d]>90000)return OMX_E_UNSUPPORTED;
    used=calloc(cwf->n_k,sizeof(*used));
    if(!used)return OMX_E_MEMORY;
    for(j=0;j<cwf->n_k;++j)for(d=0;d<3;++d){
        if(!isfinite(cwf->k_frac[j][d]) || fabs(cwf->k_frac[j][d])>1.0)
            goto done;
    }
    for(i=0;i<count;++i){
        size_t found=SIZE_MAX;
        for(d=0;d<3;++d){
            if(!isfinite(s->native_k_frac[i][d]) ||
                fabs(s->native_k_frac[i][d])>1.0)goto done;
        }
        for(j=0;j<cwf->n_k;++j){
            for(d=0;d<3;++d){
                double x=s->native_k_frac[i][d]-cwf->k_frac[j][d];
                if(fabs(x-nearbyint(x))>printed_tol)break;
            }
            if(d!=3)continue;
            if(found!=SIZE_MAX)goto done;
            found=j;
        }
        if(found==SIZE_MAX || used[found])goto done;
        used[found]=1;
        for(d=0;d<3;++d){
            double v=s->native_k_frac[i][d],w=cwf->k_frac[found][d];
            double grid=(double)input->kgrid[d];
            double exact=round((w+nearbyint(v-w))*grid)/grid;
            if(fabs(exact-v)>printed_tol ||
                fabs(exact-w-nearbyint(exact-w))>win_tol)goto done;
            s->native_k_frac[i][d]=exact;
        }
    }
    st=OMX_OK;
done:
    free(used);
    return st;
}
static OMXStatus gamma_identity(const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s,OMXELPA2Source *x)
{
    if(!m || !s || !x || !s->native_k_frac ||
       m->gamma_native_index0>=m->n_native)return OMX_E_RANGE;
    memcpy(x->input_sha256,m->input.sha256,65);
    memcpy(x->scfout_sha256,m->scfout.sha256,65);
    if(m->backend==OMX_P1G23_KS_OPENMX_ELPA2_V3)
        memcpy(x->contract_sha256,m->solver_contract.sha256,65);
    x->native_k0=m->gamma_native_index0;
    memcpy(x->k_frac,s->native_k_frac[x->native_k0],sizeof(x->k_frac));
    return OMX_OK;
}
static OMXStatus solve_gamma(const OMXP1G23FreshRunManifest *m,const OMXConfig *cfg,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *s,size_t n)
{
    OMXInputComplex *h=NULL,*metric=NULL;
    size_t *ids=NULL,n2,i,limit=0,live=0;
    OMXStatus st=OMX_E_MEMORY;
    OMXELPA2Source src={0},expected={0};
    OMXP1G23KSDispatchDiagnostics diag={.backend=OMX_P1G23_KS_FILE_V1};
    OMXP1G23KSBackend backend=omx_p1g23_manifest_backend(m);
    if(!scf || scf->n_ao!=n || scf->spin!=0 || s->gamma_cache.valid ||
       omx_checked_multiply(n,n,&n2)!=OMX_OK || n2>SIZE_MAX/sizeof(*h))return OMX_E_RANGE;
    if(!s->gamma_c)s->gamma_c=calloc(n2,sizeof(*s->gamma_c));
    h=calloc(n2,sizeof(*h));metric=calloc(n2,sizeof(*metric));
    ids=calloc(n,sizeof(*ids));
    if(!h||!metric||!ids||!s->gamma_c)goto done;
    OMXBlochBuild b={.scf=scf,.h_k=h,.s_k=metric,.h_capacity=n2,.s_capacity=n2};
    OMXBlochDiagnostics bd={0};
    st=omx_bloch_build(&b,&bd);if(st!=OMX_OK)goto done;
    for(i=0;i<n;++i)ids[i]=i;
    st=gamma_identity(m,s,&expected);if(st!=OMX_OK)goto done;
    OMXP1G23FreshFileRef dat={.path=cfg->input.openmx_input},sf={.path=cfg->input.scfout};
    memcpy(dat.sha256,m->input.sha256,65);memcpy(sf.sha256,m->scfout.sha256,65);
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
#ifndef OMX_PRODUCTION_BUILD
        st=omx_p1g23_fresh_file_ref_verify(&dat);if(st!=OMX_OK)goto done;
        st=omx_p1g23_fresh_file_ref_verify(&sf);if(st!=OMX_OK)goto done;
        st=omx_p1g23_fresh_file_ref_verify(&m->solver_contract);if(st!=OMX_OK)goto done;
#endif
        if(omx_checked_multiply(cfg->parallel.memory_limit_mib_per_rank,1048576,&limit)!=OMX_OK){
            st=OMX_E_OVERFLOW;goto done;
        }
        st=omx_p1g23_solver_live_bytes(n,n,1,&live);if(st!=OMX_OK)goto done;
        memcpy(src.contract_sha256,m->solver_contract.sha256,65);
    }
    memcpy(src.input_sha256,dat.sha256,65);memcpy(src.scfout_sha256,sf.sha256,65);
    src.native_k0=s->gamma_native_index0;
    memcpy(src.k_frac,b.k_frac,sizeof(src.k_frac));
    OMXP1G23KSDispatchRequest r={.backend=backend,.rank_limit_bytes=limit,.live_bytes=live,
        .full={.n_ao=n,.h_raw=h,.s_raw=metric,.h_capacity=n2,.s_capacity=n2,
        .band_ids0=ids,.ids_capacity=n,.source=&src,.expected_source=&expected,
        .c_ao_band=s->gamma_c,.c_capacity=n2,.energy_ha=s->gamma_energy_ha,
        .energy_capacity=n,.work_limit_bytes=limit,
#ifdef OMX_PRODUCTION_BUILD
        .requested_threads=omp_get_max_threads()
#else
        .requested_threads=4
#endif
        }};
    st=omx_p1g23_ks_dispatch(&r,&diag);
    if(st!=OMX_OK)goto done;
    if(m->production || m->reviewed_manifest.path){
        st=omx_p1g23_gamma_cache_set(&s->gamma_cache,&diag,omx_p1g23_run_id(m),n);
        if(st!=OMX_OK)goto done;
    }else if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){st=OMX_E_GEOMETRY;goto done;}
#ifndef OMX_PRODUCTION_BUILD
    if(backend==OMX_P1G23_KS_ZHEGVD_V2)
        printf("LAPACK_GAMMA_RAW_GRAM %.12g RAW_RESIDUAL %.12g HERM_GRAM %.12g HERM_RESIDUAL %.12g\n",
            diag.lapack.raw_orth_max,diag.lapack.raw_residual_upper_max,
            diag.lapack.hermitian_orth_max,diag.lapack.hermitian_residual_upper_max);
    else printf("ELPA2_GAMMA_RAW_GRAM %.12g RAW_RESIDUAL %.12g NBLK %d TEAM %d WORK %zu LIVE %zu\n",
            diag.elpa2.raw_s_gram,diag.elpa2.raw_residual,diag.elpa2.nblk,
            diag.elpa2.observed_team,diag.elpa2.explicit_workspace_bytes,live);
#endif
done:
    free(h);free(metric);free(ids);return st;
}
#endif

static OMXStatus bind_impl(
    const OMXP1G23FreshRunManifest *m, const OMXConfig *c,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *out,char *error,size_t capacity,int defer_gamma)
{
    OMXP1G23FreshRunSelection staged={0};
#ifndef OMX_PRODUCTION_BUILD
    OMXP1G2FreshNativeKSFiles gamma_files={0};
#endif
    OMXInputComplex *gamma_c=NULL;
    OMXStatus st;
    size_t verified=0,i,j,na,nc;
    double printed[3];
    if (error && capacity) error[0]='\0';
    if (!m || !c || !input || !cwf || !out) return OMX_E_NULL;
    if(omx_p1g23_manifest_backend(m)==(OMXP1G23KSBackend)-1)return OMX_E_UNSUPPORTED;
    if (out->selection.native_by_respack_irr || out->native_k_frac ||
        out->gamma_energy_ha) return OMX_E_RANGE;
    na=input->n_ao;nc=cwf->n_cwf;
#ifndef OMX_ENABLE_LAPACK_DIRECT
    (void)scf;(void)defer_gamma;
    if(omx_p1g23_manifest_generated(m))return OMX_E_UNSUPPORTED;
#else
    if(omx_p1g23_manifest_generated(m) && !scf)return OMX_E_NULL;
#endif
    if (!na || !nc || nc>na || !m->n_native || !m->n_selected ||
        !m->selected || m->n_native>SIZE_MAX/sizeof(*staged.native_k_frac) ||
        m->n_selected>SIZE_MAX/sizeof(size_t) ||
        na>SIZE_MAX/na || na>SIZE_MAX/sizeof(*gamma_c))
        return reject(OMX_E_RANGE,error,capacity,
                      "source dimensions or manifest missing");
    if (!same_path(c->input.openmx_input,m->input.path) ||
        !same_path(c->input.scfout,m->scfout.path) ||
        !same_path(c->input.cwf_amn,m->cwf_amn.path) ||
        !same_path(c->input.cwf_eig,m->cwf_eig.path) ||
        !same_path(c->input.cwf_win,m->cwf_win.path) ||
        (!m->auto_metadata && !same_path(c->input.cwf_metadata,m->cwf_meta.path)))
        return reject(OMX_E_GEOMETRY,error,capacity,
                      "manifest is not the selected config source");
    if(!in_same_run(m)) return reject(OMX_E_GEOMETRY,error,capacity,
        "candidate files mix canonical calculation directories");
    st=check_pao(m,c,input);
    if (st!=OMX_OK)
        return reject(st,error,capacity,
                      "PAO file pins do not match OpenMX species");
    st=omx_p1g2_native_k_index_from_source_out(
        m->source_out.path,0,&verified,printed,error,capacity);
    if (st!=OMX_OK)return st;
    if (verified!=m->n_native)
        return reject(OMX_E_GEOMETRY,error,capacity,
                      "producer native k domain differs from manifest");
    staged.native_k_frac=calloc(m->n_native,sizeof(*staged.native_k_frac));
    staged.selection.native_by_respack_irr=
        calloc(m->n_selected,sizeof(size_t));
    staged.gamma_energy_ha=calloc(na,sizeof(double));
    gamma_c=calloc(na*na,sizeof(*gamma_c));
    if (!staged.native_k_frac ||
        !staged.selection.native_by_respack_irr ||
        !staged.gamma_energy_ha || !gamma_c) {
        st=OMX_E_MEMORY;goto done;
    }
    st=omx_p1g2_native_k_coords_from_source_out(
        m->source_out.path,m->n_native,
        (double *)staged.native_k_frac,3*m->n_native,
        error,capacity);
    if (st!=OMX_OK)goto done;
#ifdef OMX_ENABLE_LAPACK_DIRECT
    if(omx_p1g23_manifest_generated(m)){
        st=recover_coords(input,cwf,&staged,m->n_native);
        if(st!=OMX_OK)goto done;
        for(i=0;i<m->n_selected;++i){
            size_t id=m->selected[i].native_k_index0;
            if(id>=m->n_native){st=OMX_E_RANGE;goto done;}
            staged.selection.native_by_respack_irr[i]=id;
        }
        if(m->gamma_native_index0>=m->n_native){st=OMX_E_RANGE;goto done;}
        for(j=0;j<3;++j)if(staged.native_k_frac[m->gamma_native_index0][j]!=0){
            st=OMX_E_GEOMETRY;goto done;
        }
        staged.gamma_native_index0=m->gamma_native_index0;
        if(defer_gamma){
            staged.gamma_c=gamma_c;gamma_c=NULL;
        }else{
            st=solve_gamma(m,c,scf,&staged,na);if(st!=OMX_OK)goto done;
        }
        goto selected_ready;
    }
#endif
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_ks_bind.inc"
#else
    st=OMX_E_UNSUPPORTED;goto done;
#endif
 #ifdef OMX_ENABLE_LAPACK_DIRECT
selected_ready:
#endif
    staged.selection.n_openmx_native=m->n_native;
    staged.selection.n_respack_irr=m->n_selected;
    staged.gamma_native_index0=m->gamma_native_index0;
    staged.n_band=na;
    *out=staged;
    st=OMX_OK;
done:
    free(gamma_c);
    if (st!=OMX_OK) omx_p1g23_fresh_run_source_free(&staged);
    return st;
}

OMXStatus omx_p1g23_fresh_run_source_bind(
    const OMXP1G23FreshRunManifest *m,const OMXConfig *c,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    OMXP1G23FreshRunSelection *out,char *error,size_t cap)
{
    if(m && omx_p1g23_manifest_generated(m))return OMX_E_UNSUPPORTED;
    return bind_impl(m,c,input,cwf,NULL,out,error,cap,0);
}
OMXStatus omx_p1g23_fresh_run_source_bind_lapack(
    const OMXP1G23FreshRunManifest *m,const OMXConfig *c,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *out,char *error,size_t cap)
{
    if(!m || omx_p1g23_manifest_backend(m)!=OMX_P1G23_KS_ZHEGVD_V2)return OMX_E_UNSUPPORTED;
    return bind_impl(m,c,input,cwf,scf,out,error,cap,0);
}

OMXStatus omx_p1g23_fresh_run_source_bind_deferred_gamma(
    const OMXP1G23FreshRunManifest *m,const OMXConfig *c,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *out,char *error,size_t cap)
{
    if(!m || !omx_p1g23_manifest_generated(m))return OMX_E_UNSUPPORTED;
    return bind_impl(m,c,input,cwf,scf,out,error,cap,1);
}

OMXStatus omx_p1g23_fresh_gamma_solve(const OMXP1G23FreshRunManifest *m,
    const OMXConfig *cfg,const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *s)
{
#ifdef OMX_ENABLE_LAPACK_DIRECT
    if(!m || !cfg || !scf || !s || !s->gamma_c || !s->gamma_energy_ha ||
       (!m->production && !m->reviewed_manifest.path) || !omx_p1g23_manifest_generated(m))
        return OMX_E_RANGE;
    return solve_gamma(m,cfg,scf,s,s->n_band);
#else
    (void)m;(void)cfg;(void)scf;(void)s;return OMX_E_UNSUPPORTED;
#endif
}
OMXStatus omx_p1g23_fresh_gamma_check(const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s)
{
#ifdef OMX_ENABLE_LAPACK_DIRECT
    OMXELPA2Source x={0};
    OMXStatus st=gamma_identity(m,s,&x);
    if(st!=OMX_OK)return st;
    return omx_p1g23_gamma_cache_check(&s->gamma_cache,
        omx_p1g23_manifest_backend(m),&x,omx_p1g23_run_id(m),s->n_band);
#else
    (void)m;(void)s;return OMX_E_UNSUPPORTED;
#endif
}

/* Choose the first OpenMX native point in each spatial/TR orbit.
 * The existing full-k geometry builder independently enforces complete
 * mesh coverage and the native RESPACK record order. */
OMXStatus omx_p1g23_production_select(OMXP1G23FreshRunManifest *m,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    int tr_only,int covariant,char *err,size_t cap)
{
#if defined(OMX_PRODUCTION_BUILD) && defined(OMX_ENABLE_LAPACK_DIRECT)
    OMXP1G23FreshRunSelection tmp={0};
    OMXCrystal crystal={0};
    OMXSpglibResult spatial={0};
    double (*frac)[3]=NULL;
    size_t *species=NULL,nsel=0,gamma=SIZE_MAX,native=m?m->n_native:0;
    unsigned char *covered=NULL;
    OMXP1G23FreshKFileSet *selected=NULL;
    OMXStatus st=OMX_E_RANGE;
    if(!m || !m->production || !input || !scf || !cwf || !m->spglib.path ||
       m->selected || !native || native>SIZE_MAX/sizeof(*selected) ||
       native>SIZE_MAX/sizeof(*tmp.native_k_frac) || input->n_atom>SIZE_MAX/48)
        return OMX_E_RANGE;
    tmp.native_k_frac=calloc(native,sizeof(*tmp.native_k_frac));
    covered=calloc(native,1);
    selected=calloc(native,sizeof(*selected));
    if(!tmp.native_k_frac||!covered||!selected){st=OMX_E_MEMORY;goto done;}
    st=omx_p1g2_native_k_coords_from_source_out(m->source_out.path,native,
        (double *)tmp.native_k_frac,3*native,err,cap);
    if(st!=OMX_OK)goto done;
    st=recover_coords(input,cwf,&tmp,native);
    if(st!=OMX_OK)goto done;
    if(covariant){
        st=omx_covariant_copy_group(&m->covariant_group,&spatial);
        if(st!=OMX_OK)goto done;
    }else if(!tr_only){
        st=omx_spglib_crystal_from_openmx(input,scf,&crystal,&frac,&species);
        if(st!=OMX_OK)goto done;
        OMXSpglibRequest sp={&crystal,m->spglib.path,m->symprec_bohr,48*input->n_atom};
        st=omx_spglib_discover(&sp,&spatial);
        if(st!=OMX_OK)goto done;
    }
    for(size_t i=0;i<native;++i){
        const double *q=tmp.native_k_frac[i];
        if(q[0]==0.0 && q[1]==0.0 && q[2]==0.0){
            if(gamma!=SIZE_MAX){st=OMX_E_DUPLICATE;goto done;}
            gamma=i;
        }
        if(tr_only){
            selected[nsel++].native_k_index0=i;
            continue;
        }
        if(covered[i])continue;
        selected[nsel++].native_k_index0=i;
        covered[i]=1;
        for(size_t op=0;op<spatial.n_operations;++op){
            double rotated[3]={0};
            for(size_t d=0;d<3;++d)for(size_t a=0;a<3;++a)
                rotated[d]+=spatial.operations[op].reciprocal_rotation[d][a]*q[a];
            for(size_t j=i+1;j<native;++j){
                if(covered[j])continue;
                for(int sign=-1;sign<=1;sign+=2){
                    size_t d=0;
                    for(;d<3;++d){
                        double delta=sign*rotated[d]-tmp.native_k_frac[j][d];
                        if(fabs(delta-nearbyint(delta))>1e-8)break;
                    }
                    if(d==3){covered[j]=1;break;}
                }
            }
        }
    }
    if(gamma==SIZE_MAX||!nsel){st=OMX_E_GEOMETRY;goto done;}
    m->selected=selected;selected=NULL;
    m->n_selected=nsel;m->gamma_native_index0=gamma;
    st=OMX_OK;
done:
    omx_spglib_free(&spatial);free(frac);free(species);
    free(tmp.native_k_frac);free(covered);free(selected);
    return st;
#else
    (void)m;(void)input;(void)scf;(void)cwf;(void)tr_only;(void)covariant;(void)err;(void)cap;
    return OMX_E_UNSUPPORTED;
#endif
}
