/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_hybrid_run.h"
#include "omx_failure_diag.h"
#include "omx_p1g23_accept_publish.h"
#include "omx_p1g23_run_metadata.h"
#if defined(OMX_ENABLE_ELPA2_DIRECT) && !defined(OMX_PRODUCTION_BUILD)
#include "omx_p1g23_elpa2_contract.h"
#endif
#include "omx_p1g23_native12_bundle.h"
#include "omx_private_scratch.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_covariant.h"
#include "omx_p1g3_source_ao_order.h"
#include "omx_bloch.h"
#include "omx_berry_centers.h"
#include <stdlib.h>
#include <string.h>
#endif
#include <limits.h>
#include <math.h>
#ifndef OMX_PRODUCTION_BUILD
#include <openssl/evp.h>
#endif
#include <sys/statvfs.h>

typedef struct {
    const OMXConfig *cfg;
    const OMXP1G23FreshRunManifest *manifest;
    const OMXP1G23FreshRunSelection *selection;
    const OMXInputOpenMX *input;
    const OMXInputSCFOUT *scf;
    const OMXInputCWF *cwf;
    OMXP1G23FreshFullK full;
    OMXP1G23ShardRun shards;
    OMXP1G23OwnedResult local;
    char *err;
    size_t cap;
    int diagnostic_only;
    int benchmark;
    size_t diagnostic_native;
} Work;

/* MPI errors are not recoverable as ordinary local errors; never enter
 * another collective on a broken communicator. */
static void mpi_check(MPI_Comm comm,int rc)
{
    if(rc!=MPI_SUCCESS){MPI_Abort(comm,1);abort();}
}
static OMXStatus all_status(MPI_Comm comm,OMXStatus s)
{
    int a=(int)s,b=0;
    mpi_check(comm,MPI_Allreduce(&a,&b,1,MPI_INT,MPI_MAX,comm));
    return (OMXStatus)b;
}
static void bcast_bytes(MPI_Comm comm,void *data,size_t n,int source)
{
    unsigned char *p=data;
    while(n){
        int chunk=n>1048576?1048576:(int)n;
        mpi_check(comm,MPI_Bcast(p,chunk,MPI_BYTE,source,comm));
        p+=chunk;n-=(size_t)chunk;
    }
}
static OMXStatus agree(MPI_Comm comm,const void *data,size_t n)
{
#ifdef OMX_PRODUCTION_BUILD
    unsigned char root[65536];
#else
    unsigned char root[65];
#endif
    if(n>sizeof(root))return OMX_E_RANGE;
    memcpy(root,data,n);bcast_bytes(comm,root,n,0);
    return all_status(comm,memcmp(root,data,n)?OMX_E_GEOMETRY:OMX_OK);
}
static void transfer(MPI_Comm comm,void *data,size_t n,int rank,int source)
{
    unsigned char *p=data;
    while(n){
        int chunk=n>1048576?1048576:(int)n;
        if(rank==source)mpi_check(comm,MPI_Send(p,chunk,MPI_BYTE,0,71,comm));
        else if(rank==0){
            MPI_Status status;int got;
            mpi_check(comm,MPI_Recv(p,chunk,MPI_BYTE,source,71,comm,&status));
            mpi_check(comm,MPI_Get_count(&status,MPI_BYTE,&got));
            if(got!=chunk){MPI_Abort(comm,1);abort();}
        }
        p+=chunk;n-=(size_t)chunk;
    }
}
#ifdef OMX_PRODUCTION_BUILD
/* Compare the same physical fields directly, in bounded blocks. Lengths are
 * agreed before the variable-size payload so every rank follows the same
 * collective sequence. No digest or full second geometry allocation. */
typedef struct {
    MPI_Comm comm;
    unsigned char data[65536];
    size_t used;
} GeometryCompare;

static OMXStatus geometry_flush(GeometryCompare *c)
{
    OMXStatus st=OMX_OK;
    if(c->used)st=agree(c->comm,c->data,c->used);
    c->used=0;
    return st;
}

static OMXStatus geometry_append(GeometryCompare *c,const void *data,size_t n)
{
    const unsigned char *p=data;
    while(n){
        size_t room=sizeof(c->data)-c->used;
        size_t take=n<room?n:room;
        memcpy(c->data+c->used,p,take);
        c->used+=take;p+=take;n-=take;
        if(c->used==sizeof(c->data)){
            OMXStatus st=geometry_flush(c);
            if(st!=OMX_OK)return st;
        }
    }
    return OMX_OK;
}

static OMXStatus geometry_agree(MPI_Comm comm,const Work *w)
{
    const OMXP1G23FullKSource *v=&w->full.geometry.view;
    const OMXSpglibResult *sp=&w->full.spatial;
    GeometryCompare c={.comm=comm};
    OMXStatus st;
    const size_t counts[]={v->points.n_irr,v->points.n_full,v->n_operations,
        v->n_cwf,sp->n_atom,sp->n_operations,w->selection->n_band,
        w->selection->selection.n_openmx_native};
    st=agree(comm,counts,sizeof(counts));
    if(st!=OMX_OK)return st;
#define ADD(ptr,n) do {st=geometry_append(&c,(ptr),(n));if(st!=OMX_OK)return st;} while(0)
#define FIELD(x) ADD(&(x),sizeof(x))
    for(size_t i=0;i<v->points.n_irr;++i)FIELD(w->full.g.irr_g[i].n_g);
    for(size_t i=0;i<v->points.n_full;++i)FIELD(w->full.g.full_g[i].n_g);
    st=geometry_flush(&c);if(st!=OMX_OK)return st;
    FIELD(v->points.n_irr);FIELD(v->points.n_full);FIELD(v->n_operations);
    FIELD(v->n_cwf);FIELD(sp->n_atom);FIELD(sp->n_operations);
    FIELD(sp->version_major);FIELD(sp->version_minor);FIELD(sp->version_micro);
    FIELD(w->selection->n_band);FIELD(w->selection->gamma_native_index0);
    FIELD(w->selection->selection.n_openmx_native);
    FIELD(w->manifest->covariant_berry);
    if(w->full.covariant){
        size_t n,bytes;
        st=agree(comm,&w->input->n_ao,sizeof(w->input->n_ao));
        if(st!=OMX_OK)return st;
        if(omx_checked_multiply(w->input->n_ao,v->n_cwf,&n)!=OMX_OK||
           omx_checked_multiply(n,sizeof(*w->manifest->covariant_guides),&bytes)!=OMX_OK)
            return OMX_E_OVERFLOW;
        ADD(w->manifest->covariant_guides,bytes);
    }
    for(size_t i=0;i<w->selection->selection.n_openmx_native;++i)
        ADD(w->selection->native_k_frac[i],sizeof(double[3]));
    for(size_t i=0;i<v->n_operations;++i){
        const OMXKSymmetry *op=&v->operations[i];
        ADD(op->reciprocal_rotation,sizeof(op->reciprocal_rotation));
        ADD(op->fractional_translation,sizeof(op->fractional_translation));
        FIELD(op->time_reversal);
    }
    for(size_t i=0;i<sp->n_operations;++i){
        ADD(sp->direct[i],sizeof(sp->direct[i]));
        ADD(sp->atom_map+i*sp->n_atom,sp->n_atom*sizeof(size_t));
    }
    for(size_t i=0;i<v->points.n_irr;++i){
        const OMXGList *g=&w->full.g.irr_g[i];
        FIELD(v->openmx_native_by_irr[i]);
        ADD(v->points.irreducible[i].fractional,sizeof(double[3]));
        FIELD(v->points.irreducible[i].weight);FIELD(g->n_g);
        ADD(g->g,g->n_g*sizeof(*g->g));
    }
    for(size_t i=0;i<v->points.n_full;++i){
        const OMXGList *g=&w->full.g.full_g[i];
        const OMXKMapEntry *m=&v->map[i];
        ADD(v->points.full[i].fractional,sizeof(double[3]));
        FIELD(v->points.full[i].weight);FIELD(m->full_index);
        FIELD(m->source_irr_index);FIELD(m->symmetry_index);
        ADD(m->bz_shift,sizeof(m->bz_shift));FIELD(g->n_g);
        ADD(g->g,g->n_g*sizeof(*g->g));
    }
#undef FIELD
#undef ADD
    return geometry_flush(&c);
}
#else
static OMXStatus geometry_digest(const Work *w,unsigned char hash[32])
{
    const OMXP1G23FullKSource *v=&w->full.geometry.view;
    const OMXSpglibResult *sp=&w->full.spatial;
    EVP_MD_CTX *ctx=EVP_MD_CTX_new();
    unsigned int len=0;
    int ok=ctx&&EVP_DigestInit_ex(ctx,EVP_sha256(),NULL)==1;
#define ADD(ptr,n) do{if(ok)ok=EVP_DigestUpdate(ctx,(ptr),(n))==1;}while(0)
#define FIELD(x) ADD(&(x),sizeof(x))
    FIELD(v->points.n_irr);FIELD(v->points.n_full);FIELD(v->n_operations);
    FIELD(v->n_cwf);FIELD(sp->n_atom);FIELD(sp->n_operations);
    FIELD(sp->version_major);FIELD(sp->version_minor);FIELD(sp->version_micro);
    FIELD(w->selection->n_band);FIELD(w->selection->gamma_native_index0);
    FIELD(w->selection->selection.n_openmx_native);
    for(size_t i=0;i<w->selection->selection.n_openmx_native;++i)
        ADD(w->selection->native_k_frac[i],sizeof(double[3]));
    for(size_t i=0;i<v->n_operations;++i){
        const OMXKSymmetry *op=&v->operations[i];
        ADD(op->reciprocal_rotation,sizeof(op->reciprocal_rotation));
        ADD(op->fractional_translation,sizeof(op->fractional_translation));
        FIELD(op->time_reversal);
    }
    for(size_t i=0;i<sp->n_operations;++i){
        ADD(sp->direct[i],sizeof(sp->direct[i]));
        ADD(sp->atom_map+i*sp->n_atom,sp->n_atom*sizeof(size_t));
    }
    for(size_t i=0;i<v->points.n_irr;++i){
        const OMXGList *g=&w->full.g.irr_g[i];
        FIELD(v->openmx_native_by_irr[i]);
        ADD(v->points.irreducible[i].fractional,sizeof(double[3]));
        FIELD(v->points.irreducible[i].weight);FIELD(g->n_g);
        ADD(g->g,g->n_g*sizeof(*g->g));
    }
    for(size_t i=0;i<v->points.n_full;++i){
        const OMXGList *g=&w->full.g.full_g[i];
        const OMXKMapEntry *m=&v->map[i];
        ADD(v->points.full[i].fractional,sizeof(double[3]));
        FIELD(v->points.full[i].weight);FIELD(m->full_index);
        FIELD(m->source_irr_index);FIELD(m->symmetry_index);
        ADD(m->bz_shift,sizeof(m->bz_shift));FIELD(g->n_g);
        ADD(g->g,g->n_g*sizeof(*g->g));
    }
#undef FIELD
#undef ADD
    if(ok)ok=EVP_DigestFinal_ex(ctx,hash,&len)==1&&len==32;
    EVP_MD_CTX_free(ctx);return ok?OMX_OK:OMX_E_RANGE;
}
#endif

static OMXStatus worker(size_t b,size_t e,int rank,void *ctx)
{
    Work *w=ctx;
    OMXP1G23OwnedWorker owner={&w->shards,&w->selection->selection,(size_t)rank,&w->local,w->diagnostic_only,w->benchmark};
    if(w->diagnostic_only){
        size_t i;
        for(i=b;i<e;++i)if(w->manifest->selected[i].native_k_index0==w->diagnostic_native)break;
        if(i==e)return OMX_OK;
        b=i;e=i+1;
        OMX_FAILURE_DIAG("DIAGNOSTIC_OWNER rank=%d irr=%zu native=%zu\n",rank,b,w->diagnostic_native);
    }
    return omx_p1g23_cli_prepare_owned(w->cfg,w->manifest,w->selection,
        w->input,w->scf,w->cwf,&w->full,w->shards.source_sha256,b,e,
        omx_p1g23_owned_worker_consume,&owner,w->err,w->cap);
}
static OMXStatus workers_done(int nranks,void *ctx)
{
    (void)nranks;(void)ctx;return OMX_OK;
}
/* Only rank zero receives other ranks' small metadata. All messages are
 * sent in fixed rank and field order; after a validation error root still
 * drains every message before sharing the failure status. */
#ifdef OMX_PRODUCTION_BUILD
/* T and U are already stored in the rank streams. Root only needs the
 * owned eigenvalues and common energy/center metadata. */
static OMXStatus collect(MPI_Comm comm,int rank,int nranks,Work *w,
    OMXP1G23OwnedResult *root)
{
    OMXP1G23OwnedResult *x=&w->local;
    size_t ni=w->full.g.n_irr,nf=w->full.g.n_full,nb=w->selection->n_band,
        nc=w->cwf->n_cwf,b=0,e=0,ne=0;
    double (*centers)[3]=NULL,energy=0;
    OMXStatus st=omx_p1g23_partition(ni,rank,nranks,&b,&e);
    if(st==OMX_OK && (x->begin!=b||x->end!=e||x->n_irr!=ni||
        x->n_full!=nf||x->n_band!=nb||x->n_cwf!=nc||
        !x->energy||!x->centers||!isfinite(x->total_energy_ha)))
        st=OMX_E_GEOMETRY;
    if(st==OMX_OK && (omx_checked_multiply(ni,nb,&ne)!=OMX_OK ||
        ne>SIZE_MAX/sizeof(double)||nc>SIZE_MAX/sizeof(double[3])))
        st=OMX_E_OVERFLOW;
    if(st==OMX_OK){
        centers=malloc(nc*sizeof(*centers));
        if(!centers)st=OMX_E_MEMORY;
    }
    if(st==OMX_OK && rank==0){
        root->n_irr=ni;root->n_full=nf;root->n_band=nb;root->n_cwf=nc;
        root->energy=calloc(ne,sizeof(*root->energy));
        root->centers=malloc(nc*sizeof(*root->centers));
        if(!root->energy||!root->centers)st=OMX_E_MEMORY;
    }
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    memcpy(centers,x->centers,nc*sizeof(*centers));
    energy=x->total_energy_ha;
    bcast_bytes(comm,centers,nc*sizeof(*centers),0);
    bcast_bytes(comm,&energy,sizeof(energy),0);
    if(!isfinite(energy)||energy!=x->total_energy_ha)st=OMX_E_GEOMETRY;
    for(size_t i=0;st==OMX_OK && i<nc;++i)
        for(size_t j=0;j<3;++j)
            if(!isfinite(centers[i][j])||centers[i][j]!=x->centers[i][j]){
                st=OMX_E_GEOMETRY;break;
            }
    for(size_t i=b;st==OMX_OK && i<e;++i)
        for(size_t j=0;j<nb;++j){
            double v=x->energy[i*nb+j];
            if(!isfinite(v)||(j&&v<x->energy[i*nb+j-1])){
                st=OMX_E_GEOMETRY;break;
            }
        }
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    if(rank==0){
        memcpy(root->centers,centers,nc*sizeof(*centers));
        root->total_energy_ha=energy;
        memcpy(root->energy+b*nb,x->energy+b*nb,(e-b)*nb*sizeof(double));
    }
    for(int r=1;r<nranks;++r){
        if(rank!=r&&rank!=0)continue;
        st=omx_p1g23_partition(ni,r,nranks,&b,&e);
        if(st!=OMX_OK){MPI_Abort(comm,1);abort();}
        transfer(comm,(rank==0?root->energy:x->energy)+b*nb,
            (e-b)*nb*sizeof(double),rank,r);
    }
done:
    free(centers);
    return st;
}
#else
static OMXStatus collect(MPI_Comm comm,int rank,int nranks,Work *w,
    OMXP1G23OwnedResult *root)
{
    OMXP1G23OwnedResult scratch={0},*x=&w->local;
    size_t ni=w->full.g.n_irr,nf=w->full.g.n_full,nb=w->selection->n_band,
        nc=w->cwf->n_cwf,next=0,b,e;
    OMXStatus st=OMX_OK;
    if(rank==0){
        st=omx_p1g23_metadata_alloc(ni,nf,nb,nc,root);
        if(st==OMX_OK)st=omx_p1g23_metadata_alloc(ni,nf,nb,nc,&scratch);
    }
    if(st==OMX_OK && (x->n_irr!=ni||x->n_full!=nf||x->n_band!=nb||
       x->n_cwf!=nc||!x->energy||!x->t||!x->u||!x->start||!x->count||!x->centers))
        st=OMX_E_GEOMETRY;
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    if(rank==0){
        memcpy(root->centers,x->centers,nc*sizeof(*x->centers));
        root->total_energy_ha=x->total_energy_ha;
        st=omx_p1g23_partition(ni,0,nranks,&b,&e);
        if(st==OMX_OK)st=omx_p1g23_metadata_merge(root,x,w->full.geometry.view.map,b,e,&next);
    }
    for(int r=1;r<nranks;++r){
        if(rank!=r&&rank!=0)continue;
        OMXP1G23OwnedResult *m=rank==0?&scratch:x;
        size_t header[6]={m->begin,m->end,m->n_irr,m->n_full,m->n_band,m->n_cwf};
        transfer(comm,header,sizeof(header),rank,r);
        transfer(comm,&m->total_energy_ha,sizeof(double),rank,r);
        transfer(comm,m->centers,nc*sizeof(*m->centers),rank,r);
        transfer(comm,m->start,ni*sizeof(*m->start),rank,r);
        transfer(comm,m->count,ni*sizeof(*m->count),rank,r);
        transfer(comm,m->energy,ni*nb*sizeof(*m->energy),rank,r);
        transfer(comm,m->t,ni*nb*nc*sizeof(*m->t),rank,r);
        transfer(comm,m->u,nf*nc*nc*sizeof(*m->u),rank,r);
        if(rank==0&&st==OMX_OK){
            if(header[2]!=ni||header[3]!=nf||header[4]!=nb||header[5]!=nc)
                st=OMX_E_GEOMETRY;
            else{
                scratch.begin=header[0];scratch.end=header[1];
                st=omx_p1g23_partition(ni,r,nranks,&b,&e);
                if(st==OMX_OK)st=omx_p1g23_metadata_merge(root,&scratch,
                    w->full.geometry.view.map,b,e,&next);
            }
        }
    }
    if(rank==0&&st==OMX_OK&&next!=ni)st=OMX_E_GEOMETRY;
    st=all_status(comm,st);
done:
    omx_p1g23_owned_result_free(&scratch);
    return st;
}

#endif
#ifdef OMX_PRODUCTION_BUILD
static OMXStatus covariant_berry_centers(Work *w,FILE *wan,double (*centers)[3]);
#endif
static OMXStatus finish_root(Work *w,const OMXP1G23OwnedResult *m,
    OMXP1G23Private12 *out,FILE **expected)
{
    const OMXP1G23FullKSource *v=&w->full.geometry.view;
    OMXP1G23SerialRequest s={0};OMXP1G23FreshNative12Run r={0};
    OMXP1G23NativeMetadata meta={0};
    OMXP1G3SourceWindow *windows=NULL;
    const double complex **u=NULL;
    size_t *gi=NULL,*gf=NULL,ci=0,cf=0,cm=0;
    size_t ni=m->n_irr,nf=m->n_full,nb=m->n_band,nc=m->n_cwf;
#ifdef OMX_PRODUCTION_BUILD
    double (*new_centers)[3]=NULL;
#endif
    OMXStatus st=OMX_E_MEMORY;
#ifndef OMX_PRODUCTION_BUILD
    windows=calloc(ni,sizeof(*windows));u=calloc(nf,sizeof(*u));
    gi=calloc(ni,sizeof(*gi));gf=calloc(nf,sizeof(*gf));
    if(!windows||!u||!gi||!gf)goto done;
    for(size_t i=0;i<ni;++i){
        windows[i]=(OMXP1G3SourceWindow){m->start[i],m->count[i],
            m->t+i*nb*nc,m->count[i]*nc};
        gi[i]=w->full.g.irr_g[i].n_g;
    }
    for(size_t i=0;i<nf;++i){u[i]=m->u+i*nc*nc;gf[i]=w->full.g.full_g[i].n_g;}
#endif
    meta=(OMXP1G23NativeMetadata){.scf=w->scf,.kpoints=&v->points,
        .eigen_ha=m->energy,.eigen_capacity=ni*nb,.n_band=nb,.n_cwf=nc,
        .centers_bohr=(const double (*)[3])m->centers,.centers_capacity=nc,
        .pw_cutoff_ry=2*w->cfg->wavefunctions.pw_cutoff_ha,
        .fermi_ha=w->scf->chemical_potential_ha,.total_energy_ha=m->total_energy_ha,
        .completed_irr=&cm};
    s=(OMXP1G23SerialRequest){.points=&v->points,.operations=v->operations,
        .n_operations=v->n_operations,.map=v->map,.map_capacity=nf,
        .irreducible_g=w->full.g.irr_g,.irreducible_g_capacity=ni,
        .full_g=w->full.g.full_g,.full_g_capacity=nf,
        .unitaries_by_full_k=u,.unitary_count=nf,.source_windows=windows,
        .source_window_count=ni,.n_ks=nb,.n_cwf=nc,
        .completed_irr=&ci,.completed_full=&cf,
        .source_index={v->openmx_native_by_irr,ni,w->selection->selection.n_openmx_native}};
    st=omx_p1g23_native12_validate_spatial(&s,&w->full.spatial,1e-9);
    if(st!=OMX_OK)goto done;
#ifndef OMX_PRODUCTION_BUILD
    if(!w->manifest->production){
        st=omx_p1g23_reader_expectations_metadata(&w->full,w->scf,nb,m->energy,m->start,
            m->count,meta.pw_cutoff_ry,ni,meta.centers_bohr,nc,m->total_energy_ha,expected);
        if(st!=OMX_OK)goto done;
    }
#else
    (void)expected;
#endif
    st=omx_p1g23_private12_open(w->cfg->output.directory,out);
    if(st!=OMX_OK)goto done;
    st=omx_p1g23_private12_bind(out,&r,&meta);if(st!=OMX_OK)goto done;
    s.private_wfn=r.private_wfn;s.private_kg=r.private_kg;s.private_nkm=r.private_nkm;
    s.private_wan=r.private_wan;s.private_umat=r.private_umat;s.private_nsnb=r.private_nsnb;
    st=omx_spglib_write_respack_symmetry(&w->full.spatial,r.private_symmetry,96,1e-9);
    if(st!=OMX_OK)goto done;
#ifdef OMX_PRODUCTION_BUILD
    st=omx_p1g23_production_shards_merge(&w->shards,&s);
#else
    st=omx_p1g23_rank_shards_finish(&w->shards,&s);
#endif
    if(st!=OMX_OK)goto done;
#ifdef OMX_PRODUCTION_BUILD
    if(w->manifest->covariant_berry){
        if(nc>SIZE_MAX/sizeof(*new_centers)){st=OMX_E_OVERFLOW;goto done;}
        new_centers=calloc(nc,sizeof(*new_centers));
        if(!new_centers){st=OMX_E_MEMORY;goto done;}
        st=covariant_berry_centers(w,r.private_wan,new_centers);
        if(st!=OMX_OK)goto done;
        meta.centers_bohr=(const double (*)[3])new_centers;
    }
#endif
    st=omx_p1g23_write_native_metadata(&meta);if(st!=OMX_OK)goto done;
    if(ci!=ni||cf!=nf||cm!=ni){st=OMX_E_GEOMETRY;goto done;}
#ifdef OMX_PRODUCTION_BUILD
    st=omx_p1g23_private12_close_written(out);
#else
    st=omx_p1g23_private12_finish(out,gi,ni,nb,gf,nf,nc);
#endif
done:
    free(windows);free(u);free(gi);free(gf);
#ifdef OMX_PRODUCTION_BUILD
    free(new_centers);
#endif
    return st;
}
static OMXStatus capacity_and_destination(const Work *w)
{
    struct statvfs fs;
    struct stat sb;
    char parent[PATH_MAX],resolved[PATH_MAX],scratch[PATH_MAX],*slash;
    const char *dest=w->cfg->output.directory;
    long double bytes;
    if(!dest||dest[0]!='/'||strlen(dest)>=sizeof(parent))return OMX_E_RANGE;
    if(lstat(dest,&sb)==0)return OMX_E_DUPLICATE;
    if(errno!=ENOENT)return OMX_E_RANGE;
    strcpy(parent,dest);slash=strrchr(parent,'/');
    if(!slash||!slash[1]||slash==parent)return OMX_E_RANGE;
    *slash=0;
    if(!realpath(parent,resolved)||strcmp(parent,resolved)||
       stat(parent,&sb)!=0||sb.st_uid!=geteuid()||(sb.st_mode&022)||
       !omx_scratch_directory(scratch))return OMX_E_RANGE;
    if(!strcmp(parent,"/tmp")||!strncmp(parent,"/tmp/",5)||
       !strcmp(parent,"/var/tmp")||!strncmp(parent,"/var/tmp/",9)||
       !strcmp(parent,"/dev/shm")||!strncmp(parent,"/dev/shm/",9))return OMX_E_RANGE;
    /* Conservative combined output/shards/expectations bound. Site quota
     * and aggregate RSS must additionally be reviewed before submission. */
    bytes=4.L*(w->full.g.total_irr_g*(16.L*w->selection->n_band+64.L)+
        w->full.g.total_full_g*(16.L*w->cwf->n_cwf+64.L))+67108864.L;
    if(statvfs(parent,&fs)!=0||bytes>(long double)fs.f_bavail*fs.f_frsize||
       statvfs(scratch,&fs)!=0||bytes>(long double)fs.f_bavail*fs.f_frsize)
        return OMX_E_CAPACITY;
    printf("HYBRID_DISK_PREFLIGHT conservative_bytes=%.0Lf\n",bytes);
    return OMX_OK;
}

#ifdef OMX_PRODUCTION_BUILD
static OMXStatus covariant_basis(const Work *w,OMXBasis *out,OMXOrbital **owned)
{
    const OMXInputOpenMX *input=w->input;
    size_t n=input->n_ao,ns=input->n_species;
    OMXOrbital *orb=NULL;
    const char **refs=NULL;
    OMXStatus st=OMX_E_RANGE;
    if(!n||!ns||n>SIZE_MAX/sizeof(*orb)||ns>SIZE_MAX/sizeof(*refs))
        return st;
    orb=calloc(n,sizeof(*orb));refs=calloc(ns,sizeof(*refs));
    if(!orb||!refs){st=OMX_E_MEMORY;goto done;}
    for(size_t i=0;i<ns;++i){
        char path[4096];
        int len=snprintf(path,sizeof(path),"%s/%s.pao",
            w->cfg->input.pao_directory,input->species[i].pao_stem);
        if(len<0||(size_t)len>=sizeof(path))goto done;
        for(size_t j=0;j<w->manifest->n_pao;++j)
            if(!strcmp(path,w->manifest->pao[j].path)){
                refs[i]=w->manifest->pao[j].sha256;break;
            }
        if(!refs[i])goto done;
    }
    st=omx_p1g3_fill_source_ao_order(input,w->scf,refs,ns,orb,n);
    if(st!=OMX_OK)goto done;
    OMXBasis basis={input->n_atom,n,input->ao_offsets,input->n_atom+1,orb,n};
    *out=basis;*owned=orb;orb=NULL;
done:
    free(orb);free(refs);
    return st;
}
static OMXStatus covariant_berry_centers(Work *w,FILE *wan,double (*centers)[3])
{
    OMXBasis basis={0};OMXOrbital *owned=NULL;
    size_t limit,nc=w->cwf->n_cwf;
    OMXStatus st;
    if(omx_checked_multiply(w->cfg->parallel.memory_limit_mib_per_rank,1048576,&limit)!=OMX_OK)
        return OMX_E_OVERFLOW;
    st=omx_berry_centers_pw(w->manifest->production_mmn.path,w->cwf,w->scf,
        &w->full.geometry.view.points,w->full.g.full_g,wan,centers,nc,limit,w->err,w->cap);
    if(st!=OMX_OK)return st;
    st=covariant_basis(w,&basis,&owned);
    if(st==OMX_OK)st=omx_covariant_check_centers(w->scf,&w->full.crystal,&basis,
        &w->full.spatial,w->manifest->covariant_guides,nc,w->cwf->mp_grid,
        (const double (*)[3])centers,1e-8,limit);
    free(owned);
    if(st!=OMX_OK){
        if(w->err&&w->cap)snprintf(w->err,w->cap,"Covariant Berry centers incompatible with native symmetry representation");
        return st;
    }
    printf("COVARIANT_BERRY full_k=%zu n_cwf=%zu source=generated_PW\n",
        w->cwf->n_k,nc);
    return OMX_OK;
}

static OMXStatus covariant_working_hs(const Work *w,OMXCovariantHS *out)
{
    OMXBasis basis={0};OMXOrbital *owned=NULL;
    OMXStatus st=covariant_basis(w,&basis,&owned);
    if(st==OMX_OK)st=omx_covariant_average(w->scf,&w->full.crystal,&basis,
        &w->full.spatial,1e-8,out);
    free(owned);return st;
}
static OMXStatus covariant_gamma(const Work *w,OMXP1G23FreshRunSelection *selection)
{
    OMXBasis basis={0};OMXOrbital *owned=NULL;
    OMXInputComplex *h=NULL,*s=NULL;
    size_t n2,limit;
    OMXStatus st=covariant_basis(w,&basis,&owned);
    if(st!=OMX_OK)goto done;
    if(omx_checked_multiply(basis.n_ao,basis.n_ao,&n2)!=OMX_OK||
       n2>SIZE_MAX/sizeof(*h)||
       omx_checked_multiply(w->cfg->parallel.memory_limit_mib_per_rank,1048576,&limit)!=OMX_OK){
        st=OMX_E_OVERFLOW;goto done;
    }
    h=calloc(n2,sizeof(*h));s=calloc(n2,sizeof(*s));
    if(!h||!s){st=OMX_E_MEMORY;goto done;}
    OMXBlochBuild b={.scf=w->scf,.h_k=h,.s_k=s,.h_capacity=n2,.s_capacity=n2};
    OMXBlochDiagnostics d={0};
    st=omx_bloch_build(&b,&d);
    if(st==OMX_OK)st=omx_covariant_multiplets(w->scf,&w->full.crystal,
        &basis,&w->full.spatial,b.k_frac,h,s,selection->gamma_c,
        selection->gamma_energy_ha,limit);
done:
    free(h);free(s);free(owned);return st;
}
#endif

static OMXStatus hybrid_execute_impl(MPI_Comm comm,
    const OMXConfig *cfg,const OMXP1G23FreshFileRef *config_pin,
    const OMXP1G23FreshRunManifest *m,OMXP1G23FreshRunSelection *s,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXStatus local,OMXP1G23Private12 *output,FILE **expected,char *err,size_t cap,
    int diagnostic_only,size_t diagnostic_native,int benchmark)
{
    Work w={.cfg=cfg,.manifest=m,.selection=s,.input=input,.scf=scf,.cwf=cwf,.err=err,.cap=cap,
        .diagnostic_only=diagnostic_only,.diagnostic_native=diagnostic_native,.benchmark=benchmark};
    OMXP1G23OwnedResult root={0};
#ifdef OMX_PRODUCTION_BUILD
    OMXCovariantHS cov={0};
    OMXConfig work_cfg;
#endif
    int rank,nranks;size_t n2;
    char dir[PATH_MAX]={0};
#ifndef OMX_PRODUCTION_BUILD
    unsigned char hash[32];
#endif
    OMXStatus st;
#ifdef OMX_PRODUCTION_BUILD
    const int production=1;
    if(local==OMX_OK && (!m||!m->production||diagnostic_only||benchmark))
        local=OMX_E_UNSUPPORTED;
#else
    const int production=0;
    if(local==OMX_OK && m&&m->production)local=OMX_E_UNSUPPORTED;
#endif
    mpi_check(comm,MPI_Comm_rank(comm,&rank));mpi_check(comm,MPI_Comm_size(comm,&nranks));
    if(local==OMX_OK && (!cfg||!config_pin||!m||!s||!input||!scf||!cwf||
        (!diagnostic_only&&(!output||(!production&&!expected)))||!omx_p1g23_manifest_generated(m)||
        (!production&&!cfg->output.verify_native_reader)||
        cfg->output.overwrite||!s->gamma_c||!s->gamma_energy_ha||
        input->n_atom>SIZE_MAX/48||
        omx_checked_multiply(s->n_band,s->n_band,&n2)!=OMX_OK||
        n2>SIZE_MAX/sizeof(*s->gamma_c)))local=OMX_E_RANGE;
    st=all_status(comm,local);if(st!=OMX_OK)goto done;
    st=agree(comm,config_pin->sha256,65);if(st!=OMX_OK)goto done;
    st=agree(comm,omx_p1g23_run_id(m),65);if(st!=OMX_OK)goto done;
    st=agree(comm,&diagnostic_only,sizeof(diagnostic_only));if(st!=OMX_OK)goto done;
    st=agree(comm,&benchmark,sizeof(benchmark));if(st!=OMX_OK)goto done;
    if(benchmark&&diagnostic_only){st=OMX_E_RANGE;goto done;}
    if(diagnostic_only){
        size_t hits=0;
        st=agree(comm,&diagnostic_native,sizeof(diagnostic_native));if(st!=OMX_OK)goto done;
        for(size_t i=0;i<m->n_selected;++i)if(m->selected[i].native_k_index0==diagnostic_native)++hits;
        st=all_status(comm,hits==1?OMX_OK:OMX_E_GEOMETRY);if(st!=OMX_OK)goto done;
    }
    const OMXSpglibResult *selected_spatial=NULL;
#ifdef OMX_PRODUCTION_BUILD
    if(m->covariant_group.n_operations)selected_spatial=&m->covariant_group;
#endif
    st=omx_p1g23_fresh_fullk_prepare_policy(input,scf,cwf,&s->selection,
        (const double (*)[3])s->native_k_frac,s->selection.n_openmx_native,
        m->spglib.path,m->symprec_bohr,m->include_time_reversal,
        2*cfg->wavefunctions.pw_cutoff_ha,48*input->n_atom,(size_t)301*301*301,cfg->kpoints.symmetry_source,selected_spatial,&w.full);
    if(st==OMX_OK && w.full.identity_plus_time_reversal && benchmark)st=OMX_E_UNSUPPORTED;
#ifdef OMX_PRODUCTION_BUILD
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    st=geometry_agree(comm,&w);if(st!=OMX_OK)goto done;
#else
    if(st==OMX_OK)st=geometry_digest(&w,hash);
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    st=agree(comm,hash,32);if(st!=OMX_OK)goto done;
#endif
    OMXP1G23KSBackend backend=omx_p1g23_manifest_backend(m);
    st=agree(comm,&backend,sizeof(backend));if(st!=OMX_OK)goto done;
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
        st=agree(comm,m->solver_contract.sha256,65);if(st!=OMX_OK)goto done;
    }
#ifndef OMX_PRODUCTION_BUILD
    if(!production){
        OMXP1G23RunMetadata receipt={0};
        st=omx_p1g23_run_metadata_read_bound(m,&receipt);
        if(st==OMX_OK)st=omx_p1g23_run_metadata_check_spglib(&receipt,&w.full.spatial);
        st=all_status(comm,st);if(st!=OMX_OK)goto done;
    }
#endif
#ifdef OMX_PRODUCTION_BUILD
    if(w.full.covariant){
        size_t bytes=0, guide_elements=0, guide_bytes=0, mib=0;
        if(omx_checked_multiply(scf->n_coeff,2*sizeof(double),&bytes)!=OMX_OK||
           omx_checked_multiply(input->n_ao,cwf->n_cwf,&guide_elements)!=OMX_OK||
           omx_checked_multiply(guide_elements,sizeof(*m->covariant_guides),&guide_bytes)!=OMX_OK||
           guide_bytes>SIZE_MAX-bytes)
            st=OMX_E_OVERFLOW;
        else{
            bytes+=guide_bytes;
            mib=bytes/1048576+(bytes%1048576!=0);
            if(mib>=cfg->parallel.memory_limit_mib_per_rank)st=OMX_E_CAPACITY;
            else st=covariant_working_hs(&w,&cov);
        }
        st=all_status(comm,st);
        if(st!=OMX_OK){
            if(rank==0)fprintf(stderr,"COVARIANT H/S preparation failed: %d\n",(int)st);
            goto done;
        }
        if(rank==0)printf("COVARIANT operations=%zu representatives=%zu max_dH_Ha=%.12g max_dS=%.12g\n",
            w.full.spatial.n_operations,m->n_selected,cov.max_delta_h,cov.max_delta_s);
        work_cfg=*cfg;
        work_cfg.parallel.memory_limit_mib_per_rank-=mib;
        w.cfg=cfg=&work_cfg;
        w.full.covariant_raw=scf;
        w.scf=scf=&cov.scf;
    }
#endif
    if(rank==0){
        st=omx_p1g23_fresh_gamma_solve(m,cfg,scf,s);
#ifdef OMX_PRODUCTION_BUILD
        if(st==OMX_OK&&w.full.covariant)st=covariant_gamma(&w,s);
#endif
    }
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    bcast_bytes(comm,&s->gamma_cache,sizeof(s->gamma_cache),0);
    st=all_status(comm,omx_p1g23_fresh_gamma_check(m,s));if(st!=OMX_OK)goto done;
    bcast_bytes(comm,s->gamma_energy_ha,s->n_band*sizeof(double),0);
    bcast_bytes(comm,s->gamma_c,n2*sizeof(*s->gamma_c),0);
    if(rank==0&&!diagnostic_only){
        st=capacity_and_destination(&w);
        if(st==OMX_OK&&(!omx_scratch_template(dir,sizeof(dir),"p1g23-hybrid-XXXXXX")||
                       !mkdtemp(dir)))st=OMX_E_RANGE;
    }
    st=all_status(comm,st);if(st!=OMX_OK)goto done;
    bcast_bytes(comm,dir,sizeof(dir),0);
    w.shards=(OMXP1G23ShardRun){dir,omx_p1g23_run_id(m),config_pin->sha256,(size_t)nranks};
    st=omx_p1g23_mpi_dispatch(comm,m->n_selected,w.shards.source_sha256,OMX_OK,
        worker,workers_done,&w);
    if(st!=OMX_OK)goto done;
#if defined(OMX_ENABLE_ELPA2_DIRECT) && !defined(OMX_PRODUCTION_BUILD)
    if(backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
        st=all_status(comm,omx_p1g23_elpa2_contract_verify(m));
        if(st!=OMX_OK)goto done;
    }
#endif
#ifndef OMX_PRODUCTION_BUILD
    if(!production && diagnostic_only){
        if(rank==0){
            st=omx_p1g23_fresh_run_manifest_recheck(m,1);
            if(st==OMX_OK)st=omx_p1g23_fresh_file_ref_verify(config_pin);
        }
        st=all_status(comm,st);
        if(rank==0&&st==OMX_OK)printf("P1G23_DIAGNOSTIC_PHYSICS_PASS_NO_PW native=%zu\n",diagnostic_native);
        goto done;
    }
#endif
    st=collect(comm,rank,nranks,&w,&root);if(st!=OMX_OK)goto done;
    if(rank==0){
#ifndef OMX_PRODUCTION_BUILD
        if(!production){
            st=omx_p1g23_fresh_run_manifest_recheck(m,1);
            if(st==OMX_OK)st=omx_p1g23_fresh_file_ref_verify(config_pin);
        }
#endif
        if(st==OMX_OK)st=finish_root(&w,&root,output,expected);
        if(st==OMX_OK)printf(benchmark?"BENCHMARK_NATIVE12_MERGED_NOT_READY ranks=%d\n":"P1G23_HYBRID_NATIVE12_MERGED_NOT_PUBLISHED ranks=%d\n",nranks);
    }
    st=all_status(comm,st);
done:
#ifdef OMX_PRODUCTION_BUILD
    if(rank==0&&dir[0]&&w.shards.nranks)omx_p1g23_production_shards_discard(&w.shards);
#else
    if(rank==0&&dir[0])fprintf(stderr,"HYBRID_PRIVATE_SHARDS %s status=%d\n",dir,(int)st);
#endif
    omx_p1g23_owned_result_free(&root);omx_p1g23_owned_result_free(&w.local);
    omx_p1g23_fresh_fullk_free(&w.full);
#ifdef OMX_PRODUCTION_BUILD
    omx_covariant_free(&cov);
#endif
    return st;
}

OMXStatus omx_p1g23_hybrid_execute(MPI_Comm comm,
    const OMXConfig *cfg,const OMXP1G23FreshFileRef *config_pin,
    const OMXP1G23FreshRunManifest *m,OMXP1G23FreshRunSelection *s,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXStatus local,OMXP1G23Private12 *output,FILE **expected,char *err,size_t cap)
{
    return hybrid_execute_impl(comm,cfg,config_pin,m,s,input,scf,cwf,local,output,expected,err,cap,0,0,0);
}
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_hybrid_entry.inc"
#endif
