/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_owned_worker.h"
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_center_capture.h"
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <float.h>
#include <openssl/evp.h>
#endif
#include <stdint.h>
#include "omx_failure_diag.h"
#include "omx_p1g23_derived_target.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_capture_io.inc"
#endif

typedef struct {
    OMXP1G23DerivedTargetRequest request;
    const OMXP1G23FreshSourceViewInput *views;
    size_t begin,end,n2,nac;
    double complex *metric,*phi;
#ifndef OMX_PRODUCTION_BUILD
    OMXCapturePair *capture;
    const OMXP1G23OwnedWorker *owner;
#endif
} Provider;

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_capture_observer.inc"
#endif
static OMXStatus target(size_t k,const double complex **s,
                        const double complex **phi,void *opaque)
{
    Provider *p=opaque;
    size_t src;
    OMXStatus st;
    if(!p || !s || !phi || k>=p->request.full->geometry.view.points.n_full)
        return OMX_E_RANGE;
    src=p->request.full->geometry.view.map[k].source_irr_index;
    if(src<p->begin || src>=p->end)return OMX_E_RANGE;
    p->request.full_index=k;p->request.source=&p->views[src];
#ifndef OMX_PRODUCTION_BUILD
    if(p->capture){
        p->capture->latest_valid=0;
        st=omx_p1g23_derive_target_observed(&p->request,p->metric,p->n2,p->phi,p->nac,capture_target,p);
    }else
#endif
        st=omx_p1g23_derive_target(&p->request,p->metric,p->n2,p->phi,p->nac);
    if(st==OMX_OK){*s=p->metric;*phi=p->phi;}
    return st;
}
static void *array(size_t n,size_t bytes)
{
    if(!n||!bytes||n>SIZE_MAX/bytes)return NULL;
    return calloc(n,bytes);
}
void omx_p1g23_owned_result_free(OMXP1G23OwnedResult *o)
{
    if(!o)return;
    free(o->energy);free(o->start);free(o->count);free(o->t);
    free(o->u);free(o->centers);memset(o,0,sizeof(*o));
}
OMXStatus omx_p1g23_owned_worker_consume(
    const OMXP1G23FreshSourceViewInput *views,size_t ni,size_t begin,size_t end,
    const OMXP1G2FreshSCFSession *session,OMXP1G23FreshFullK *full,
    const OMXBasis *basis,const double (*centers)[3],size_t nc,
    double total_energy,void *context)
{
    OMXP1G23OwnedWorker *w=context;
    OMXP1G23OwnedResult o={0};
    OMXP1G23FreshFullKEvidence e={0};
    OMXP1G23SerialRequest r={0};
    OMXP1G23FreshSourceView *bound=NULL;
    OMXP1G2SourceKView *sv=NULL;
    OMXP1G2GWindowedRequest *requests=NULL;
    OMXP1G3SourceWindow *windows=NULL;
    Provider p={0};
#ifndef OMX_PRODUCTION_BUILD
    OMXCapturePair capture={0};
#endif
    const OMXP1G23FullKSource *v;
    double complex *metric=NULL,*phi=NULL,*guides=NULL;
    const double complex **metrics=NULL,**phis=NULL;
    size_t n,nb,nf,n2,nac,nc2,ne,nt,nu,ns,np,owned,q,rem,b,finish;
    OMXStatus st=OMX_E_RANGE;
    if(!w||!w->run||!w->selection||!w->result||!views||!session||
       !session->input||!session->fresh_scfout||!session->ao_guides||
       !full||!basis||!centers)return OMX_E_NULL;
    v=&full->geometry.view;n=session->input->n_ao;nb=session->n_gamma_band;
    nf=v->points.n_full;
    if(w->result->energy||w->result->start||w->result->count||
       w->result->t||w->result->u||w->result->centers||
       !w->run->nranks||w->rank>=w->run->nranks||
       !ni||begin>end||end>ni||ni!=v->points.n_irr||
       ni!=w->selection->n_respack_irr||!nf||!n||!nb||nb>n||
       !nc||nc>nb||nc!=v->n_cwf||basis->n_ao!=n||
       !w->selection->native_by_respack_irr||!v->openmx_native_by_irr||
       !isfinite(total_energy)||!w->run->source_sha256)return OMX_E_RANGE;
    q=ni/w->run->nranks;rem=ni%w->run->nranks;
    b=w->rank*q+(w->rank<rem?w->rank:rem);
    finish=b+q+(w->rank<rem);
    if(w->diagnostic_only ? (begin<b||end>finish||end-begin!=1) : (begin!=b||end!=finish))return OMX_E_GEOMETRY;
    owned=end-begin;
    if(omx_checked_multiply(n,n,&n2)!=OMX_OK||
       omx_checked_multiply(n,nc,&nac)!=OMX_OK||
       omx_checked_multiply(nc,nc,&nc2)!=OMX_OK||
       omx_checked_multiply(ni,nb,&ne)!=OMX_OK||
       omx_checked_multiply(ne,nc,&nt)!=OMX_OK||
       omx_checked_multiply(nf,nc2,&nu)!=OMX_OK||
       omx_checked_multiply(owned?owned:1,n2,&ns)!=OMX_OK||
       omx_checked_multiply(owned?owned:1,nac,&np)!=OMX_OK||
       session->guide_capacity<nac)return OMX_E_OVERFLOW;
    o=(OMXP1G23OwnedResult){.begin=begin,.end=end,.n_irr=ni,
        .n_full=nf,.n_band=nb,.n_cwf=nc,.total_energy_ha=total_energy};
    o.energy=array(ne,sizeof(*o.energy));o.start=array(ni,sizeof(*o.start));
    o.count=array(ni,sizeof(*o.count));o.t=array(nt,sizeof(*o.t));
    o.u=array(nu,sizeof(*o.u));o.centers=array(nc,sizeof(*o.centers));
    bound=array(ni,sizeof(*bound));sv=array(ni,sizeof(*sv));
    requests=array(ni,sizeof(*requests));windows=array(ni,sizeof(*windows));
    metric=array(ns,sizeof(*metric));phi=array(np,sizeof(*phi));
    guides=array(nac,sizeof(*guides));metrics=array(ni,sizeof(*metrics));
    phis=array(ni,sizeof(*phis));p.metric=array(n2,sizeof(*p.metric));
    p.phi=array(nac,sizeof(*p.phi));
    if(!o.energy||!o.start||!o.count||!o.t||!o.u||!o.centers||
       !bound||!sv||!requests||!windows||!metric||!phi||!guides||
       !metrics||!phis||!p.metric||!p.phi){st=OMX_E_MEMORY;goto done;}
    memcpy(o.centers,centers,nc*sizeof(*centers));
    for(size_t j=0;j<nac;++j)
        guides[j]=session->ao_guides[j].real+I*session->ao_guides[j].imag;
    for(size_t i=begin;i<end;++i){
        const OMXP1G23FreshSourceViewInput *f=&views[i];
        const OMXP1G2FreshKSAtK *ks=f->ks;
        const OMXP1G2FreshSCFKSOutputs *c=f->cwf;
        size_t local=i-begin;
        if(f->session!=session||!ks||!c||f->n_cwf!=nc||
           !f->run_manifest_sha256||strcmp(f->run_manifest_sha256,w->run->source_sha256)||
           ks->native_k_index!=w->selection->native_by_respack_irr[i]||
           ks->native_k_index!=v->openmx_native_by_irr[i]||
           !ks->raw_s||ks->raw_s_capacity<n2||!c->cwf_ao||c->cwf_capacity<nac){
            st=OMX_E_GEOMETRY;goto done;
        }
        st=omx_p1g23_fresh_source_view_bind(f,&bound[i]);
        if(st!=OMX_OK){OMX_FAILURE_DIAG("OWNED_FAILURE rank=%zu irr=%zu native=%zu stage=source_view status=%d\n",w->rank,i,ks->native_k_index,(int)st);goto done;}
        sv[i]=bound[i].source_view;requests[i]=bound[i].windowed;
        windows[i]=bound[i].source_window;
        o.start[i]=windows[i].n_excluded;o.count[i]=windows[i].n_window;
        memcpy(o.energy+i*nb,ks->energy_ha,nb*sizeof(*o.energy));
        memcpy(o.t+i*nb*nc,windows[i].t_window_cwf,o.count[i]*nc*sizeof(*o.t));
        metrics[i]=metric+local*n2;phis[i]=phi+local*nac;
        for(size_t j=0;j<n2;++j)
            metric[local*n2+j]=ks->raw_s[j].real+I*ks->raw_s[j].imag;
        for(size_t j=0;j<nac;++j)
            phi[local*nac+j]=c->cwf_ao[j].real+I*c->cwf_ao[j].imag;
    }
    p.views=views;p.begin=begin;p.end=end;p.n2=n2;p.nac=nac;
    p.request=(OMXP1G23DerivedTargetRequest){.full=full,.basis=basis,
        .tolerance=1e-8,.s_match_tol=1e-10,.relative_residual_tol=1e-7};
    e=(OMXP1G23FreshFullKEvidence){.basis=basis,.scf=session->fresh_scfout,
        .guides=guides,.source_cwf=phis,.source_metric=metrics,
        .n_irr=ni,.n_full=nf,.guide_capacity=nac,.cwf_capacity=nac,
        .metric_capacity=n2,.centers_bohr=centers,.centers_capacity=nc,
        .tolerance=1e-8,.target_provider=target,.target_context=&p};
#ifndef OMX_PRODUCTION_BUILD
    if(w->benchmark){
        if(w->diagnostic_only){st=OMX_E_RANGE;goto done;}
        st=omx_p1g23_fresh_fullk_check_owned_benchmark(full,&e,begin,end,o.u,nu);
    }else if(capture_enabled(w,views,begin,end)){
        const OMXCenterObserver observer={capture_ref,capture_failure,&p};
        p.capture=&capture;p.owner=w;
        st=omx_p1g23_fresh_fullk_check_owned_observed(full,&e,begin,end,o.u,nu,&observer);
        if(capture.broken&&!capture.attempted)OMX_FAILURE_DIAG("CENTER_CAPTURE_UNAVAILABLE native=0\n");
    }else
#endif
        st=omx_p1g23_fresh_fullk_check_owned(full,&e,begin,end,o.u,nu);
    if(st!=OMX_OK)goto done;
    r.points=&v->points;r.irreducible_g=full->g.irr_g;
    r.irreducible_g_capacity=full->g.n_irr;
    r.source_views=sv;r.source_view_count=ni;
    r.source_requests=requests;r.source_request_count=ni;
    r.source_windows=windows;r.source_window_count=ni;
    r.n_ks=nb;r.n_cwf=nc;
    r.source_index=(OMXP1G23SourceIndexMap){
        w->selection->native_by_respack_irr,ni,w->selection->n_openmx_native};
    if(w->diagnostic_only){
        OMX_FAILURE_DIAG("OWNED_DIAGNOSTIC_PHYSICS_PASS_NO_PW rank=%zu irr=%zu native=%zu\n",w->rank,begin,w->selection->native_by_respack_irr[begin]);
        st=OMX_OK;goto done;
    }
#ifdef OMX_PRODUCTION_BUILD
    {
        const double complex **units=array(nf,sizeof(*units));
        if(!units){st=OMX_E_MEMORY;goto done;}
        for(size_t k=0;k<nf;++k)units[k]=o.u+k*nc2;
        r.operations=v->operations;r.n_operations=v->n_operations;
        r.map=v->map;r.map_capacity=nf;
        r.full_g=full->g.full_g;r.full_g_capacity=full->g.n_full;
        r.unitaries_by_full_k=units;r.unitary_count=nf;
        st=omx_p1g23_production_shard_write(w->run,&r,w->rank);
        free(units);
    }
#else
    st=omx_p1g23_rank_shard_write(w->run,&r,w->rank);
#endif
    if(st!=OMX_OK)goto done;
    *w->result=o;memset(&o,0,sizeof(o));
done:
    omx_p1g23_owned_result_free(&o);
    free(bound);free(sv);free(requests);free(windows);
    free(metric);free(phi);free(guides);free(metrics);free(phis);
    free(p.metric);free(p.phi);
#ifndef OMX_PRODUCTION_BUILD
    omx_capture_pair_clear(&capture);
#endif
    return st;
}
