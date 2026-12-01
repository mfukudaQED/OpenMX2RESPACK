/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_center_capture.h"
#include "omx_failure_diag.h"
#include "omx_p1g2_fresh_hs_ks_manifest.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double complex z(OMXInputComplex a){return a.real+I*a.imag;}
static OMXInputComplex pair(double complex a)
{return (OMXInputComplex){creal(a),cimag(a)};}

/* Diagnostic only: the AO covariance defect is independent of KS gauge.
 * Compute A^dagger M_t A - M_s^(*) without altering any accepted arrays. */
static double covariance(size_t n,const double complex *a,
    const OMXInputComplex *target,const OMXInputComplex *source,int tr,
    double complex *scratch)
{
    double worst=0;
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
        double complex x=0;
        for(size_t l=0;l<n;++l)x+=z(target[i*n+l])*a[l*n+j];
        scratch[i*n+j]=x;
    }
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
        double complex x=0,y=z(source[i*n+j]);
        for(size_t l=0;l<n;++l)x+=conj(a[l*n+i])*scratch[l*n+j];
        double d=cabs(x-(tr?conj(y):y));
        if(!isfinite(d))return NAN;
        worst=fmax(worst,d);
    }
    return worst;
}

static void covariance_failure(const OMXP1G2FreshSCFSession *s,
    const OMXP1G2FreshKSAtK *ks,size_t n,size_t k,const double complex *a,
    const OMXInputComplex *h,const OMXInputComplex *st,int tr)
{
    if(!omx_failure_diag_enabled())return;
    OMXInputComplex *hs=calloc(n*n,sizeof(*hs)),*ss=calloc(n*n,sizeof(*ss));
    double complex *tmp=calloc(n*n,sizeof(*tmp));
    if(hs&&ss&&tmp){
        OMXBlochBuild b={.scf=s->fresh_scfout,.h_k=hs,.s_k=ss,
            .h_capacity=n*n,.s_capacity=n*n};
        OMXBlochDiagnostics diag={0};
        memcpy(b.k_frac,ks->k_frac,sizeof(b.k_frac));
        if(omx_bloch_build(&b,&diag)==OMX_OK){
            double dh=covariance(n,a,h,hs,tr,tmp);
            double ds=covariance(n,a,st,ss,tr,tmp);
            OMX_FAILURE_DIAG("TARGET_COVARIANCE native=%zu full=%zu H_Ha=%.17g S=%.17g\n",ks->native_k_index,k,dh,ds);
        }
    }
    free(hs);free(ss);free(tmp);
}

OMXStatus omx_p1g23_derive_target_observed(
    const OMXP1G23DerivedTargetRequest *r,
    double complex *metric,size_t metric_capacity,
    double complex *phi,size_t phi_capacity, OMXCenterTargetObserver observer,void *context)
{
    const OMXP1G23FullKSource *v;
    const OMXP1G2FreshSCFSession *s;
    const OMXP1G2FreshKSAtK *ks;
    OMXSpglibKMap map={0};
    OMXP1G3SpglibGuideRequest guide={0};
    OMXP1G2FreshSCFSession derived={0};
    OMXP1G2FreshKSAtK target={0};
    OMXP1G2FreshKSManifest id={0};
    OMXP1G2FreshHSKSBind bind={0};
    OMXP1G2TransportResidualDiagnostics diag={0};
    OMXP1G2FreshSCFKSOutputs cwf={0};
    OMXP1G2FreshKSCWFDiagnostics cd={0};
    OMXBandWindow window={0};
    OMXBlochBuild build={0};
    OMXBlochDiagnostics bd={0};
    OMXInputComplex *h=NULL,*st=NULL,*ct=NULL,*amn=NULL,*q=NULL,*pt=NULL,*hc=NULL;
    double complex *ss=NULL,*ts=NULL,*g=NULL,*a=NULL,*u=NULL;
    double *w=NULL;
    double coord[1][3];
    size_t n,nb,nc,n2,nab,nac,nbc,ncc,i,j,l,src,k,accepted=SIZE_MAX;
    int tr;
    OMXStatus status=OMX_E_RANGE;
    if(!r || !r->full || !r->basis || !r->source || !metric || !phi)
        return OMX_E_NULL;
    s=r->source->session;ks=r->source->ks;v=&r->full->geometry.view;
    if(!s || !ks || !s->input || !s->fresh_scfout || !s->ao_guides ||
       !ks->raw_s || !ks->ks_c || !ks->energy_ha || !v->map ||
       !v->operations || !v->openmx_native_by_irr || !v->points.full ||
       !v->points.irreducible || r->full_index>=v->points.n_full)
        return OMX_E_NULL;
    k=r->full_index;src=v->map[k].source_irr_index;
    if(src>=v->points.n_irr || v->map[k].symmetry_index>=v->n_operations ||
       ks->native_k_index!=v->openmx_native_by_irr[src] ||
       !isfinite(r->tolerance) || r->tolerance<=0 || r->tolerance>1e-6 ||
       !isfinite(r->s_match_tol) || r->s_match_tol<=0 ||
       !isfinite(r->relative_residual_tol) || r->relative_residual_tol<=0)
        return OMX_E_GEOMETRY;
    n=ks->n_ao;nb=ks->n_band;nc=r->source->n_cwf;
    if(!n || n!=s->input->n_ao || n!=r->basis->n_ao || !nb || nb!=n ||
       !nc || nc>nb || nc!=v->n_cwf || nb!=s->n_gamma_band ||
       omx_checked_multiply(n,n,&n2)!=OMX_OK ||
       omx_checked_multiply(n,nb,&nab)!=OMX_OK ||
       omx_checked_multiply(n,nc,&nac)!=OMX_OK ||
       omx_checked_multiply(nb,nc,&nbc)!=OMX_OK ||
       omx_checked_multiply(nc,nc,&ncc)!=OMX_OK ||
       n2>SIZE_MAX/sizeof(double complex))return OMX_E_RANGE;
    if(metric_capacity<n2 || phi_capacity<nac || ks->raw_s_capacity<n2 ||
       ks->ks_capacity<nab || ks->energy_capacity<nb || s->guide_capacity<nac)
        return OMX_E_CAPACITY;
    for(i=0;i<3;++i)
        if(ks->k_frac[i]!=v->points.irreducible[src].fractional[i])
            return OMX_E_GEOMETRY;
    h=calloc(n2,sizeof(*h));st=calloc(n2,sizeof(*st));ct=calloc(nab,sizeof(*ct));
    amn=calloc(nbc,sizeof(*amn));q=calloc(nbc,sizeof(*q));pt=calloc(nac,sizeof(*pt));
    hc=calloc(ncc,sizeof(*hc));w=calloc(nb,sizeof(*w));
    ss=calloc(n2,sizeof(*ss));ts=calloc(n2,sizeof(*ts));g=calloc(nac,sizeof(*g));
    a=calloc(n2,sizeof(*a));u=calloc(ncc,sizeof(*u));
    if(!h || !st || !ct || !amn || !q || !pt || !hc || !w ||
       !ss || !ts || !g || !a || !u){status=OMX_E_MEMORY;goto done;}
    build=(OMXBlochBuild){.scf=s->fresh_scfout,.h_k=h,.s_k=st,
        .h_capacity=n2,.s_capacity=n2};
    memcpy(build.k_frac,v->points.full[k].fractional,sizeof(build.k_frac));
    status=omx_bloch_build(&build,&bd);
    if(status!=OMX_OK)goto done;
    for(i=0;i<n2;++i){ss[i]=z(ks->raw_s[i]);ts[i]=z(st[i]);}
    for(i=0;i<nac;++i)g[i]=z(s->ao_guides[i]);
    map=(OMXSpglibKMap){v->points,v->operations,v->map,v->full_to_irr,v->n_operations};
    guide.context=(OMXP1G3SpglibCWFContext){&r->full->spatial,&map,
        &r->full->crystal,k,r->tolerance};
    guide.basis=r->basis;guide.scf=s->fresh_scfout;guide.n_cwf=nc;
    guide.guide_source=g;guide.guide_target=g;
    guide.metric_source=ss;guide.metric_target=ts;
    guide.ao_action=a;guide.ao_action_capacity=n2;guide.guide_u=u;guide.guide_u_capacity=ncc;
    status=omx_p1g3_spglib_derive_guide_u(&guide);
    if(status!=OMX_OK){OMX_FAILURE_DIAG("TARGET_FAILURE native=%zu full=%zu stage=guide_action status=%d\n",ks->native_k_index,k,(int)status);goto done;}
    tr=v->operations[v->map[k].symmetry_index].time_reversal;
    for(i=0;i<n;++i)for(j=0;j<nb;++j){
        double complex value=0;
        for(l=0;l<n;++l){
            double complex c=z(ks->ks_c[l*nb+j]);
            value+=a[i*n+l]*(tr?conj(c):c);
        }
        ct[i*nb+j]=pair(value);
    }
#ifdef OMX_PRODUCTION_BUILD
    if(r->full->covariant&&!observer){
        const OMXP1G2FreshSCFKSOutputs *source=r->source->cwf;
        if(!source||!source->cwf_ao||source->cwf_capacity<nac){
            status=OMX_E_RANGE;goto done;
        }
        if(bd.max_h_hermiticity>1e-8||bd.max_s_hermiticity>1e-8){
            status=OMX_E_GEOMETRY;goto done;
        }
        double defect=covariance(n,a,st,ks->raw_s,tr,ss);
        if(!isfinite(defect)||defect>r->tolerance){
            status=OMX_E_GEOMETRY;goto done;
        }
        status=omx_ks_design_residuals(h,st,ct,ks->energy_ha,n,nb,0,0,
            r->relative_residual_tol,&diag);
        if(status!=OMX_OK)goto done;
        /* Q_t = A K(Q_s) U_g: no second polar factorization.
         * The existing full-k consumer checks metric normalization and
         * the center convention before native output. */
        for(i=0;i<n;++i)for(j=0;j<nc;++j){
            double complex value=0;
            for(l=0;l<n;++l){
                double complex c=z(source->cwf_ao[l*nc+j]);
                value+=a[i*n+l]*(tr?conj(c):c);
            }
            pt[i*nc+j]=pair(value);
        }
        for(i=0;i<n;++i)for(j=0;j<nc;++j){
            double complex value=0;
            for(l=0;l<nc;++l)value+=z(pt[i*nc+l])*u[l*nc+j];
            if(!isfinite(creal(value))||!isfinite(cimag(value))){
                status=OMX_E_NONFINITE;goto done;
            }
            phi[i*nc+j]=value;
        }
        memcpy(metric,ts,n2*sizeof(*metric));
        status=OMX_OK;goto done;
    }
#endif
    /* A local one-target view of the source session, not a native ID or
     * a new producer assertion. The same gamma, window, and SHA remain. */
    memcpy(coord[0],build.k_frac,sizeof(coord[0]));
    derived=*s;derived.source_k_frac=(const double (*)[3])coord;
    derived.n_k=derived.k_capacity=1;
    target=*ks;target.native_k_index=0;target.raw_s=st;target.ks_c=ct;
    target.raw_s_capacity=n2;target.ks_capacity=nab;
    memcpy(target.k_frac,coord[0],sizeof(target.k_frac));
    id=(OMXP1G2FreshKSManifest){1,s->fresh_dat_sha256,s->fresh_scfout_sha256,
        s->fresh_ks_source_sha256,n,nb,1,s->fresh_scfout->chemical_potential_ha};
    cwf=(OMXP1G2FreshSCFKSOutputs){.window_weights=w,.weights_capacity=nb,
        .weighted_amn=amn,.polar_q=q,.cwf_ao=pt,.h_cwf=hc,
        .amn_capacity=nbc,.q_capacity=nbc,.cwf_capacity=nac,.h_capacity=ncc,
        .accepted_window=&window,.accepted_native_k_index=&accepted,.diagnostics=&cd};
    bind=(OMXP1G2FreshHSKSBind){&id,&derived,&target,nc,&cwf,
        r->s_match_tol,r->relative_residual_tol};
    status=omx_p1g2_fresh_hs_ks_bind_transport(&bind,1e-8,&diag);
    if(diag.n_band_checked
#ifdef OMX_PRODUCTION_BUILD
        && status!=OMX_OK
#endif
    ){
        /* A single summary per target, including strict-only excesses. */
        fprintf(stderr,"TARGET_RESIDUAL native=%zu irr=%zu full=%zu sym=%zu tr=%d "
            "norm_method=ENTRY_COMPONENT_LOWER_BOUND n_band=%zu "
            "H_lower=%.17Lg S_lower=%.17Lg r_design_upper=%.17Lg band0_design=%zu "
            "r_strict=%.17Lg band0_strict=%zu strict_exceed=%zu bound_status=%s bind_status=%d\n",
            ks->native_k_index,src,k,v->map[k].symmetry_index,tr,diag.n_band_checked,
            diag.h_norm_lower,diag.s_norm_lower,diag.max_design_upper,diag.worst_design_band0,
            diag.max_strict_residual,diag.worst_strict_band0,diag.strict_exceed_count,
            diag.norm_bound_inconclusive?"NORM_BOUND_INCONCLUSIVE":"BOUND_PASS",(int)status);
    }
    if(status!=OMX_OK){
#ifdef OMX_PRODUCTION_BUILD
        fprintf(stderr,"KS/CWF error: native=%zu full=%zu stage=transport status=%d\n",ks->native_k_index,k,(int)status);
#endif
        OMX_FAILURE_DIAG("TARGET_FAILURE native=%zu full=%zu stage=transported_KS_CWF status=%d\n",ks->native_k_index,k,(int)status);
        covariance_failure(s,ks,n,k,a,h,st,tr);goto done;
    }
    for(i=0;i<nac;++i)phi[i]=z(pt[i]);
    memcpy(metric,ts,n2*sizeof(*metric));
    if(observer){
        const OMXCenterTargetView view={r,h,st,ct,amn,q,pt,a,ks->energy_ha,w,n,nb,nc,window};
        observer(context,&view);
    }
done:
    free(h);free(st);free(ct);free(amn);free(q);free(pt);free(hc);free(w);
    free(ss);free(ts);free(g);free(a);free(u);
    return status;
}

OMXStatus omx_p1g23_derive_target(const OMXP1G23DerivedTargetRequest *r,
    double complex *metric,size_t metric_capacity,
    double complex *phi,size_t phi_capacity)
{
    return omx_p1g23_derive_target_observed(r,metric,metric_capacity,phi,phi_capacity,NULL,NULL);
}
