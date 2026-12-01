/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_center_capture.h"
#include "omx_failure_diag.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_covariant.h"
#endif
#include <math.h>
#include <stdlib.h>
#include <string.h>

void omx_p1g23_fresh_fullk_free(OMXP1G23FreshFullK *o)
{
    if(!o)return;
    free(o->u);free(o->u_by_k);free(o->centers_bohr);
    omx_p1g23_g_bundle_free(&o->g);
    omx_p1g23_fresh_geometry_free(&o->geometry);
    omx_spglib_free(&o->spatial);
    omx_spglib_free(&o->crystal_spatial);
    free(o->atom_frac);free(o->atom_species);
    memset(o,0,sizeof(*o));
}

OMXStatus omx_p1g23_fresh_fullk_prepare_policy(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    const OMXInputCWF *cwf,const OMXP1G23Native12SourceSelection *selection,
    const double (*native_k)[3],size_t native_capacity,
    const char *spglib_so,double symprec_bohr,int tr,double cutoff_ry,
    size_t max_operations,size_t max_g_per_k,const char *symmetry_source,
    const OMXSpglibResult *selected_spatial,OMXP1G23FreshFullK *out)
{
    OMXP1G23FreshFullK x={0};
    OMXSpglibRequest sp={0};
    OMXP1G23GRequest g={0};
    OMXStatus st;
    if(!out || !input || !scf || !cwf || !selection || !native_k || !spglib_so)
        return OMX_E_NULL;
    if(out->atom_frac || out->geometry.view.map || out->g.irr_g)
        return OMX_E_RANGE;
    /* The pinned official scalar GW reader always expands TR. */
    if(tr!=1)return OMX_E_UNSUPPORTED;
    x.identity_plus_time_reversal=symmetry_source &&
        !strcmp(symmetry_source,"identity_plus_time_reversal");
    if(x.identity_plus_time_reversal &&
       selection->n_respack_irr!=selection->n_openmx_native)return OMX_E_GEOMETRY;
    st=omx_spglib_crystal_from_openmx(input,scf,&x.crystal,&x.atom_frac,&x.atom_species);
    if(st!=OMX_OK)goto done;
    sp=(OMXSpglibRequest){&x.crystal,spglib_so,symprec_bohr,max_operations};
#ifdef OMX_PRODUCTION_BUILD
    x.covariant=symmetry_source&&!strcmp(symmetry_source,"covariant");
    if(x.covariant)st=omx_covariant_copy_group(selected_spatial,&x.spatial);
    else
#else
    (void)selected_spatial;
#endif
        st=omx_spglib_discover(&sp,&x.spatial);
    if(st!=OMX_OK)goto done;
    if(x.identity_plus_time_reversal){
        x.crystal_spatial=x.spatial;
        memset(&x.spatial,0,sizeof(x.spatial));
        st=omx_p1g23_identity_spatial(&x.crystal_spatial,&x.spatial);
        if(st!=OMX_OK)goto done;
        fprintf(stderr,"IDENTITY_TR_MODE crystal_ops=%zu physical_ops=%zu native=%zu\n",
                x.crystal_spatial.n_operations,x.spatial.n_operations,
                selection->n_openmx_native);
    }
    st=omx_p1g23_fresh_geometry_build(selection,native_k,native_capacity,
                                       cwf,&x.spatial,tr,&x.geometry);
    if(st!=OMX_OK)goto done;
    g=(OMXP1G23GRequest){&x.geometry.view,scf,cutoff_ry,max_g_per_k,1};
    st=omx_p1g23_build_g_bundle(&g,&x.g);
    if(st!=OMX_OK)goto done;
    *out=x;
    memset(&x,0,sizeof(x));
done:
    omx_p1g23_fresh_fullk_free(&x);
    return st;
}


OMXStatus omx_p1g23_identity_spatial(const OMXSpglibResult *d,OMXSpglibResult *out)
{
    OMXSpglibResult x={0};
    size_t found=0;
    if(!d||!out||!d->operations||!d->direct||!d->atom_map)return OMX_E_NULL;
    if(out->operations||out->direct||out->atom_map||!d->n_atom||
       !d->n_operations||d->n_operations>SIZE_MAX/d->n_atom||
       d->n_atom>SIZE_MAX/sizeof(size_t))return OMX_E_RANGE;
    for(size_t g=0;g<d->n_operations;++g){
        int same=!d->operations[g].time_reversal;
        for(size_t i=0;i<3;++i){
            if(d->operations[g].fractional_translation[i]!=0.0)same=0;
            for(size_t j=0;j<3;++j)
                if(d->direct[g][i][j]!=(i==j) ||
                   d->operations[g].reciprocal_rotation[i][j]!=(i==j))same=0;
        }
        if(!same)continue;
        for(size_t a=0;a<d->n_atom;++a)
            if(d->atom_map[g*d->n_atom+a]!=a)return OMX_E_GEOMETRY;
        ++found;
    }
    if(found!=1)return OMX_E_GEOMETRY;
    x.operations=calloc(1,sizeof(*x.operations));
    x.direct=calloc(1,sizeof(*x.direct));
    x.atom_map=calloc(d->n_atom,sizeof(*x.atom_map));
    if(!x.operations||!x.direct||!x.atom_map){omx_spglib_free(&x);return OMX_E_MEMORY;}
    x.n_operations=1;x.n_atom=d->n_atom;
    x.version_major=d->version_major;x.version_minor=d->version_minor;x.version_micro=d->version_micro;
    for(size_t i=0;i<3;++i){x.direct[0][i][i]=1;x.operations[0].reciprocal_rotation[i][i]=1;}
    for(size_t a=0;a<x.n_atom;++a)x.atom_map[a]=a;
    *out=x;
    return OMX_OK;
}

OMXStatus omx_p1g23_fresh_fullk_prepare(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    const OMXInputCWF *cwf,const OMXP1G23Native12SourceSelection *selection,
    const double (*native_k)[3],size_t native_capacity,
    const char *spglib_so,double symprec_bohr,int tr,double cutoff_ry,
    size_t max_operations,size_t max_g_per_k,OMXP1G23FreshFullK *out)
{
    return omx_p1g23_fresh_fullk_prepare_policy(input,scf,cwf,selection,native_k,
        native_capacity,spglib_so,symprec_bohr,tr,cutoff_ry,max_operations,max_g_per_k,
        NULL,NULL,out);
}

/* The non-inversion proof is deliberately limited to a common set of
 * column-preserving operations for genuine one-hot AO guides. */
static OMXStatus center_operations(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t chosen[3],size_t *nchosen,
    size_t *ao_index)
{
    const OMXSpglibResult *sp=&o->spatial;
    const size_t n=e->basis->n_ao,nc=o->geometry.view.n_cwf;
    double rows[3][3]={{0}};
    size_t rank=0;
    *nchosen=0;
    if(!sp->operations || !sp->direct || !sp->atom_map ||
       !o->crystal.atom_frac || !e->basis->orbitals || e->basis->orbital_capacity<n ||
       sp->n_atom!=e->basis->n_atom ||
       !sp->n_atom || !sp->n_operations || sp->n_operations>SIZE_MAX/sp->n_atom)
        return OMX_E_GEOMETRY;
    for(size_t c=0;c<nc;++c){
        ao_index[c]=SIZE_MAX;
        for(size_t i=0;i<n;++i){
            double complex z=e->guides[i*nc+c];
            if(z==0)continue;
            if(z!=1 || ao_index[c]!=SIZE_MAX)return OMX_E_UNSUPPORTED;
            ao_index[c]=i;
        }
        if(ao_index[c]==SIZE_MAX)return OMX_E_GEOMETRY;
        const OMXOrbital *orb=&e->basis->orbitals[ao_index[c]];
        if(orb->atom_index>=sp->n_atom || orb->l<0 || orb->l>3 ||
           orb->m < -orb->l || orb->m>orb->l)return OMX_E_GEOMETRY;
        if(!e->scf->positions_bohr)return OMX_E_NULL;
        for(size_t j=0;j<3;++j)
            if(!isfinite(e->scf->positions_bohr[orb->atom_index][j]) ||
               fabs(e->centers_bohr[c][j]-e->scf->positions_bohr[orb->atom_index][j])>1e-9)
                return OMX_E_GEOMETRY;
    }
    for(size_t g=0;g<sp->n_operations && rank<3;++g){
        double complex d[4][49];
        int valid=1;
        if(sp->operations[g].time_reversal ||
           omx_kmap_validate_crystal_operation(&o->crystal,&sp->operations[g],
               (const int32_t (*)[3])sp->direct[g],e->tolerance)!=OMX_OK)
            return OMX_E_GEOMETRY;
        for(int l=0;l<4;++l){
            OMXStatus st=omx_p1g3_real_angular_rotation(e->scf,
                (const int32_t (*)[3])sp->direct[g],l,e->tolerance,d[l],49);
            if(st!=OMX_OK)return st;
        }
        for(size_t c=0;c<nc && valid;++c){
            const OMXOrbital *orb=&e->basis->orbitals[ao_index[c]];
            size_t atom=orb->atom_index,dim=(size_t)(2*orb->l+1),
                   a=(size_t)(orb->m+orb->l);
            if(sp->atom_map[g*sp->n_atom+atom]!=atom){valid=0;break;}
            for(size_t j=0;j<3;++j){
                double delta=sp->operations[g].fractional_translation[j]-
                    o->crystal.atom_frac[atom][j];
                for(size_t k=0;k<3;++k)delta+=sp->direct[g][j][k]*o->crystal.atom_frac[atom][k];
                if(!isfinite(delta)||fabs(delta-nearbyint(delta))>e->tolerance)
                    return OMX_E_GEOMETRY;
            }
            for(size_t b=0;b<dim;++b){
                double complex z=d[orb->l][a*dim+b];
                if(b==a ? fabs(cabs(z)-1)>e->tolerance : cabs(z)>e->tolerance){
                    valid=0;break;
                }
            }
        }
        if(!valid)continue;
        /* Fractional displacements suffice: null(I-D) is related to the
         * Cartesian fixed space by the nonsingular lattice. Keep only
         * independent normalized constraint rows (conservative rank test). */
        size_t before=rank;
        for(size_t j=0;j<3 && rank<3;++j){
            double r[3],norm=0;
            for(size_t k=0;k<3;++k){r[k]=(j==k?1.0:0.0)-sp->direct[g][j][k];norm+=r[k]*r[k];}
            if(norm==0)continue;
            norm=sqrt(norm);for(size_t k=0;k<3;++k)r[k]/=norm;
            for(size_t a=0;a<rank;++a){
                double dot=0;for(size_t k=0;k<3;++k)dot+=r[k]*rows[a][k];
                for(size_t k=0;k<3;++k)r[k]-=dot*rows[a][k];
            }
            norm=0;for(size_t k=0;k<3;++k)norm+=r[k]*r[k];
            if(sqrt(norm)<=e->tolerance)continue;
            norm=sqrt(norm);for(size_t k=0;k<3;++k)rows[rank][k]=r[k]/norm;
            ++rank;
        }
        if(rank>before)chosen[(*nchosen)++]=g;
    }
    return rank==3?OMX_OK:OMX_E_UNSUPPORTED;
}

/* Compute the same geometric phase used by the existing center Gate. */
static OMXStatus center_expected_phase(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t target,size_t g,
    size_t ao_index,double complex d[4][49],double complex *expected)
{
    const OMXKSymmetry *op=&o->spatial.operations[g];
    const OMXOrbital *orb=&e->basis->orbitals[ao_index];
    size_t atom=orb->atom_index,dim=(size_t)(2*orb->l+1),a=(size_t)(orb->m+orb->l);
    double phase=0;
    for(size_t i=0;i<3;++i){
        double delta=op->fractional_translation[i]-o->crystal.atom_frac[atom][i];
        for(size_t j=0;j<3;++j)delta+=o->spatial.direct[g][i][j]*o->crystal.atom_frac[atom][j];
        if(!isfinite(delta)||fabs(delta-nearbyint(delta))>e->tolerance)return OMX_E_GEOMETRY;
        phase+=o->geometry.view.points.full[target].fractional[i]*nearbyint(delta);
    }
    *expected=conj(d[orb->l][a*dim+a])*cexp(I*2*acos(-1.0)*phase);
    return OMX_OK;
}

typedef struct {
    const OMXP1G23FreshFullK *o;
    const OMXP1G23FreshFullKEvidence *e;
    size_t k,target,g;
    const size_t *ao_index;
    const double complex *s,*ts,*phi,*tp;
    const char *role;
    int observed;
    const OMXCenterObserver *observer;
} CenterFailure;

static void center_failure(void *context,const char *stage,
    const double complex *action,const double complex *candidate,
    size_t first_ao,size_t first_col,double first_diff)
{
    CenterFailure *f=context;
    const OMXP1G23FullKSource *v=&f->o->geometry.view;
    const size_t src=v->map[f->k].source_irr_index,n=f->e->basis->n_ao,nc=v->n_cwf;
    double complex d[4][49],*expected=NULL;
    OMXP1G3StabilizerMetrics guide={0},physical={0};
    OMXStatus gs=OMX_E_UNSUPPORTED,ps=OMX_E_UNSUPPORTED;
    if(!omx_failure_diag_enabled())return;
    f->observed=1;
    if(action && (expected=calloc(nc,sizeof(*expected)))){
        OMXStatus st=OMX_OK;
        for(int l=0;l<4 && st==OMX_OK;++l)
            st=omx_p1g3_real_angular_rotation(f->e->scf,
                (const int32_t (*)[3])f->o->spatial.direct[f->g],l,f->e->tolerance,d[l],49);
        for(size_t c=0;c<nc && st==OMX_OK;++c)
            st=center_expected_phase(f->o,f->e,f->target,f->g,f->ao_index[c],d,&expected[c]);
        if(st==OMX_OK){
            int guide_role=!strcmp(f->role,"AO_GUIDE")||!strcmp(f->role,"EXPECTED_PHASE");
            gs=omx_p1g3_measure_stabilizer(n,nc,action,f->e->guides,f->e->guides,
                f->s,f->ts,expected,guide_role?candidate:NULL,&guide);
            ps=omx_p1g3_measure_stabilizer(n,nc,action,f->phi,f->tp,
                f->s,f->ts,expected,guide_role?NULL:candidate,&physical);
        }else gs=ps=st;
    }
    const OMXP1G3StabilizerMetrics *m=
        (!strcmp(f->role,"AO_GUIDE")||!strcmp(f->role,"EXPECTED_PHASE"))?&guide:&physical;
    const char *rank=getenv("SLURM_PROCID");
    /* A single identified record avoids cross-rank attribution by line order.
     * No diagnostic value is used by the numerical acceptance path. */
    OMX_FAILURE_DIAG("CENTER_PAIR_DIAG rank=%s native=%zu irr=%zu full=%zu partner=%zu stabilizer=%zu canonical_op=%zu canonical_tr=%d partner_op=%zu partner_tr=%d role=%s stage=%s tol=%.17g first_ao=%zu first_col=%zu first_diff=%.17g guide_status=%d physical_status=%d ao_metric_covariance=%.17g expected_guide_span=%.17g expected_physical_span=%.17g candidate_span=%.17g normal_residual=%.17g u_expected_difference=%.17g candidate_unitarity=%.17g physical_source_gram=%.17g physical_target_gram=%.17g\n",
        rank?rank:"unknown",v->openmx_native_by_irr?v->openmx_native_by_irr[src]:SIZE_MAX,
        src,f->k,f->target,f->g,v->map[f->k].symmetry_index,
        v->operations[v->map[f->k].symmetry_index].time_reversal,
        v->map[f->target].symmetry_index,v->operations[v->map[f->target].symmetry_index].time_reversal,
        f->role,stage,f->e->tolerance,first_ao,first_col,first_diff,(int)gs,(int)ps,
        gs==OMX_OK?guide.ao_metric_covariance:NAN,
        gs==OMX_OK?guide.expected_span:NAN,ps==OMX_OK?physical.expected_span:NAN,
        (m==&guide?gs:ps)==OMX_OK?m->candidate_span:NAN,
        (m==&guide?gs:ps)==OMX_OK?m->normal_residual:NAN,
        (m==&guide?gs:ps)==OMX_OK?m->u_expected_difference:NAN,
        (m==&guide?gs:ps)==OMX_OK?m->candidate_unitarity:NAN,
        ps==OMX_OK?physical.source_gram_identity:NAN,ps==OMX_OK?physical.target_gram_identity:NAN);
    if(f->observer && f->observer->failure && expected && action && candidate &&
       gs==OMX_OK && ps==OMX_OK && !strcmp(f->role,"PHYSICAL_CWF") && !strcmp(stage,"span")){
        const OMXCenterFailureView view={f->o,f->e,f->k,f->target,f->g,first_ao,first_col,
            first_diff,action,expected,candidate,f->s,f->ts,f->phi,f->tp,
            physical.expected_span,physical.candidate_span};
        f->observer->failure(f->observer->context,&view);
    }
    free(expected);
}

/* Check the actual CWF gauge at k and its stabilizer-rotated partner.
 * Reuse the canonical target provider and the ordinary physical-U kernel.
 * The local one-point map is a witness only; it never changes output U. */
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_fullk_log.inc"
#endif

static OMXStatus center_pair(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t k,size_t g,
    const size_t *ao_index,const double complex *s,const double complex *phi,
    double complex *action,double complex *gu,double complex *pu,const OMXCenterObserver *observer,int benchmark)
{
    const OMXP1G23FullKSource *v=&o->geometry.view;
    const OMXSpglibResult *sp=&o->spatial;
    const OMXKSymmetry *op=&sp->operations[g];
    size_t n=e->basis->n_ao,nc=v->n_cwf,target=SIZE_MAX,src=v->map[k].source_irr_index;
    double raw[3];
    OMXKMapEntry entry={0};
    size_t zero=0;
    OMXSpglibKMap map={0};
    OMXP1G3SpglibGuideRequest req={0};
    OMXP1G3SpglibCWFCompareDiagnostics diag={0};
    const double complex *ts=NULL,*tp=NULL;
    OMXStatus st;
    for(size_t i=0;i<3;++i){
        raw[i]=0;
        for(size_t j=0;j<3;++j)raw[i]+=op->reciprocal_rotation[i][j]*v->points.full[k].fractional[j];
    }
    /* The existing geometry builder stores each orbit contiguously. */
    size_t lo=k,hi=k+1;
    while(lo && v->map[lo-1].source_irr_index==src)--lo;
    while(hi<e->n_full && v->map[hi].source_irr_index==src)++hi;
    for(size_t t=lo;t<hi;++t){
        size_t i;
        for(i=0;i<3;++i){
            double delta=raw[i]-v->points.full[t].fractional[i];
            if(!isfinite(delta)||fabs(delta-nearbyint(delta))>e->tolerance)break;
        }
        if(i==3){if(target!=SIZE_MAX)return OMX_E_DUPLICATE;target=t;}
    }
    if(target==SIZE_MAX)return OMX_E_GEOMETRY;
    for(size_t i=0;i<3;++i)entry.bz_shift[i]=(int64_t)nearbyint(raw[i]-v->points.full[target].fractional[i]);
    if(e->target_provider){
        st=e->target_provider(target,&ts,&tp,e->target_context);
        if(st!=OMX_OK)return st;
    }else{ts=e->target_metric[target];tp=e->target_cwf[target];}
    if(!ts||!tp)return OMX_E_NULL;
    map.points=(OMXKPointSet){1,1,&v->points.full[k],1,&v->points.full[target],1,&zero,1};
    /* The existing API borrows this operation array. */
    OMXKSymmetry local=*op;
    map.operations=&local;map.entries=&entry;map.full_to_irr=&zero;map.n_operations=1;
    req.context=(OMXP1G3SpglibCWFContext){sp,&map,&o->crystal,0,e->tolerance};
    req.basis=e->basis;req.scf=e->scf;req.n_cwf=nc;
    req.guide_source=e->guides;req.guide_target=e->guides;req.metric_source=s;req.metric_target=ts;
    req.ao_action=action;req.ao_action_capacity=n*n;req.guide_u=gu;req.guide_u_capacity=nc*nc;
    CenterFailure failure={.o=o,.e=e,.k=k,.target=target,.g=g,.ao_index=ao_index,
        .s=s,.ts=ts,.phi=phi,.tp=tp,.role="AO_GUIDE",.observer=observer};
    st=omx_p1g3_spglib_derive_guide_u_observed(&req,center_failure,&failure);
    if(st!=OMX_OK){
        if(!failure.observed)center_failure(&failure,"preflight",NULL,NULL,SIZE_MAX,SIZE_MAX,NAN);
        return st;
    }
    double complex d[4][49];
    for(int l=0;l<4;++l){
        st=omx_p1g3_real_angular_rotation(e->scf,(const int32_t (*)[3])sp->direct[g],l,e->tolerance,d[l],49);
        if(st!=OMX_OK)return st;
    }
    failure.role="EXPECTED_PHASE";
    for(size_t c=0;c<nc;++c){
        double complex expected;
        st=center_expected_phase(o,e,target,g,ao_index[c],d,&expected);
        if(st!=OMX_OK){
            center_failure(&failure,"geometry",action,gu,SIZE_MAX,c,NAN);
            return st;
        }
        for(size_t j=0;j<nc;++j)
            if(cabs(gu[j*nc+c]-(j==c?expected:0))>e->tolerance){
                center_failure(&failure,"phase",action,gu,j,c,cabs(gu[j*nc+c]-(j==c?expected:0)));
                return OMX_E_GEOMETRY;
            }
    }
    failure.role="PHYSICAL_CWF";failure.observed=0;
#ifndef OMX_PRODUCTION_BUILD
    double span=0;
    if(benchmark)st=omx_p1g3_derive_physical_unitary_benchmark(n,nc,action,phi,tp,s,ts,0,e->tolerance,pu,nc*nc,&span);
    else
#else
    (void)benchmark;
#endif
    st=omx_p1g3_derive_guide_unitary_observed(n,nc,action,phi,tp,s,ts,0,e->tolerance,pu,nc*nc,
        center_failure,&failure);
    if(st!=OMX_OK){
        if(!failure.observed)center_failure(&failure,"preflight",action,NULL,SIZE_MAX,SIZE_MAX,NAN);
        return st;
    }
    OMXP1G3SpglibCWFCompareRequest compare={n,nc,phi,tp,s,ts,action,gu,pu,0,e->tolerance};
#ifndef OMX_PRODUCTION_BUILD
    st=benchmark?omx_p1g3_compare_physical_benchmark(&compare,&diag):
        omx_p1g3_spglib_compare_genuine_cwf_u(&compare,&diag);
    if(benchmark&&st==OMX_OK)benchmark_record(k,"center",g,target,0,span,&diag);
#else
    st=omx_p1g3_spglib_compare_genuine_cwf_u(&compare,&diag);
#endif
    if(st!=OMX_OK){
        failure.role="COMPARE";
        center_failure(&failure,"compare",action,pu,SIZE_MAX,SIZE_MAX,NAN);
    }
    return st;
}

/* Build an independent zero-k orbital representation from AO geometry
 * and the one-hot source guide only. No physical CWF U is an input. */
static OMXStatus berry_orbital(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t op,double complex *metric,
    double complex *action,double complex *orbital)
{
    const size_t n=e->basis->n_ao,nc=o->geometry.view.n_cwf;
    OMXKPoint gamma={0};size_t zero=0;
    OMXKMapEntry entry={0};OMXSpglibKMap map={0};
    OMXKSymmetry operation=o->geometry.view.operations[op];
    OMXP1G3SpglibGuideRequest r={0};
    map.points=(OMXKPointSet){1,1,&gamma,1,&gamma,1,&zero,1};
    map.operations=&operation;map.entries=&entry;map.full_to_irr=&zero;map.n_operations=1;
    r.context=(OMXP1G3SpglibCWFContext){&o->spatial,&map,&o->crystal,0,e->tolerance};
    r.basis=e->basis;r.scf=e->scf;r.n_cwf=nc;
    r.guide_source=e->guides;r.guide_target=e->guides;
    r.metric_source=metric;r.metric_target=metric;
    r.ao_action=action;r.ao_action_capacity=n*n;
    r.guide_u=orbital;r.guide_u_capacity=nc*nc;
    return omx_p1g3_spglib_derive_guide_u(&r);
}

static OMXStatus berry_compare(const OMXP1G3SpglibCWFContext *context,
    size_t nc,const double (*frac)[3],const double complex *orbital,
    const double complex *physical)
{
    OMXP1G3SpglibCenterRequest r={0};double difference=0;
    r.context=*context;r.n_cwf=nc;
    r.source_centers=frac;r.target_centers=frac;r.orbital_unitary=orbital;
    return omx_p1g3_spglib_compare_center_u(&r,physical,nc*nc,&difference);
}

/* All operations, including antiunitary ones and little-group loops, are
 * checked from each actual full-k point. Borrow the same rank-owned orbit;
 * only the current source metric/Phi needs a defensive copy. */
static OMXStatus berry_pair(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t k,size_t op,
    const double (*frac)[3],const double complex *orbital,
    const double complex *s,const double complex *phi,
    double complex *action,double complex *gu,double complex *pu)
{
    const OMXP1G23FullKSource *v=&o->geometry.view;
    size_t n=e->basis->n_ao,nc=v->n_cwf,src=v->map[k].source_irr_index;
    OMXKSymmetry operation=v->operations[op];
    OMXKMapEntry entry={0};OMXSpglibKMap map={0};size_t zero=0;
    size_t lo=k,hi=k+1,target=SIZE_MAX;
    double raw[3];const double complex *ts=NULL,*tp=NULL;
    OMXP1G3SpglibGuideRequest r={0};OMXP1G3SpglibCWFCompareDiagnostics diag={0};
    OMXStatus st;
    while(lo && v->map[lo-1].source_irr_index==src)--lo;
    while(hi<e->n_full && v->map[hi].source_irr_index==src)++hi;
    for(size_t a=0;a<3;++a){
        raw[a]=0;
        for(size_t b=0;b<3;++b)raw[a]+=operation.reciprocal_rotation[a][b]*v->points.full[k].fractional[b];
        if(operation.time_reversal)raw[a]=-raw[a];
    }
    for(size_t t=lo;t<hi;++t){
        size_t a;
        for(a=0;a<3;++a){
            double d=raw[a]-v->points.full[t].fractional[a];
            if(!isfinite(d)||fabs(d-nearbyint(d))>e->tolerance)break;
        }
        if(a==3){if(target!=SIZE_MAX)return OMX_E_DUPLICATE;target=t;}
    }
    if(target==SIZE_MAX)return OMX_E_GEOMETRY;
    for(size_t a=0;a<3;++a)entry.bz_shift[a]=(int64_t)nearbyint(raw[a]-v->points.full[target].fractional[a]);
    if(e->target_provider){
        st=e->target_provider(target,&ts,&tp,e->target_context);
        if(st!=OMX_OK)return st;
    }else{ts=e->target_metric[target];tp=e->target_cwf[target];}
    if(!ts||!tp)return OMX_E_NULL;
    map.points=(OMXKPointSet){1,1,&v->points.full[k],1,&v->points.full[target],1,&zero,1};
    map.operations=&operation;map.entries=&entry;map.full_to_irr=&zero;map.n_operations=1;
    r.context=(OMXP1G3SpglibCWFContext){&o->spatial,&map,&o->crystal,0,e->tolerance};
    r.basis=e->basis;r.scf=e->scf;r.n_cwf=nc;
    r.guide_source=e->guides;r.guide_target=e->guides;r.metric_source=s;r.metric_target=ts;
    r.ao_action=action;r.ao_action_capacity=n*n;r.guide_u=gu;r.guide_u_capacity=nc*nc;
    st=omx_p1g3_spglib_derive_guide_u(&r);if(st!=OMX_OK)return st;
    st=omx_p1g3_derive_guide_unitary(n,nc,action,phi,tp,s,ts,operation.time_reversal,e->tolerance,pu,nc*nc);
    if(st!=OMX_OK)return st;
    OMXP1G3SpglibCWFCompareRequest compare={n,nc,phi,tp,s,ts,action,gu,pu,operation.time_reversal,e->tolerance};
    st=omx_p1g3_spglib_compare_genuine_cwf_u(&compare,&diag);if(st!=OMX_OK)return st;
    st=berry_compare(&r.context,nc,frac,orbital,gu);if(st!=OMX_OK)return st;
    return berry_compare(&r.context,nc,frac,orbital,pu);
}


#ifdef OMX_PRODUCTION_BUILD
/* At each representative, independently compare its actual polar CWF with
 * all little-group images. Together with group closure and canonical
 * transport this covers alternative paths without repeating all orbit
 * pairs. The CWF itself, not a constructed target, is the reference. */
static OMXStatus covariant_little_group(const OMXP1G23FreshFullK *o,
    const OMXP1G23FreshFullKEvidence *e,size_t begin,size_t end,
    double complex *action,double complex *physical)
{
    const OMXP1G23FullKSource *v=&o->geometry.view;
    const size_t n=e->basis->n_ao,nc=v->n_cwf,n2=n*n,nc2=nc*nc;
    double complex *guide_u=calloc(nc2,sizeof(*guide_u));
    OMXStatus st=OMX_OK;
    if(!guide_u)return OMX_E_MEMORY;
    for(size_t src=begin;src<end;++src){
        const OMXKPoint *point=&v->points.irreducible[src];
        const double complex *s=e->source_metric[src],*phi=e->source_cwf[src];
        if(!s||!phi){st=OMX_E_NULL;goto done;}
        for(size_t g=0;g<v->n_operations;++g){
            OMXKSymmetry op=v->operations[g];
            OMXKMapEntry entry={0};
            int fixed=1;
            for(size_t d=0;d<3;++d){
                double k=0;
                for(size_t j=0;j<3;++j)k+=op.reciprocal_rotation[d][j]*point->fractional[j];
                double delta=(op.time_reversal?-k:k)-point->fractional[d];
                if(!isfinite(delta)||fabs(delta-nearbyint(delta))>e->tolerance){
                    fixed=0;break;
                }
                entry.bz_shift[d]=(int64_t)nearbyint(delta);
            }
            if(!fixed)continue;
            size_t zero=0;
            OMXSpglibKMap map={0};
            OMXP1G3SpglibGuideRequest r={0};
            OMXP1G3SpglibCWFCompareDiagnostics diag={0};
            map.points=(OMXKPointSet){1,1,point,1,point,1,&zero,1};
            map.operations=&op;map.entries=&entry;map.full_to_irr=&zero;map.n_operations=1;
            r.context=(OMXP1G3SpglibCWFContext){&o->spatial,&map,&o->crystal,0,e->tolerance};
            r.basis=e->basis;r.scf=e->scf;r.n_cwf=nc;
            r.guide_source=e->guides;r.guide_target=e->guides;
            r.metric_source=s;r.metric_target=s;
            r.ao_action=action;r.ao_action_capacity=n2;
            r.guide_u=guide_u;r.guide_u_capacity=nc2;
            st=omx_p1g3_spglib_derive_guide_u(&r);if(st!=OMX_OK)goto done;
            st=omx_p1g3_derive_guide_unitary(n,nc,action,phi,phi,s,s,
                op.time_reversal,e->tolerance,physical,nc2);
            if(st!=OMX_OK)goto done;
            OMXP1G3SpglibCWFCompareRequest c={n,nc,phi,phi,s,s,action,guide_u,
                physical,op.time_reversal,e->tolerance};
            st=omx_p1g3_spglib_compare_genuine_cwf_u(&c,&diag);
            if(st!=OMX_OK)goto done;
        }
    }
done:
    free(guide_u);return st;
}
#endif

static OMXStatus bind_physics_impl(
    OMXP1G23FreshFullK *o,const OMXP1G23FreshFullKEvidence *e,
    size_t begin,size_t end,double complex *owned,size_t capacity,const OMXCenterObserver *observer,int benchmark)
{
    OMXP1G23FullKSource *v;
    OMXSpglibKMap mapping={0};
    double complex *u=NULL, *action=NULL,*physical=NULL;
    const double complex **by_k=NULL;
    double complex *center_s=NULL,*center_phi=NULL,*center_u=NULL;
    size_t *ao_index=NULL,chosen[3],nchosen=0,center_checked=0;
    double (*centers)[3]=NULL,(*berry_frac)[3]=NULL;
    double complex *berry_rep=NULL,*identity_metric=NULL;
    size_t n,nc,n2,nac,nc2,nu,i,j,k=SIZE_MAX,berry_count=0,rep_count=0;
    const char *stage="preflight";
    OMXStatus st=OMX_E_RANGE;
    if(!o || !e || !e->basis || !e->scf || !e->guides ||
       !e->source_cwf || !e->source_metric || !e->centers_bohr ||
       (!e->target_provider && (!e->target_cwf || !e->target_metric)))return OMX_E_NULL;
    v=&o->geometry.view;
    if(o->u || o->u_by_k || o->centers_bohr || v->unitaries_by_full_k ||
       !v->map || !v->operations || !o->g.irr_g || !o->g.full_g ||
       e->n_irr!=v->points.n_irr || e->n_full!=v->points.n_full ||
       !e->n_irr || !e->n_full || begin>end || end>e->n_irr ||
       (!owned && (begin!=0 || end!=e->n_irr)) ||
       !isfinite(e->tolerance) || e->tolerance<=0 || e->tolerance>1e-6)
        return OMX_E_RANGE;
    n=e->basis->n_ao;nc=v->n_cwf;
    if(!n || !nc || nc>n || e->scf->n_ao!=n || e->centers_capacity<nc)
        return OMX_E_RANGE;
    if(omx_checked_multiply(n,n,&n2)!=OMX_OK ||
       omx_checked_multiply(n,nc,&nac)!=OMX_OK ||
       omx_checked_multiply(nc,nc,&nc2)!=OMX_OK ||
       omx_checked_multiply(e->n_full,nc2,&nu)!=OMX_OK ||
       nu>SIZE_MAX/sizeof(*u) || n2>SIZE_MAX/sizeof(*action) ||
       e->n_full>SIZE_MAX/sizeof(*by_k) || nc>SIZE_MAX/sizeof(*centers))
        return OMX_E_OVERFLOW;
    if(e->guide_capacity<nac || e->cwf_capacity<nac || e->metric_capacity<n2 ||
       (owned && capacity<nu))return OMX_E_CAPACITY;
    for(i=0;i<nc;++i)for(j=0;j<3;++j)
        if(!isfinite(e->centers_bohr[i][j]))return OMX_E_NONFINITE;
    u=calloc(nu,sizeof(*u));by_k=calloc(e->n_full,sizeof(*by_k));
    action=calloc(n2,sizeof(*action));physical=calloc(nc2,sizeof(*physical));
    centers=calloc(nc,sizeof(*centers));
    if(!u || !by_k || !action || !physical || !centers) {
        st=OMX_E_MEMORY;goto done;
    }
    if(o->require_general_berry){
        stage="general_Berry_preflight";
        if(benchmark||observer||o->identity_plus_time_reversal||
           o->require_center_stabilizer||e->tolerance!=1e-8||
           !v->n_operations||omx_checked_multiply(v->n_operations,nc2,&rep_count)!=OMX_OK||
           rep_count>SIZE_MAX/sizeof(*berry_rep)){st=OMX_E_UNSUPPORTED;goto done;}
        berry_frac=calloc(nc,sizeof(*berry_frac));berry_rep=calloc(rep_count,sizeof(*berry_rep));
        identity_metric=calloc(n2,sizeof(*identity_metric));
        center_s=calloc(n2,sizeof(*center_s));center_phi=calloc(nac,sizeof(*center_phi));
        center_u=calloc(nc2,sizeof(*center_u));
        if(!berry_frac||!berry_rep||!identity_metric||!center_s||!center_phi||!center_u){
            st=OMX_E_MEMORY;goto done;}
        for(i=0;i<n;++i)identity_metric[i*n+i]=1.0;
        /* Cartesian Bohr -> fractional using the validated reciprocal basis. */
        for(i=0;i<nc;++i)for(j=0;j<3;++j){
            for(size_t a=0;a<3;++a)berry_frac[i][j]+=e->centers_bohr[i][a]*o->crystal.reciprocal_inv_bohr[j][a]/(2*acos(-1.0));
            if(!isfinite(berry_frac[i][j])){st=OMX_E_NONFINITE;goto done;}
        }
        for(size_t op=0;op<v->n_operations;++op){
            st=berry_orbital(o,e,op,identity_metric,action,berry_rep+op*nc2);
            if(st!=OMX_OK)goto done;
        }
    }
    if(o->require_center_stabilizer){
        stage="center_stabilizer_geometry";
        ao_index=calloc(nc,sizeof(*ao_index));center_s=calloc(n2,sizeof(*center_s));
        center_phi=calloc(nac,sizeof(*center_phi));center_u=calloc(nc2,sizeof(*center_u));
        if(!ao_index||!center_s||!center_phi||!center_u){st=OMX_E_MEMORY;goto done;}
        st=center_operations(o,e,chosen,&nchosen,ao_index);
        if(st!=OMX_OK)goto done;
        if(begin==0 && end>begin){
            for(size_t c=0;c<nchosen;++c){
                size_t g=chosen[c];
                fprintf(stderr,"CENTER_STABILIZER_WITNESS op=%zu direct=",g);
                for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)
                    fprintf(stderr,"%s%d",a||b?",":"",(int)o->spatial.direct[g][a][b]);
                fprintf(stderr," tau=%.17g,%.17g,%.17g branch=guide_site_reference\n",
                    o->spatial.operations[g].fractional_translation[0],
                    o->spatial.operations[g].fractional_translation[1],
                    o->spatial.operations[g].fractional_translation[2]);
            }
        }
    }
#ifndef OMX_PRODUCTION_BUILD
    if(benchmark && (observer||e->tolerance!=1e-8||e->n_full!=125||e->n_irr!=10||nc!=8||n!=52||nchosen!=2)){
        st=OMX_E_GEOMETRY;goto done;
    }
#else
    if(benchmark||observer){st=OMX_E_UNSUPPORTED;goto done;}
#endif
#ifdef OMX_PRODUCTION_BUILD
    if(o->covariant){
        stage="covariant_little_group";
        st=covariant_little_group(o,e,begin,end,action,physical);
        if(st!=OMX_OK){
            fprintf(stderr,"Covariant CWF little-group transport failed: %d\n",(int)st);
            goto done;
        }
    }
#endif
    mapping=(OMXSpglibKMap){v->points,v->operations,v->map,v->full_to_irr,v->n_operations};
    for(k=0;k<e->n_full;++k) {
        OMXP1G3SpglibGuideRequest r={0};
        OMXP1G3SpglibCWFCompareRequest c={0};
        OMXP1G3SpglibCWFCompareDiagnostics diag={0};
        const size_t src=v->map[k].source_irr_index;
        const double complex *target_phi=NULL,*target_s=NULL;
        if(src>=e->n_irr || v->map[k].symmetry_index>=v->n_operations){
            st=OMX_E_GEOMETRY;goto done;
        }
        if(src<begin || src>=end)continue;
        if(!e->source_cwf[src] || !e->source_metric[src]) {
            st=OMX_E_GEOMETRY;goto done;
        }
        stage="target_provider";
        if(e->target_provider) {
            st=e->target_provider(k,&target_s,&target_phi,e->target_context);
            if(st!=OMX_OK)goto done;
        } else {
            target_phi=e->target_cwf[k];target_s=e->target_metric[k];
        }
        if(!target_s || !target_phi){st=OMX_E_NULL;goto done;}
        r.context=(OMXP1G3SpglibCWFContext){&o->spatial,&mapping,&o->crystal,k,e->tolerance};
        r.basis=e->basis;r.scf=e->scf;r.n_cwf=nc;
        r.guide_source=e->guides;r.guide_target=e->guides;
        r.metric_source=e->source_metric[src];r.metric_target=target_s;
        r.ao_action=action;r.ao_action_capacity=n2;
        r.guide_u=u+k*nc2;r.guide_u_capacity=nc2;
        stage="guide_U";
        st=omx_p1g3_spglib_derive_guide_u(&r);
        if(st!=OMX_OK)goto done;
        /* Independently derive U from physical polar CWFs using the
         * existing metric-representation kernel, not from old stored U. */
        stage="physical_U";
#ifndef OMX_PRODUCTION_BUILD
        double span=0;
        if(benchmark)st=omx_p1g3_derive_physical_unitary_benchmark(n,nc,action,e->source_cwf[src],
            target_phi,r.metric_source,r.metric_target,
            v->operations[v->map[k].symmetry_index].time_reversal,
            e->tolerance,physical,nc2,&span);
        else
#endif
        st=omx_p1g3_derive_guide_unitary(n,nc,action,e->source_cwf[src],
            target_phi,r.metric_source,r.metric_target,
            v->operations[v->map[k].symmetry_index].time_reversal,
            e->tolerance,physical,nc2);
        if(st!=OMX_OK)goto done;
        c=(OMXP1G3SpglibCWFCompareRequest){n,nc,e->source_cwf[src],
            target_phi,r.metric_source,r.metric_target,action,
            r.guide_u,physical,v->operations[v->map[k].symmetry_index].time_reversal,
            e->tolerance};
        stage="compare_U_Phi";
#ifndef OMX_PRODUCTION_BUILD
        st=benchmark?omx_p1g3_compare_physical_benchmark(&c,&diag):
            omx_p1g3_spglib_compare_genuine_cwf_u(&c,&diag);
        if(benchmark&&st==OMX_OK)benchmark_record(k,"canonical",v->map[k].symmetry_index,src,
            v->operations[v->map[k].symmetry_index].time_reversal,span,&diag);
#else
        st=omx_p1g3_spglib_compare_genuine_cwf_u(&c,&diag);
#endif
        if(st!=OMX_OK)goto done;
        by_k[k]=r.guide_u;
        if(o->require_general_berry){
            size_t op=v->map[k].symmetry_index;
            stage="general_Berry_canonical_U";
            st=berry_compare(&r.context,nc,(const double (*)[3])berry_frac,berry_rep+op*nc2,r.guide_u);
            if(st!=OMX_OK)goto done;
            st=berry_compare(&r.context,nc,(const double (*)[3])berry_frac,berry_rep+op*nc2,physical);
            if(st!=OMX_OK)goto done;
            memcpy(center_s,target_s,n2*sizeof(*center_s));
            memcpy(center_phi,target_phi,nac*sizeof(*center_phi));
            stage="general_Berry_all_operations";
            for(op=0;op<v->n_operations;++op){
                st=berry_pair(o,e,k,op,(const double (*)[3])berry_frac,berry_rep+op*nc2,
                              center_s,center_phi,action,center_u,physical);
                if(st!=OMX_OK)goto done;
                ++berry_count;
            }
        }
        if(nchosen){
            stage="center_stabilizer_physical_U";
            memcpy(center_s,target_s,n2*sizeof(*center_s));
            memcpy(center_phi,target_phi,nac*sizeof(*center_phi));
            if(observer && observer->reference)observer->reference(observer->context,k);
            for(size_t g=0;g<nchosen;++g){
                st=center_pair(o,e,k,chosen[g],ao_index,center_s,center_phi,
                    action,center_u,physical,observer,benchmark);
                if(st!=OMX_OK)goto done;
            }
            ++center_checked;
        }
    }
    if(o->require_general_berry)
        fprintf(stderr,"GENERAL_BERRY_PHYSICAL_PASS begin=%zu end=%zu pairs=%zu operations=%zu\n",
                begin,end,berry_count,v->n_operations);
    if(!benchmark && nchosen && center_checked)
        fprintf(stderr,"CENTER_STABILIZER_PHYSICAL_PASS begin=%zu end=%zu full=%zu operations=%zu branch=guide_site_reference\n",
            begin,end,center_checked,nchosen);
    if(owned){
        memcpy(owned,u,nu*sizeof(*u));st=OMX_OK;goto done;
    }
    memcpy(centers,e->centers_bohr,nc*sizeof(*centers));
    o->u=u;o->u_by_k=by_k;o->centers_bohr=centers;
    v->unitaries_by_full_k=by_k;
    u=NULL;by_k=NULL;centers=NULL;st=OMX_OK;
done:
    if(st!=OMX_OK && k<e->n_full && v->map[k].source_irr_index<e->n_irr && v->map[k].symmetry_index<v->n_operations){
        size_t src=v->map[k].source_irr_index,op=v->map[k].symmetry_index;
        OMX_FAILURE_DIAG("FULLK_FAILURE native=%zu irr=%zu full=%zu sym=%zu tr=%d stage=%s status=%d\n",v->openmx_native_by_irr?v->openmx_native_by_irr[src]:SIZE_MAX,src,k,op,v->operations[op].time_reversal,stage,(int)st);
    }else if(st!=OMX_OK)OMX_FAILURE_DIAG("FULLK_FAILURE stage=%s status=%d\n",stage,(int)st);
    free(u);free(by_k);free(action);free(physical);free(centers);
    free(ao_index);free(center_s);free(center_phi);free(center_u);
    free(berry_frac);free(berry_rep);free(identity_metric);
    return st;
}

OMXStatus omx_p1g23_fresh_fullk_bind_physics(
    OMXP1G23FreshFullK *o,const OMXP1G23FreshFullKEvidence *e)
{
    return bind_physics_impl(o,e,0,e?e->n_irr:0,NULL,0,NULL,0);
}
OMXStatus omx_p1g23_fresh_fullk_check_owned(
    OMXP1G23FreshFullK *o,const OMXP1G23FreshFullKEvidence *e,
    size_t begin,size_t end,double complex *u,size_t capacity)
{
    if(!u)return OMX_E_NULL;
    return bind_physics_impl(o,e,begin,end,u,capacity,NULL,0);
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_fullk_entry.inc"
#endif
