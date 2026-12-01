/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#include "omx_p1g23_cli_execute.h"
#include "omx_failure_diag.h"
#include "omx_p1g23_crpa_first.h"
#include "omx_p1g23_accept_publish.h"
#include "omx_p1g23_fresh_ks_owner.h"
#include "omx_p1g23_site_centers.h"
#include "omx_p1g3_source_ao_order.h"
#include "omx_p1g3_openmx_ao_guide.h"
#include "omx_p1g3_t2g_ao_adapter.h"
#include "omx_window.h"
#include "omx_ks_subspace.h"
#include "omx_private_scratch.h"
#include <errno.h>
#include <unistd.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

OMXStatus omx_p1g23_read_source_input(const char *path,size_t native_count,
    OMXInputOpenMX *input,OMXT2GExperimental *t2g,char *err,size_t cap)
{
    OMXInputExtension ext;
    OMXStatus st;
    if(!path||!input||!t2g)return OMX_E_NULL;
    omx_t2g_experimental_init(t2g);ext=omx_t2g_experimental_extension(t2g);
    if(!native_count){
        st=omx_openmx_input_read_ex(path,input,&ext,err,cap);
        return st==OMX_OK?omx_t2g_experimental_validate(t2g,input,err,cap):st;
    }
    /* Match the preflight's two-key allowlist, generalized to any native ID. */
    char name[PATH_MAX]={0},*line=NULL,key[128],value[128],extra[16];
    FILE *src=NULL,*dst=NULL;
    size_t len=0;
    ssize_t got;
    int fd=-1,created=0,seen_on=0,seen_k=0;
    st=OMX_E_RANGE;
    if(!omx_scratch_template(name,sizeof(name),"p1g23_input_XXXXXX"))goto done;
    src=fopen(path,"rb");if(!src)goto done;
    fd=mkstemp(name);if(fd<0)goto done;created=1;
    dst=fdopen(fd,"wb");if(!dst)goto done;fd=-1;
    while((got=getline(&line,&len,src))>=0){
        int count=sscanf(line," %127s %127s %15s",key,value,extra);
        if(count>0 && !strncmp(key,"CWF.P1G2.",9)){
            if(count!=2)goto done;
            if(!strcmp(key,"CWF.P1G2.Shadow.FullKS")){
                if(seen_on++||strcmp(value,"on"))goto done;
            }else if(!strcmp(key,"CWF.P1G2.Shadow.Kloop")){
                char *end;
                unsigned long long id;
                if(seen_k++||value[0]<'0'||value[0]>'9')goto done;
                errno=0;id=strtoull(value,&end,10);
                if(errno||*end||id>=native_count)goto done;
            }else goto done;
        }else if(fwrite(line,1,(size_t)got,dst)!=(size_t)got)goto done;
    }
    if(ferror(src)||seen_on!=seen_k||fflush(dst)!=0)goto done;
    if(fclose(dst)!=0){dst=NULL;goto done;}dst=NULL;
    st=omx_openmx_input_read_ex(name,input,&ext,err,cap);
    if(st==OMX_OK)st=omx_t2g_experimental_validate(t2g,input,err,cap);
done:
    if(src)fclose(src);
    if(dst)fclose(dst);else if(fd>=0)close(fd);
    if(created)unlink(name);
    free(line);
    return st;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_review.inc"
#endif
/* Exact source k order: no nearest-point selection or ambiguous alias. */
static OMXStatus find_win(const OMXInputCWF *c,const double k[3],size_t *out)
{
    size_t i,d,found=SIZE_MAX;
    if(!c || !c->k_frac || !out)return OMX_E_NULL;
    for(i=0;i<c->n_k;++i){
        for(d=0;d<3;++d){
            double x=c->k_frac[i][d]-k[d];
            if(!isfinite(x) || fabs(x-nearbyint(x))>1e-8)break;
        }
        if(d==3){if(found!=SIZE_MAX)return OMX_E_DUPLICATE;found=i;}
    }
    if(found==SIZE_MAX)return OMX_E_GEOMETRY;
    *out=found;return OMX_OK;
}

/* Check the existing producer AO-index table against both SCFOUT and
 * constructed guide support; its SHA is pinned by the reviewed receipt.
 * No inferred KS gauge or generated source-index table is accepted. */
static OMXStatus source_index_check(const char *path,const OMXInputSCFOUT *scf,
    const OMXInputComplex *g,size_t nc,const OMXBandWindow *window)
{
    FILE *f=fopen(path,"rb");
    char *line=NULL,extra;
    size_t cap=0,atom=0,ao=0,col=0,a,b,n,c0,ng,i,j,x;
    unsigned seen=0;
    ssize_t len;
    OMXStatus st=OMX_E_GEOMETRY;
    if(!f)return OMX_E_RANGE;
    while((len=getline(&line,&cap,f))!=-1){
        unsigned bit=0;
        if(len<1 || len>16384 || line[len-1]!='\n' ||
           memchr(line,0,(size_t)len) || memchr(line,'\r',(size_t)len))goto done;
        line[len-1]=0;
        if(line[0]=='#')continue;
        if(!strcmp(line,"format\tp1g2-source-index-v1"))bit=1;
        else if(sscanf(line,"source_band_min1\t%zu%c",&x,&extra)==1 &&
                !strncmp(line,"source_band_min1\t",17) && x==window->band_start+1)bit=2;
        else if(sscanf(line,"source_band_max1\t%zu%c",&x,&extra)==1 &&
                !strncmp(line,"source_band_max1\t",17) &&
                x==window->band_start+window->n_window_band)bit=4;
        else if(sscanf(line,"n_ao\t%zu%c",&x,&extra)==1 &&
                !strncmp(line,"n_ao\t",5) && x==scf->n_ao)bit=8;
        else if(sscanf(line,"n_cwf\t%zu%c",&x,&extra)==1 &&
                !strncmp(line,"n_cwf\t",6) && x==nc)bit=16;
        else if(!strncmp(line,"atom\t",5) &&
                sscanf(line,"atom\t%zu\t%zu\t%zu\t%zu\t%zu%c",
                        &a,&b,&n,&c0,&ng,&extra)==5){
            if(atom>=scf->n_atom || a!=atom+1 || b!=ao || c0!=col ||
               ao!=scf->ao_offsets[atom] || n!=scf->ao_per_atom[atom] ||
               !n || n>scf->n_ao-ao || ng>nc-col)goto done;
            for(j=0;j<nc;++j){
                int support=0;
                for(i=ao;i<ao+n;++i)
                    if(g[i*nc+j].real!=0 || g[i*nc+j].imag!=0)support=1;
                if(support!=(j>=col && j<col+ng))goto done;
            }
            ao+=n;col+=ng;++atom;continue;
        }else goto done;
        if(seen&bit)goto done;
        seen|=bit;
    }
    if(!ferror(f) && seen==31u && atom==scf->n_atom &&
       ao==scf->n_ao && col==nc)st=OMX_OK;
done:
    free(line);if(fclose(f)!=0)st=OMX_E_RANGE;
    return st;
}


/* OpenMX 4.0.1 prints this native band interval when exporting CWF.
 * The fixed interval is shared by all k points (Poly and Fermi).
 * The existing Gamma selector, EIG and AMN checks remain authoritative. */
static OMXStatus production_window_metadata(const char *path,
    const OMXInputCWF *cwf,const OMXInputSCFOUT *scf,
    const OMXBandWindow *window,OMXWindowMetadata *out,
    char *err,size_t cap)
{
    FILE *f;
    char *line=NULL;
    size_t capacity=0,found=0;
    OMXStatus st=OMX_E_GEOMETRY;
    OMXWindowMetadata m={0};
    if(!path||!cwf||!scf||!window||!out)return OMX_E_NULL;
    if(!window->n_window_band || window->band_start>=scf->n_ao ||
       window->n_window_band>scf->n_ao-window->band_start ||
       cwf->n_band!=window->n_window_band ||
       !cwf->n_k || cwf->n_k>SIZE_MAX/sizeof(*m.windows))
        goto done;
    f=fopen(path,"r");
    if(!f){st=OMX_E_RANGE;goto done;}
    while(getline(&line,&capacity,f)>=0){
        char *record=strstr(line,"MinN=");
        size_t lo,hi,nb,nc;
        if(!record || !strstr(record,"(MaxN-MinN+1)="))continue;
        if(sscanf(record,"MinN= %zu MaxN= %zu (MaxN-MinN+1)= %zu TNum_CWFs= %zu",
                  &lo,&hi,&nb,&nc)!=4 ||
           lo!=window->band_start+1 || hi!=window->band_start+window->n_window_band ||
           nb!=window->n_window_band || nc!=cwf->n_cwf){
            found=0;break;
        }
        found=1;
    }
    if(ferror(f))found=0;
    if(fclose(f)!=0)found=0;
    if(!found)goto done;
    m.n_source_ks_band=scf->n_ao;
    m.amn_band_start=window->band_start;
    m.n_amn_band=cwf->n_band;
    m.n_cwf=cwf->n_cwf;
    m.n_k=cwf->n_k;
    m.windows=calloc(m.n_k,sizeof(*m.windows));
    if(!m.windows){st=OMX_E_MEMORY;goto done;}
    for(size_t k=0;k<m.n_k;++k)m.windows[k]=*window;
    st=omx_window_metadata_validate(&m,cwf,scf,err,cap);
    if(st==OMX_OK){*out=m;memset(&m,0,sizeof(m));}
done:
    if(st!=OMX_OK && err && cap)
        snprintf(err,cap,"CWF export: missing or inconsistent MinN/MaxN/TNum_CWFs; supply original stdout or explicit metadata");
    free(line);
    omx_window_metadata_free(&m);
    return st;
}

#ifndef OMX_PRODUCTION_BUILD
/* Independent comparison in the original guide-column basis. The
 * reference AMN enters only this validation, never KS/CWF generation.
 * Block Grams are invariant under left KS gauge changes. A band-space
 * reference polar factor gives H_CWF without requiring source KS files.
 * This does NOT establish an independent AO projector comparison. */
static OMXStatus compare_direct_cwf(const OMXInputCWF *cwf,
    const OMXWindowMetadata *wm,size_t k,const OMXP1G23FreshKSOwner *o,double mu)
{
    size_t first=o->window.band_start,nw=o->window.n_window_band,nc=cwf->n_cwf,
           i,j,a,b,g,ng=0,n2,nac,ncc,off;
    OMXStatus st=OMX_E_GEOMETRY;
    OMXInputComplex *pm=NULL,*q=NULL,*eye=NULL,*pb=NULL,*pa=NULL,*hc=NULL;
    double *e=NULL,*sv=NULL;
    size_t *groups=NULL,*ids=NULL;
    double gram=0,hd=0;
    const double ev=27.2113845,deg=1e-5/27.2113845;
    OMXCWFPolarDiagnostics pd={0};
    if(!nw || !nc || nc>nw || first<wm->amn_band_start ||
       first>o->ks.n_band || nw>o->ks.n_band-first ||
       k>=cwf->n_k || !cwf->amn || !cwf->eigen_ev)return OMX_E_RANGE;
    off=first-wm->amn_band_start;
    if(off>cwf->n_band || nw>cwf->n_band-off ||
       omx_checked_multiply(nw,nw,&n2)!=OMX_OK ||
       omx_checked_multiply(nw,nc,&nac)!=OMX_OK ||
       omx_checked_multiply(nc,nc,&ncc)!=OMX_OK ||
       n2>SIZE_MAX/sizeof(*eye) || nw==SIZE_MAX)return OMX_E_OVERFLOW;
    /* A window must not cut a degenerate group. */
    if((first && o->energy[first]-o->energy[first-1]<=1.1*deg) ||
       (first+nw<o->ks.n_band &&
        o->energy[first+nw]-o->energy[first+nw-1]<=1.1*deg))return OMX_E_UNSUPPORTED;
    pm=calloc(nac,sizeof(*pm));q=calloc(nac,sizeof(*q));
    eye=calloc(n2,sizeof(*eye));pb=calloc(n2,sizeof(*pb));pa=calloc(n2,sizeof(*pa));
    hc=calloc(ncc,sizeof(*hc));e=calloc(nw,sizeof(*e));sv=calloc(nc,sizeof(*sv));
    groups=calloc(nw+1,sizeof(*groups));ids=calloc(nw,sizeof(*ids));
    if(!pm||!q||!eye||!pb||!pa||!hc||!e||!sv||!groups||!ids){
        st=OMX_E_MEMORY;goto done;
    }
    for(i=0;i<nw;++i){
        ids[i]=first+i;eye[i*nw+i].real=1;
        e[i]=cwf->eigen_ev[k*cwf->n_band+off+i]/ev+mu;
        for(a=0;a<nc;++a)pm[i*nc+a]=cwf->amn[(k*cwf->n_band+off+i)*nc+a];
    }
    st=omx_ks_build_shared_groups(e,nw,o->energy+first,nw,nw,deg,groups,nw+1,&ng);
    if(st!=OMX_OK)goto done;
    for(g=0;g<ng;++g)for(a=0;a<nc;++a)for(b=0;b<nc;++b){
        double complex old=0,now=0;
        for(i=groups[g];i<groups[g+1];++i){
            OMXInputComplex x=pm[i*nc+a],y=pm[i*nc+b];
            old+=conj(x.real+I*x.imag)*(y.real+I*y.imag);
            x=o->amn[i*nc+a];y=o->amn[i*nc+b];
            now+=conj(x.real+I*x.imag)*(y.real+I*y.imag);
        }
        if(!isfinite(creal(old))||!isfinite(cimag(old))||
           !isfinite(creal(now))||!isfinite(cimag(now))){st=OMX_E_NONFINITE;goto done;}
        gram=fmax(gram,cabs(old-now));
        if(cabs(old-now)>1e-7)OMX_FAILURE_DIAG("CWF_GROUP_FAILURE native=%zu group_band0=%zu:%zu a=%zu b=%zu old=(%.17g,%.17g) new=(%.17g,%.17g) diff=%.17g\n",o->ks.native_k_index,first+groups[g],first+groups[g+1],a,b,creal(old),cimag(old),creal(now),cimag(now),cabs(old-now));
    }
    /* Reference H is purely in band space; identity C/S is a coordinate
     * device for the existing polar kernel, not a physical AO reference. */
    OMXCWFPolarRequest pr={.n_ao=nw,.n_source_band=o->ks.n_band,.n_window=nw,.n_cwf=nc,
        .window_source_band_ids0=ids,.window_ids_capacity=nw,.energy_window_ha=e,.energy_capacity=nw,
        .a_weighted=pm,.c_window=eye,.s=eye,.a_capacity=nac,.c_capacity=n2,.s_capacity=n2,
        .q=q,.p_band=pb,.p_ao=pa,.h_cwf=hc,.q_capacity=nac,.p_band_capacity=n2,
        .p_ao_capacity=n2,.h_capacity=ncc,.singular_values=sv,.singular_capacity=nc};
    st=omx_cwf_polar_projectors(&pr,&pd);
    if(st!=OMX_OK)goto done;
    for(j=0;j<ncc;++j){
        double diff=hypot(hc[j].real-o->h_cwf[j].real,hc[j].imag-o->h_cwf[j].imag);
#ifdef OMX_ENABLE_CRPA_FIRST_DIAGNOSTIC
        if(!isfinite(diff)){st=OMX_E_NONFINITE;goto done;}
#endif
        hd=fmax(hd,diff);
    }
    printf("DIRECT_CWF_REFERENCE native=%zu weighted_block_gram=%.12g guide_Hcwf_Ha=%.12g independent_AO_projector=NOT_VERIFIED\n",
        o->ks.native_k_index,gram,hd);
    st=gram<=1e-7 && hd<=1e-6?OMX_OK:OMX_E_GEOMETRY;
    if(st!=OMX_OK && omx_crpa_first_cwf_allowed(gram,hd)){
        fprintf(stderr,"CRPA_FIRST_CWF_STRICT_FAIL native=%zu gram=%.17g hcwf=%.17g\n",
                o->ks.native_k_index,gram,hd);
        st=OMX_OK;
    }
    if(st!=OMX_OK)for(i=0;i<nw;++i)OMX_FAILURE_DIAG("CWF_WINDOW native=%zu band0=%zu E_ref_Ha=%.17g E_new_Ha=%.17g weight=%.17g\n",o->ks.native_k_index,first+i,e[i],o->energy[first+i],o->weights[i]);
done:
    free(pm);free(q);free(eye);free(pb);free(pa);free(hc);free(e);free(sv);free(groups);free(ids);
    return st;
}

#endif

static OMXStatus execute_impl(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,
    OMXP1G23Private12 *output,FILE **expected,size_t begin,size_t end,
    OMXP1G23OwnedConsumer consumer,void *context,char *err,size_t cap)
{
    OMXP1G23RunMetadata receipt={0};
    OMXP1G2FreshSCFSession session={0};
    OMXP1G2FreshKSManifest identity={0};
    OMXP1G2FreshFermiControls fermi={0};
    OMXP1G2FreshWindowSource window_source={0};
    OMXBandWindow window={0};
    OMXWindowMetadata wm={0};
    OMXBasis basis={0};
    OMXT2GExperimental t2g;
    OMXInputOpenMX reread={0};
    OMXInputPAO *pao=NULL;
    const char **sha=NULL;
    OMXOrbital *orb=NULL;
    OMXInputComplex *guide=NULL;
    double complex *g=NULL;
    size_t *selected_ao=NULL;
    double (*centers)[3]=NULL,t2g_centers[3][3];
    OMXP1G23FreshKSOwner *owners=NULL,gamma={0};
    OMXP1G23FreshSourceViewInput *views=NULL;
    OMXP1G23FreshKSOwnerRequest req={0};
    size_t n,nc,nao_guide,ns,ni,i,j,iw,memory;
    int found_gamma=0;
    OMXStatus st;
    const char *stage="reviewed provenance";
    if(!cfg || !m || !s || !input || !scf || !cwf || !full || (!output && !consumer))
        return OMX_E_NULL;
    if(begin>end || end>m->n_selected ||
       (consumer && (!omx_p1g23_manifest_generated(m) || output || expected)))return OMX_E_RANGE;
    const int direct=consumer || output->direct_destination;
#ifdef OMX_PRODUCTION_BUILD
    const int production=1;
    if(!m->production)return OMX_E_UNSUPPORTED;
#else
    const int production=0;
    if(m->production)return OMX_E_UNSUPPORTED;
#endif
    if(production){
        if(!consumer || !omx_p1g23_manifest_generated(m) ||
           (full->identity_plus_time_reversal && !m->production_mmn.path)){
            st=OMX_E_UNSUPPORTED;goto done;
        }
        stage="OpenMX total energy";
        st=omx_p1g23_read_total_energy(m->source_out.path,&receipt.total_energy_ha);
        if(st!=OMX_OK)goto done;
    }
#ifndef OMX_PRODUCTION_BUILD
    else{
        st=direct?
            omx_p1g23_require_reviewed_manifest(m,reviewed_sha):
            omx_p1g23_require_reviewed_receipt(m,reviewed_sha);
        if(st!=OMX_OK)goto done;
        st=direct?omx_p1g23_run_metadata_read_bound(m,&receipt):
            omx_p1g23_run_metadata_read(m,&receipt);
        if(st!=OMX_OK)goto done;
        st=omx_p1g23_run_metadata_check_spglib(&receipt,&full->spatial);
        if(st!=OMX_OK)goto done;
    }
#endif
    if(omx_p1g23_manifest_generated(m) && (!direct || !s->gamma_c)){
        st=OMX_E_UNSUPPORTED;goto done;
    }
    stage="dimensions";
    n=input->n_ao;nc=cwf->n_cwf;ns=input->n_species;ni=m->n_selected;
    if(!n || !nc || nc>n || !ns || !ni || input->cwf_guide_mode!=2 ||
       s->n_band!=n || s->selection.n_respack_irr!=ni ||
       s->selection.n_openmx_native!=m->n_native ||
       full->geometry.view.points.n_irr!=ni || !cfg->parallel.tile_rows ||
       !cfg->parallel.memory_limit_mib_per_rank ||
       omx_checked_multiply(cfg->parallel.memory_limit_mib_per_rank,1048576,&memory)!=OMX_OK ||
       omx_checked_multiply(n,nc,&nao_guide)!=OMX_OK ||
       nao_guide>SIZE_MAX/sizeof(*g) || ni>SIZE_MAX/sizeof(*owners) ||
       n>SIZE_MAX/sizeof(*orb) || ns>SIZE_MAX/sizeof(*pao)){
        st=OMX_E_RANGE;goto done;
    }
    pao=calloc(ns,sizeof(*pao));sha=calloc(ns,sizeof(*sha));
    orb=calloc(n,sizeof(*orb));guide=calloc(nao_guide,sizeof(*guide));
    g=calloc(nao_guide,sizeof(*g));selected_ao=calloc(nc,sizeof(*selected_ao));
    centers=calloc(nc,sizeof(*centers));owners=calloc(ni,sizeof(*owners));
    views=calloc(ni,sizeof(*views));
    if(!pao || !sha || !orb || !guide || !g || !selected_ao ||
       !centers || !owners || !views){st=OMX_E_MEMORY;goto done;}
#ifndef OMX_PRODUCTION_BUILD
    if(full->identity_plus_time_reversal){
        stage="independent physical center receipt";
        st=omx_p1g23_read_berry_centers(m,cwf,centers,nc);
        if(st!=OMX_OK)goto done;
    }
#endif
    stage="PAO and AO order";
    for(i=0;i<ns;++i){
        char path[4096];
        int len=snprintf(path,sizeof(path),"%s/%s.pao",
                         cfg->input.pao_directory,input->species[i].pao_stem);
        if(len<0 || (size_t)len>=sizeof(path)){st=OMX_E_RANGE;goto done;}
        for(j=0;j<m->n_pao;++j)if(!strcmp(path,m->pao[j].path))break;
        if(j==m->n_pao){st=OMX_E_GEOMETRY;goto done;}
        sha[i]=m->pao[j].sha256;
        st=omx_pao_read(path,&pao[i],err,cap);
        if(st!=OMX_OK)goto done;
    }
    st=omx_p1g3_fill_source_ao_order(input,scf,sha,ns,orb,n);
    if(st!=OMX_OK)goto done;
    basis=(OMXBasis){input->n_atom,n,input->ao_offsets,input->n_atom+1,orb,n};
    stage="guide";
    st=omx_p1g23_read_source_input(m->input.path,omx_p1g23_manifest_generated(m)?m->n_native:0,&reread,&t2g,err,cap);
    if(st!=OMX_OK)goto done;
#ifdef OMX_PRODUCTION_BUILD
    if(full->covariant){
        if(!m->covariant_guides){st=OMX_E_NULL;goto done;}
        memcpy(g,m->covariant_guides,nao_guide*sizeof(*g));
        st=OMX_OK;
    }else
#endif
    if(t2g.enabled){
        OMXP1G3T2GGuideRequest r={&t2g,input,&full->crystal,&basis,g,
                                   nao_guide,t2g_centers,3};
        if(nc!=3){st=OMX_E_GEOMETRY;goto done;}
        st=omx_p1g3_build_t2g_from_ao_coefficients(&r);
    }else{
        OMXP1G3OpenMXAOGuideRequest r={input,&full->crystal,&basis,g,
            nao_guide,selected_ao,nc,nc,0};
        st=omx_p1g3_build_openmx_ao_guides(&r);
    }
    if(st!=OMX_OK)goto done;
    for(i=0;i<nao_guide;++i)guide[i]=(OMXInputComplex){creal(g[i]),cimag(g[i])};
    stage="window and source AO map";
    if(input->cwf_window_kind==2){
        st=omx_p1g2_fresh_fermi_controls_read(m->input.path,input,&fermi);
        if(st!=OMX_OK)goto done;
    }
    session=(OMXP1G2FreshSCFSession){.input=input,.fresh_scfout=scf,
        .fresh_dat_sha256=m->input.sha256,.fresh_scfout_sha256=m->scfout.sha256,
        .fresh_ks_source_sha256=m->ks_source.sha256,
        .source_k_frac=(const double (*)[3])s->native_k_frac,.n_k=m->n_native,
        .k_capacity=m->n_native,.gamma_energy_ha=s->gamma_energy_ha,
        .n_gamma_band=n,.gamma_capacity=n,.ao_guides=guide,.guide_capacity=nao_guide,
        .fermi_kbt0_ev=fermi.kbt0_ev,.fermi_kbt1_ev=fermi.kbt1_ev,.fermi_bound=fermi.bound};
    identity=(OMXP1G2FreshKSManifest){1,m->input.sha256,m->scfout.sha256,
        m->ks_source.sha256,n,n,m->n_native,scf->chemical_potential_ha};
    window_source=(OMXP1G2FreshWindowSource){input,s->gamma_energy_ha,n,
        scf->chemical_potential_ha,fermi.kbt0_ev,fermi.kbt1_ev,fermi.bound};
    st=omx_p1g2_fresh_window_select(&window_source,nc,&window);
    if(st!=OMX_OK)goto done;
    if(production && m->auto_metadata){
        if(t2g.enabled){st=OMX_E_UNSUPPORTED;goto done;}
        st=production_window_metadata(m->ks_source.path,cwf,scf,&window,&wm,err,cap);
    }else{
        st=source_index_check(m->ks_source.path,scf,guide,nc,&window);
        if(st!=OMX_OK)goto done;
        st=omx_window_metadata_read_json(m->cwf_meta.path,&wm,err,cap);
        if(st==OMX_OK)st=omx_window_metadata_validate(&wm,cwf,scf,err,cap);
    }
    if(st!=OMX_OK)goto done;
    req=(OMXP1G23FreshKSOwnerRequest){.session=&session,.identity=&identity,
        .producer_scfout_sha256=m->scfout.sha256,.producer_ks_source_sha256=m->ks_source.sha256,
        .n_cwf=nc,.species_pao=pao,.n_species=ns,.lapack_direct=m->lapack_direct,
        .backend=omx_p1g23_manifest_backend(m),.gamma_cache=s->gamma_cache.valid?&s->gamma_cache:NULL,
        .gamma_native_id=m->gamma_native_index0,
        .run_manifest_sha256=reviewed_sha,.pw_cutoff_ry=2*cfg->wavefunctions.pw_cutoff_ha,
        .tile_g=cfg->parallel.tile_rows,.max_g_work_bytes=memory,
        .s_match_tol=1e-10,.relative_residual_tol=1e-7};
#ifdef OMX_PRODUCTION_BUILD
    if(full->covariant){
        req.covariant_raw=full->covariant_raw;
        req.covariant_crystal=&full->crystal;
        req.covariant_basis=&basis;
        req.covariant_group=&full->spatial;
    }
#endif
    if(m->backend==OMX_P1G23_KS_OPENMX_ELPA2_V3){
#ifdef OMX_ENABLE_ELPA2_DIRECT
        st=omx_p1g23_solver_live_bytes(n,nc,end>begin?end-begin:1,&req.solver_live_bytes);
        if(st!=OMX_OK)goto done;
#else
        st=OMX_E_UNSUPPORTED;goto done;
#endif
    }
    stage="selected KS/CWF physical binding";
    for(i=begin;i<end;++i){
        const OMXP1G23FreshKFileSet *k=&m->selected[i];
        OMXEIGCompare ec={0};OMXEIGDiagnostics ed={0};
        req.native_id=k->native_k_index0;req.evec_path=k->evec.path;req.eigen_path=k->eigen_ha.path;
        OMXELPA2Source expected_solver={0};
        if(omx_p1g23_manifest_generated(m)){
            if(req.native_id>=m->n_native){st=OMX_E_RANGE;goto done;}
            memcpy(expected_solver.input_sha256,m->input.sha256,65);
            memcpy(expected_solver.scfout_sha256,m->scfout.sha256,65);
            if(m->backend==OMX_P1G23_KS_OPENMX_ELPA2_V3)
                memcpy(expected_solver.contract_sha256,m->solver_contract.sha256,65);
            expected_solver.native_k0=k->native_k_index0;
            memcpy(expected_solver.k_frac,s->native_k_frac[k->native_k_index0],sizeof(expected_solver.k_frac));
            req.expected_solver_source=&expected_solver;
        }
        req.cached_gamma_c=omx_p1g23_manifest_generated(m) && req.native_id==m->gamma_native_index0?s->gamma_c:NULL;
        OMX_FAILURE_DIAG("SOURCE_BEGIN irr=%zu native=%zu\n",i,req.native_id);
        st=omx_p1g23_fresh_ks_owner_build(&req,&owners[i],err,cap);
        if(st!=OMX_OK){
#ifdef OMX_PRODUCTION_BUILD
            fprintf(stderr,"KS/CWF error: native=%zu stage=source_binding status=%d\n",req.native_id,(int)st);
#endif
            OMX_FAILURE_DIAG("SOURCE_FAILURE irr=%zu native=%zu stage=KS_CWF status=%d\n",i,req.native_id,(int)st);goto done;
        }
        views[i]=owners[i].view;
        if(req.native_id==m->gamma_native_index0)found_gamma=1;
        st=find_win(cwf,owners[i].ks.k_frac,&iw);
        if(st!=OMX_OK)goto done;
        if(wm.windows[iw].band_start!=owners[i].window.band_start ||
           wm.windows[iw].n_window_band!=owners[i].window.n_window_band){
            st=OMX_E_GEOMETRY;goto done;
        }
        ec=(OMXEIGCompare){cwf,iw,wm.amn_band_start,owners[i].energy,n,n,
                            scf->chemical_potential_ha,1e-6};
        st=omx_compare_openmx_cwf_eig(&ec,&ed);
        if(st!=OMX_OK)goto done;
#ifdef OMX_PRODUCTION_BUILD
        if((owners[i].window.band_start && owners[i].energy[owners[i].window.band_start]-owners[i].energy[owners[i].window.band_start-1]<=1.1*(1e-5/27.2113845)) ||
           (owners[i].window.band_start+owners[i].window.n_window_band<n &&
            owners[i].energy[owners[i].window.band_start+owners[i].window.n_window_band]-owners[i].energy[owners[i].window.band_start+owners[i].window.n_window_band-1]<=1.1*(1e-5/27.2113845))){
            stage="CWF window cuts degenerate group";st=OMX_E_UNSUPPORTED;goto done;
        }
#else
        if(omx_p1g23_manifest_generated(m)){
            st=compare_direct_cwf(cwf,&wm,iw,&owners[i],scf->chemical_potential_ha);
            if(st!=OMX_OK){stage="direct CWF reference";OMX_FAILURE_DIAG("SOURCE_FAILURE irr=%zu native=%zu stage=CWF_reference status=%d\n",i,req.native_id,(int)st);goto done;}
        }
#endif
    }
    if(!found_gamma && !omx_p1g23_manifest_generated(m)){
        req.native_id=m->gamma_native_index0;req.evec_path=m->gamma.evec.path;
        req.eigen_path=m->gamma.eigen_ha.path;
        st=omx_p1g23_fresh_ks_owner_build(&req,&gamma,err,cap);
        if(st!=OMX_OK)goto done;
    }
    stage="CWF centers";
    if(!full->identity_plus_time_reversal || production){
        int version=1;
#ifdef OMX_PRODUCTION_BUILD
        if(m->covariant_berry){
            /* Rank-owned PW shards do not require centers. Root calculates
             * them from the merged new CWF records before metadata I/O. */
            memset(centers,0,nc*sizeof(*centers));
        }else if(m->production_mmn.path){
            if(!m->production_berry_centers || t2g.enabled ||
               input->cwf_window_kind!=1 || !direct){
                st=OMX_E_UNSUPPORTED;goto done;
            }
            memcpy(centers,m->production_berry_centers,nc*sizeof(*centers));
            full->require_general_berry=!full->identity_plus_time_reversal;
#else
        st=omx_p1g23_center_receipt_version(m,&version);
        if(st!=OMX_OK)goto done;
        if(version==3){
            if(t2g.enabled || input->cwf_window_kind!=1 || !direct){
                st=OMX_E_UNSUPPORTED;goto done;
            }
            st=omx_p1g23_read_spatial_berry_centers(m,cwf,centers,nc);
            if(st!=OMX_OK)goto done;
            full->require_general_berry=1;
#endif
        }else if(version==1){
            st=omx_p1g23_read_site_centers_candidate(m,scf,&basis,&full->spatial,guide,nao_guide,
                                           nc,centers,nc,&full->require_center_stabilizer);
            if(st!=OMX_OK)goto done;
        }else{st=OMX_E_UNSUPPORTED;goto done;}
    }
    if(consumer){
        stage="rank-owned physical source consumer";
        st=consumer(views,ni,begin,end,&session,full,&basis,
            (const double (*)[3])centers,nc,receipt.total_energy_ha,context);
        goto done;
    }
#ifdef OMX_PRODUCTION_BUILD
    st=OMX_E_UNSUPPORTED;goto done;
#else
    if(!output->direct_destination){
        stage="source bytes before conversion";
        st=omx_p1g23_fresh_run_manifest_recheck(m,1);
        if(st!=OMX_OK)goto done;
    }
    if(expected){
        stage="official Reader expectations";
        st=omx_p1g23_reader_expectations(full,views,ni,
            (const double (*)[3])centers,nc,receipt.total_energy_ha,expected);
        if(st!=OMX_OK)goto done;
    }
    stage="derived execution";
    st=omx_p1g23_execute_derived_private(cfg->output.directory,&s->selection,
        views,ni,full,&basis,(const double (*)[3])centers,nc,
        receipt.total_energy_ha,1e-8,1e-10,1e-7,output);
    if(st!=OMX_OK)goto done;
    if(!output->direct_destination){
        stage="source bytes after conversion";
        st=omx_p1g23_fresh_run_manifest_recheck(m,1);
        if(st!=OMX_OK)omx_p1g23_private12_discard(output);
    }
#endif
done:
    if(st!=OMX_OK && expected && *expected){
        fclose(*expected);*expected=NULL;
    }
    if(st!=OMX_OK && err && cap && !*err)(void)snprintf(err,cap,"%s rejected",stage);
    if(owners)for(i=0;i<m->n_selected;++i)omx_p1g23_fresh_ks_owner_free(&owners[i]);
    omx_p1g23_fresh_ks_owner_free(&gamma);
    if(pao)for(i=0;i<input->n_species;++i)omx_pao_free(&pao[i]);
    omx_openmx_input_free(&reread);omx_window_metadata_free(&wm);
    free(pao);free(sha);free(orb);free(guide);free(g);free(selected_ao);free(centers);
    free(owners);free(views);
    return st;
}

OMXStatus omx_p1g23_cli_execute_private_expected(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,
    OMXP1G23Private12 *output,FILE **expected,char *err,size_t cap)
{
    return execute_impl(cfg,m,s,input,scf,cwf,full,reviewed_sha,
        output,expected,0,m?m->n_selected:0,NULL,NULL,err,cap);
}
OMXStatus omx_p1g23_cli_prepare_owned(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,size_t begin,size_t end,
    OMXP1G23OwnedConsumer consumer,void *context,char *err,size_t cap)
{
    if(!consumer)return OMX_E_NULL;
    return execute_impl(cfg,m,s,input,scf,cwf,full,reviewed_sha,
        NULL,NULL,begin,end,consumer,context,err,cap);
}
OMXStatus omx_p1g23_cli_execute_private(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshRunSelection *s,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,
    OMXP1G23Private12 *output,char *err,size_t cap)
{
    return omx_p1g23_cli_execute_private_expected(cfg,m,s,input,scf,cwf,full,
        reviewed_sha,output,NULL,err,cap);
}
