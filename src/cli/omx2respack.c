/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#include "omx_config.h"
#include "omx_p1g23_hybrid_run.h"
#include "omx_p1g23_cli_execute.h"
#include "omx_p1g2_native_k_index.h"
#include "omx_private_scratch.h"
#include "omx_window.h"
#include "omx_berry_centers.h"
#include "omx_covariant.h"
#include "omx_p1g3_source_ao_order.h"
#include "omx_p1g3_openmx_ao_guide.h"
#include "omx_p1g3_t2g_ao_adapter.h"
#include <limits.h>
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

/* Relative input and output paths are relative to the working directory. */
static int canonicalize(char **path)
{
    char *p;
    if(!path || !*path || !**path)return 0;
    p=realpath(*path,NULL);
    if(!p)return 0;
    free(*path);*path=p;return 1;
}

static int canonical_output(char **path)
{
    char *copy=NULL,*parent=NULL,*out=NULL,*base,*slash;
    size_t n;
    if(!path||!*path||!**path)return 0;
    copy=strdup(*path);if(!copy)return 0;
    slash=strrchr(copy,'/');
    base=slash?slash+1:copy;
    if(!*base||!strcmp(base,".")||!strcmp(base,".."))goto done;
    if(slash){
        *slash=0;
        parent=realpath(*copy?copy:"/",NULL);
    }else parent=realpath(".",NULL);
    if(!parent)goto done;
    n=strlen(parent)+strlen(base)+2;
    out=malloc(n);
    if(out && snprintf(out,n,"%s%s%s",parent,
        !strcmp(parent,"/")?"":"/",base)<0){free(out);out=NULL;}
done:
    free(parent);free(copy);
    if(!out)return 0;
    free(*path);*path=out;return 1;
}

static OMXStatus path_ref(const char *path,OMXP1G23FreshFileRef *ref)
{
    if(!path||!ref)return OMX_E_NULL;
    ref->path=strdup(path);
    return ref->path?OMX_OK:OMX_E_MEMORY;
}



/* Read the actual integration mesh, not a mesh inferred from cutoff or
 * the k-point dimensions. Multiple identical records are harmless. */
static OMXStatus read_scf_grid(const char *path,size_t grid[3])
{
    FILE *f=fopen(path,"r");
    char *line=NULL;
    size_t capacity=0;
    OMXStatus st=OMX_E_RANGE;
    if(!f)return st;
    memset(grid,0,3*sizeof(*grid));
    while(getline(&line,&capacity,f)>=0){
        unsigned axis;
        size_t n;
        char extra;
        if(sscanf(line," Num.Grid%u. %zu %c",&axis,&n,&extra)==2){
            if(axis<1||axis>3||!n||n>INT32_MAX||
               (grid[axis-1]&&grid[axis-1]!=n))goto done;
            grid[axis-1]=n;
        }
    }
    if(!ferror(f)&&grid[0]&&grid[1]&&grid[2])st=OMX_OK;
done:
    free(line);
    if(fclose(f)!=0)st=OMX_E_RANGE;
    return st;
}

static OMXStatus prepare_covariant_group(OMXP1G23FreshRunManifest *m,
    const OMXProductionConfig *p,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    const OMXT2GExperimental *t2g,int rank,char *err,size_t errcap)
{
    OMXCrystal crystal={0};
    OMXBasis basis={0};
    OMXSpglibResult group={0};
    double (*frac)[3]=NULL;
    size_t *species=NULL,*selected=NULL;
    OMXOrbital *orb=NULL;
    const char **refs=NULL;
    double complex *guides=NULL;
    size_t n=input->n_ao,nc=cwf->n_cwf,ns=input->n_species,nac,limit,grid[3];
    OMXStatus st=OMX_E_RANGE;
    if(!n||!nc||nc>n||!ns||input->n_atom>SIZE_MAX/48||
       n>SIZE_MAX/sizeof(*orb)||ns>SIZE_MAX/sizeof(*refs)||
       omx_checked_multiply(n,nc,&nac)!=OMX_OK||
       nac>SIZE_MAX/sizeof(*guides)||
       omx_checked_multiply(p->parallel.memory_limit_mib_per_rank,1048576,&limit)!=OMX_OK)
        return st;
    orb=calloc(n,sizeof(*orb));refs=calloc(ns,sizeof(*refs));
    guides=calloc(nac,sizeof(*guides));selected=calloc(nc,sizeof(*selected));
    if(!orb||!refs||!guides||!selected){st=OMX_E_MEMORY;goto done;}
    /* These are the same run-local PAO roles agreed collectively later,
     * not claims of content hashing or external provenance. */
    for(size_t j=0;j<m->n_pao;++j)
        snprintf(m->pao[j].sha256,sizeof(m->pao[j].sha256),"session:pao:%zu",j);
    for(size_t i=0;i<ns;++i){
        char path[4096];
        int len=snprintf(path,sizeof(path),"%s/%s.pao",
            p->input.files.pao_directory,input->species[i].pao_stem);
        if(len<0||(size_t)len>=sizeof(path))goto done;
        for(size_t j=0;j<m->n_pao;++j)if(!strcmp(path,m->pao[j].path)){
            refs[i]=m->pao[j].sha256;break;
        }
        if(!refs[i])goto done;
    }
    st=omx_spglib_crystal_from_openmx(input,scf,&crystal,&frac,&species);
    if(st!=OMX_OK)goto done;
    st=omx_p1g3_fill_source_ao_order(input,scf,refs,ns,orb,n);
    if(st!=OMX_OK)goto done;
    basis=(OMXBasis){input->n_atom,n,input->ao_offsets,input->n_atom+1,orb,n};
    if(p->input.ao_linear_guides){
        if(t2g->enabled){st=OMX_E_UNSUPPORTED;goto done;}
        st=omx_covariant_read_guides(p->input.ao_linear_guides,&crystal,&basis,nc,guides,nac);
    }else if(t2g->enabled){
        double centers[3][3];
        if(nc!=3){st=OMX_E_GEOMETRY;goto done;}
        OMXP1G3T2GGuideRequest req={t2g,input,&crystal,&basis,guides,nac,centers,3};
        st=omx_p1g3_build_t2g_from_ao_coefficients(&req);
    }else{
        OMXP1G3OpenMXAOGuideRequest req={input,&crystal,&basis,guides,nac,selected,nc,nc,0};
        st=omx_p1g3_build_openmx_ao_guides(&req);
    }
    if(st!=OMX_OK)goto done;
    OMXSpglibRequest req={&crystal,m->spglib.path,m->symprec_bohr,48*input->n_atom};
    st=omx_spglib_discover(&req,&group);
    if(st==OMX_OK)st=omx_covariant_filter(&group,input->kgrid,1e-8);
    if(st==OMX_OK&&m->covariant_berry)st=omx_covariant_origin_group(&group,1e-8);
    if(st==OMX_OK)st=omx_covariant_filter_guides(&group,scf,&crystal,&basis,
        guides,nc,1e-8,limit);
    if(st==OMX_OK){
        st=read_scf_grid(p->input.openmx_output,grid);
        if(st!=OMX_OK&&err&&errcap)
            snprintf(err,errcap,"covariant requires consistent actual Num.Grid1/2/3 in OpenMX output");
    }
    if(st==OMX_OK)st=omx_covariant_filter_electronic(&group,scf,&crystal,&basis,
        cwf,grid,1e-8,limit,rank==0);
    if(st==OMX_OK){
        m->covariant_group=group;memset(&group,0,sizeof(group));
        m->covariant_guides=guides;guides=NULL;
    }
done:
    omx_spglib_free(&group);free(frac);free(species);free(orb);free(refs);
    free(guides);free(selected);return st;
}

static OMXStatus prepare(const char *config_path,OMXProductionConfig *p,
    OMXConfig *cfg,OMXP1G23FreshRunManifest *m,
    OMXP1G23FreshFileRef *config_id,OMXInputOpenMX *input,
    OMXInputSCFOUT *scf,OMXInputCWF *cwf,
    OMXP1G23FreshRunSelection *selection,int rank,char *err,size_t cap)
{
    OMXStatus st;
    OMXT2GExperimental t2g;
    OMXWindowMetadata win={0};
    double printed[3];
    char *absolute=NULL;
    OMXConfigInput *in=&p->input.files;
    char **paths[]={&in->openmx_input,&in->scfout,&in->pao_directory,
        &in->cwf_amn,&in->cwf_eig,&in->cwf_win,
        &p->input.openmx_output,&p->symmetry.spglib_library};
    st=omx_production_config_read_json(config_path,p,err,cap);
    if(st!=OMX_OK)return st;
    for(size_t i=0;i<sizeof(paths)/sizeof(paths[0]);++i){
        if(!canonicalize(paths[i])){
            snprintf(err,cap,"cannot resolve input path: %s",*paths[i]?*paths[i]:"(missing)");
            return OMX_E_RANGE;
        }
    }
    if(!!in->cwf_metadata != !!p->input.source_index){
        snprintf(err,cap,"specify both cwf_metadata and source_index, or omit both");
        return OMX_E_RANGE;
    }
    m->auto_metadata=!in->cwf_metadata;
    if(p->input.ao_linear_guides&&!canonicalize(&p->input.ao_linear_guides)){
        snprintf(err,cap,"cannot resolve AO linear guide path");
        return OMX_E_RANGE;
    }
    if(p->input.cwf_mmn){
        if(!canonicalize(&p->input.cwf_mmn)){
            snprintf(err,cap,"cannot resolve original MMN path");
            return OMX_E_RANGE;
        }
        st=path_ref(p->input.cwf_mmn,&m->production_mmn);
        if(st!=OMX_OK)return st;
    }
    if((in->cwf_metadata && !canonicalize(&in->cwf_metadata)) ||
       (p->input.source_index && !canonicalize(&p->input.source_index)) ||
       (p->input.openmx_stdout && !canonicalize(&p->input.openmx_stdout))){
        snprintf(err,cap,"cannot resolve CWF physical metadata or stdout path");
        return OMX_E_RANGE;
    }
    if(!canonical_output(&p->output.directory)||
       !isfinite(p->wavefunctions.pw_cutoff_ry/2.0)||
       p->wavefunctions.pw_cutoff_ry/2.0<=0.0){
        snprintf(err,cap,"invalid output parent or PW cutoff");
        return OMX_E_RANGE;
    }
    /* Config and shared immutable paths are compared directly across ranks. */
    absolute=realpath(config_path,NULL);
    if(!absolute)return OMX_E_RANGE;
    config_id->path=absolute;
    strcpy(config_id->sha256,"session:config");
    m->production=1;
    if(!strcmp(p->wavefunctions.ks_solver,"elpa2")){
#ifdef OMX_ENABLE_ELPA2_DIRECT
        m->backend=OMX_P1G23_KS_OPENMX_ELPA2_V3;
        strcpy(m->solver_contract.sha256,"session:elpa2");
#else
        snprintf(err,cap,"ELPA2 backend not built; use the optional ELPA2 binary");
        return OMX_E_UNSUPPORTED;
#endif
    }else{
        m->lapack_direct=1;m->backend=OMX_P1G23_KS_ZHEGVD_V2;
    }
    strcpy(m->run_id,"session:run");
    m->symprec_bohr=p->symmetry.symprec_bohr;
    m->include_time_reversal=p->symmetry.time_reversal;
    st=path_ref(in->openmx_input,&m->input);
    if(st==OMX_OK)st=path_ref(in->scfout,&m->scfout);
    if(st==OMX_OK)st=path_ref(m->auto_metadata?
        (p->input.openmx_stdout?p->input.openmx_stdout:p->input.openmx_output):
        p->input.source_index,&m->ks_source);
    if(st==OMX_OK)st=path_ref(p->input.openmx_output,&m->source_out);
    if(st==OMX_OK)st=path_ref(in->cwf_amn,&m->cwf_amn);
    if(st==OMX_OK)st=path_ref(in->cwf_eig,&m->cwf_eig);
    if(st==OMX_OK)st=path_ref(in->cwf_win,&m->cwf_win);
    if(st==OMX_OK && !m->auto_metadata)st=path_ref(in->cwf_metadata,&m->cwf_meta);
    if(st==OMX_OK)st=path_ref(p->symmetry.spglib_library,&m->spglib);
    if(st!=OMX_OK)return st;
    st=omx_p1g2_native_k_index_from_source_out(m->source_out.path,0,
        &m->n_native,printed,err,cap);
    if(st==OMX_OK)st=omx_p1g23_read_source_input(in->openmx_input,m->n_native,
        input,&t2g,err,cap);
    if(st==OMX_OK)st=omx_scfout_read_v3_verify_source(in->scfout,
        in->openmx_input,scf,err,cap);
    if(st==OMX_OK)st=omx_verify_scfout_input(input,scf,err,cap);
    if(st==OMX_OK)st=omx_verify_pao_directory(input,in->pao_directory,err,cap);
    if(st==OMX_OK)st=omx_cwf_read(in->cwf_amn,in->cwf_eig,in->cwf_win,cwf,err,cap);
    if(st==OMX_OK && !m->auto_metadata){
        st=omx_window_metadata_read_json(in->cwf_metadata,&win,err,cap);
        if(st==OMX_OK)st=omx_window_metadata_validate(&win,cwf,scf,err,cap);
    }
    if(st==OMX_OK && m->auto_metadata && t2g.enabled){
        snprintf(err,cap,"experimental T2G requires explicit physical metadata");
        st=OMX_E_UNSUPPORTED;
    }
    if(st==OMX_OK && m->production_mmn.path &&
        (t2g.enabled || input->cwf_window_kind!=1)){
        snprintf(err,cap,"Berry centers currently require standard AO/Poly");
        st=OMX_E_UNSUPPORTED;
    }
    omx_window_metadata_free(&win);
    if(st!=OMX_OK)return st;
    if(!cwf->has_mp_grid || input->cwf_guide_mode!=2 ||
        cwf->mp_grid[0]!=input->kgrid[0] || cwf->mp_grid[1]!=input->kgrid[1] ||
        cwf->mp_grid[2]!=input->kgrid[2]){
        snprintf(err,cap,"unsupported guide or incompatible k mesh");
        return OMX_E_GEOMETRY;
    }
    if(!input->n_species||input->n_species>SIZE_MAX/sizeof(*m->pao))
        return OMX_E_RANGE;
    m->pao=calloc(input->n_species,sizeof(*m->pao));
    if(!m->pao)return OMX_E_MEMORY;
    for(size_t i=0;i<input->n_species;++i){
        size_t j;
        char name[4096];
        int n=snprintf(name,sizeof(name),"%s/%s.pao",
            in->pao_directory,input->species[i].pao_stem);
        if(n<0||(size_t)n>=sizeof(name))return OMX_E_RANGE;
        for(j=0;j<m->n_pao;++j)if(!strcmp(name,m->pao[j].path))break;
        if(j<m->n_pao)continue;
        st=path_ref(name,&m->pao[m->n_pao]);
        if(st!=OMX_OK)return st;
        ++m->n_pao;
    }
    /* Borrow the production strings; the caller frees p, not cfg. */
    cfg->input=*in;
    cfg->wavefunctions.pw_cutoff_ha=p->wavefunctions.pw_cutoff_ry/2.0;
    const int tr_only=!strcmp(p->symmetry.mode,"time_reversal_only");
    const int covariant=!strcmp(p->symmetry.mode,"covariant");
    if(covariant && input->cwf_window_kind!=1){
        snprintf(err,cap,"covariant mode currently requires AO/Poly");
        return OMX_E_UNSUPPORTED;
    }
    m->covariant_berry=covariant&&m->production_mmn.path!=NULL;
    if(covariant){
        st=prepare_covariant_group(m,p,input,scf,cwf,&t2g,rank,err,cap);
        if(st!=OMX_OK){
            if(!err[0])snprintf(err,cap,"covariant electronic subgroup preparation failed: %d",(int)st);
            return st;
        }
    }
    cfg->kpoints.symmetry_source=covariant?"covariant":
        (tr_only?"identity_plus_time_reversal":"openmx_and_respack_verified");
    cfg->parallel=p->parallel;
    cfg->output=p->output;
    st=omx_p1g23_production_select(m,input,scf,cwf,tr_only,covariant,err,cap);
    if(st==OMX_OK)st=omx_p1g23_fresh_run_source_bind_deferred_gamma(m,cfg,
        input,cwf,scf,selection,err,cap);
    return st;
}


/* All physical inputs are shared and immutable for the duration of a run.
 * Compare actual settings and paths; no second file-content read is needed. */
static void mpi_check(int rc)
{
    if(rc!=MPI_SUCCESS){MPI_Abort(MPI_COMM_WORLD,1);abort();}
}

static OMXStatus collective_status(OMXStatus st)
{
    int a=(int)st,b;
    mpi_check(MPI_Allreduce(&a,&b,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD));
    return (OMXStatus)b;
}

static OMXStatus agree_value(int rank,const void *value,size_t n)
{
    unsigned char root[PATH_MAX];
    if(n>sizeof(root))return OMX_E_RANGE;
    if(rank==0)memcpy(root,value,n);
    mpi_check(MPI_Bcast(root,(int)n,MPI_BYTE,0,MPI_COMM_WORLD));
    return collective_status(memcmp(root,value,n)?OMX_E_GEOMETRY:OMX_OK);
}

static OMXStatus agree_string(int rank,const char *value)
{
    uint64_t n=value?(uint64_t)strlen(value)+1:0;
    OMXStatus st=agree_value(rank,&n,sizeof(n));
    if(st!=OMX_OK||!n)return st;
    if(n>PATH_MAX)return OMX_E_RANGE;
    return agree_value(rank,value,(size_t)n);
}

static OMXStatus share_input_ref(int rank,OMXP1G23FreshFileRef *ref,const char *role)
{
    struct stat sb;
    OMXStatus st=agree_string(rank,ref->path);
    if(st!=OMX_OK)return st;
    st=collective_status(!ref->path || stat(ref->path,&sb)!=0 ||
        !S_ISREG(sb.st_mode) ? OMX_E_RANGE : OMX_OK);
    if(st!=OMX_OK)return st;
    /* The role is scoped to this invocation, not a file checksum. */
    if(snprintf(ref->sha256,sizeof(ref->sha256),"session:%s",role)>=
       (int)sizeof(ref->sha256))return OMX_E_RANGE;
    return OMX_OK;
}

static OMXStatus share_input_identities(int rank,OMXProductionConfig *p,
    OMXP1G23FreshRunManifest *m,const OMXP1G23FreshFileRef *config_id,
    OMXStatus local)
{
    OMXStatus st=collective_status(local);
    if(st!=OMX_OK)return st;
#define VALUE(x) do {st=agree_value(rank,&(x),sizeof(x));if(st!=OMX_OK)return st;} while(0)
#define STR(x) do {st=agree_string(rank,(x));if(st!=OMX_OK)return st;} while(0)
    STR(config_id->path);
    STR(p->input.files.openmx_input);STR(p->input.files.scfout);
    STR(p->input.files.pao_directory);STR(p->input.files.cwf_amn);
    STR(p->input.files.cwf_eig);STR(p->input.files.cwf_win);
    STR(p->input.files.cwf_metadata);STR(p->input.openmx_output);
    STR(p->input.openmx_stdout);STR(p->input.source_index);STR(p->input.cwf_mmn);
    STR(p->input.ao_linear_guides);
    STR(p->symmetry.mode);STR(p->symmetry.spglib_library);
    STR(p->wavefunctions.ks_solver);STR(p->wavefunctions.center_definition);
    STR(p->parallel.mpi_work_domain);STR(p->parallel.omp_work_domain);
    STR(p->output.directory);
    VALUE(p->symmetry.symprec_bohr);VALUE(p->symmetry.time_reversal);
    VALUE(p->wavefunctions.pw_cutoff_ry);VALUE(p->parallel.tile_rows);
    VALUE(p->parallel.memory_limit_mib_per_rank);VALUE(p->output.overwrite);
    VALUE(p->output.verify_native_reader);VALUE(m->n_pao);
#undef STR
#undef VALUE
    st=share_input_ref(rank,&m->input,"input");
    if(st==OMX_OK)st=share_input_ref(rank,&m->scfout,"scfout");
    if(st==OMX_OK)st=share_input_ref(rank,&m->ks_source,"ks-source");
    for(size_t i=0;st==OMX_OK&&i<m->n_pao;++i){
        char role[48];
        snprintf(role,sizeof(role),"pao:%zu",i);
        st=share_input_ref(rank,&m->pao[i],role);
    }
    return st;
}

/* Compute the finite-mesh centers once, with no external review
 * receipt. The normal owned transport still checks all physical U. */
static OMXStatus prepare_berry(int rank,OMXP1G23FreshRunManifest *m,
    const OMXConfig *cfg,const OMXInputCWF *cwf,const OMXInputSCFOUT *scf,
    OMXStatus local,char *err,size_t cap)
{
    size_t bytes;
    OMXStatus st=collective_status(local);
    if(st!=OMX_OK)return st;
    uint64_t shape[4]={(uint64_t)!!m->production_mmn.path,
        cwf->n_k,cwf->n_band,cwf->n_cwf},expected[4];
    memcpy(expected,shape,sizeof(shape));
    mpi_check(MPI_Bcast(expected,4,MPI_UINT64_T,0,MPI_COMM_WORLD));
    st=collective_status(memcmp(shape,expected,sizeof(shape))?OMX_E_GEOMETRY:OMX_OK);
    if(st!=OMX_OK||!m->production_mmn.path||m->covariant_berry)return st;
    if(!cwf->n_cwf||cwf->n_cwf>INT_MAX/3||
       omx_checked_multiply(cfg->parallel.memory_limit_mib_per_rank,1048576,&bytes)!=OMX_OK)
        st=OMX_E_RANGE;
    if(st==OMX_OK){
        m->production_berry_centers=calloc(cwf->n_cwf,sizeof(*m->production_berry_centers));
        if(!m->production_berry_centers)st=OMX_E_MEMORY;
    }
    st=collective_status(st);if(st!=OMX_OK)return st;
    if(rank==0)st=omx_berry_centers_mmn(m->production_mmn.path,cwf,scf,
        m->production_berry_centers,cwf->n_cwf,bytes,err,cap);
    st=collective_status(st);if(st!=OMX_OK)return st;
    mpi_check(MPI_Bcast(m->production_berry_centers,(int)(3*cwf->n_cwf),
        MPI_DOUBLE,0,MPI_COMM_WORLD));
    return OMX_OK;
}

int main(int argc,char **argv)
{
    OMXProductionConfig p={0};
    OMXConfig cfg={0};
    OMXP1G23FreshRunManifest m={0};
    OMXP1G23FreshRunSelection selection={0};
    OMXP1G23FreshFileRef config_id={0};
    OMXInputOpenMX input={0};
    OMXInputSCFOUT scf={0};
    OMXInputCWF cwf={0};
    OMXP1G23Private12 output={0};
    char err[1024]={0};
    OMXStatus st;
    int owned=0,rank=0;
    if(argc!=2||!strcmp(argv[1],"--help")){
        fprintf(argc==2?stdout:stderr,"Usage: omx2respack CONFIG.json\n");
        return argc==2?0:2;
    }
    if(!getenv("OMP_NUM_THREADS"))omp_set_num_threads(1);
    omp_set_dynamic(0);
    st=omx_p1g23_mpi_init(&argc,&argv,&owned);
    if(st!=OMX_OK||!owned){if(owned)MPI_Finalize();return 1;}
    if(MPI_Comm_rank(MPI_COMM_WORLD,&rank)!=MPI_SUCCESS){
        MPI_Abort(MPI_COMM_WORLD,1);return 1;
    }
    st=prepare(argv[1],&p,&cfg,&m,&config_id,&input,&scf,&cwf,&selection,
        rank,err,sizeof(err));
    st=share_input_identities(rank,&p,&m,&config_id,st);
    st=prepare_berry(rank,&m,&cfg,&cwf,&scf,st,err,sizeof(err));
    output.direct_destination=1;
    st=omx_p1g23_hybrid_execute(MPI_COMM_WORLD,&cfg,&config_id,&m,&selection,
        &input,&scf,&cwf,st,&output,NULL,err,sizeof(err));
    if(MPI_Finalize()!=MPI_SUCCESS)st=OMX_E_UNSUPPORTED;
    if(rank==0&&st==OMX_OK){
        st=omx_p1g23_private12_complete_written(&output);
        if(st==OMX_OK)printf("OpenMX to RESPACK conversion complete: %s\n",cfg.output.directory);
    }
    if(st!=OMX_OK)fprintf(stderr,"omx2respack: rank %d error %d %s\n",
        rank,(int)st,err);
    omx_p1g23_private12_discard(&output);
    omx_p1g23_fresh_run_source_free(&selection);
    omx_p1g23_fresh_run_manifest_free(&m);
    free(config_id.path);
    omx_cwf_free(&cwf);omx_scfout_free(&scf);omx_openmx_input_free(&input);
    omx_production_config_free(&p);
    return st==OMX_OK?0:1;
}
