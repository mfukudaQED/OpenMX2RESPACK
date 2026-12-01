/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _XOPEN_SOURCE 700
#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_rank_shard.h"
#include "omx_private_scratch.h"
#include "omx_native.h"
#include <complex.h>
#include <fcntl.h>
#include <inttypes.h>
#include <math.h>
#ifndef OMX_PRODUCTION_BUILD
#include <openssl/evp.h>
#endif
#include <stdint.h>

#ifndef OMX_PRODUCTION_BUILD
enum { WFN,KG,NKM,CWF,NSTREAM };
static const char *const names[NSTREAM]={"wfn","kg","nkm","cwf"};
#endif

static int pin(const char *s)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    return s && strlen(s)==64 && strspn(s,"0123456789abcdef")==64;
#endif
}
static int empty(FILE *f)
{
    return f && fseeko(f,0,SEEK_END)==0 && ftello(f)==0 &&
           fseeko(f,0,SEEK_SET)==0;
}
static int end(FILE *f){return fgetc(f)==EOF && !ferror(f);}
static void interval(size_t n,size_t nr,size_t r,size_t *b,size_t *e)
{
    size_t q=n/nr,m=n%nr;
    *b=r*q+(r<m?r:m);*e=*b+q+(r<m);
}
static int private_dir(const char *path)
{
    char resolved[PATH_MAX];
    struct stat s;
    int fd;
    if(!path||!realpath(path,resolved)||strcmp(path,resolved)||
       !strcmp(resolved,"/tmp")||!strncmp(resolved,"/tmp/",5)||
       !strcmp(resolved,"/var/tmp")||!strncmp(resolved,"/var/tmp/",9)||
       !strcmp(resolved,"/dev/shm")||!strncmp(resolved,"/dev/shm/",9))return -1;
    fd=open(path,O_RDONLY|O_DIRECTORY|O_NOFOLLOW);
    if(fd<0)return -1;
    if(fstat(fd,&s)!=0||s.st_uid!=geteuid()||(s.st_mode&077)){
        close(fd);return -1;
    }
    return fd;
}
static FILE *file_at(int d,const char *name,int write)
{
    struct stat st;
    int fd=openat(d,name,write?(O_RDWR|O_CREAT|O_EXCL|O_NOFOLLOW):
                   (O_RDONLY|O_NOFOLLOW|O_NONBLOCK),0600);
    FILE *f;
    if(fd<0)return NULL;
    if(fstat(fd,&st)!=0||!S_ISREG(st.st_mode)||st.st_uid!=geteuid()||
       st.st_nlink!=1||(st.st_mode&077)){
        close(fd);return NULL;
    }
    f=fdopen(fd,write?"w+b":"rb");
    if(!f)close(fd);
    return f;
}
static OMXStatus validate(const OMXP1G23ShardRun *run,const OMXP1G23SerialRequest *r)
{
    size_t n;
    if(!run||!r||!r->points||!run->directory)return OMX_E_NULL;
    n=r->points->n_irr;
    if(!pin(run->source_sha256)||!pin(run->config_sha256)||!run->nranks||
       !n||!r->n_ks||!r->n_cwf||r->n_cwf>r->n_ks||
       !r->irreducible_g||r->irreducible_g_capacity<n||
       (r->source_index.native_by_respack_irr &&
        (r->source_index.mapping_capacity<n||!r->source_index.n_openmx_native)))
        return OMX_E_RANGE;
    for(size_t i=0;i<n;++i){
        const OMXGList *g=&r->irreducible_g[i];
        if(!g->g||!g->n_g||g->capacity<g->n_g||
           g->n_g>(size_t)INT32_MAX/16||
           g->n_g>SIZE_MAX/r->n_cwf/sizeof(double complex)||
           (r->source_index.native_by_respack_irr &&
            r->source_index.native_by_respack_irr[i]>=r->source_index.n_openmx_native))
            return OMX_E_RANGE;
    }
    return OMX_OK;
}
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_shard_seal.inc"
#endif
static int rank_dir(int root,size_t rank,int create)
{
    char name[64];struct stat st;
    int n=snprintf(name,sizeof(name),"rank-%zu",rank),fd;
    if(n<0||(size_t)n>=sizeof(name))return -1;
    if(create && mkdirat(root,name,0700)!=0)return -1;
    fd=openat(root,name,O_RDONLY|O_DIRECTORY|O_NOFOLLOW);
    if(fd>=0 && (fstat(fd,&st)!=0||st.st_uid!=geteuid()||(st.st_mode&077))){
        close(fd);return -1;
    }
    return fd;
}
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_shard_io.inc"
#else
/* Production: each owner expands the full-k orbits while its local PW
 * spool is still available. Root performs only ordered stream copies. */
enum { PROD_WFN,PROD_KG,PROD_NKM,PROD_WAN,PROD_UMAT,PROD_NSNB,PROD_COUNT };
static const char *const production_names[PROD_COUNT]={
    "wfn","kg","nkm","wan","umat","nsnb"
};

static OMXStatus full_interval(const OMXP1G23SerialRequest *r,
    size_t begin,size_t finish,size_t *first,size_t *last)
{
    size_t nf=r->points->n_full,ni=r->points->n_irr,prev=0;
    if(!r->map || r->map_capacity<nf || begin>finish || finish>ni)
        return OMX_E_RANGE;
    *first=nf;*last=nf;
    for(size_t k=0;k<nf;++k){
        size_t i=r->map[k].source_irr_index;
        if(i>=ni || (k && i<prev))return OMX_E_GEOMETRY;
        if(i>=begin && *first==nf)*first=k;
        if(i>=finish && *last==nf)*last=k;
        prev=i;
    }
    return *first<=*last?OMX_OK:OMX_E_GEOMETRY;
}

typedef struct {
    const OMXP1G23SerialRequest *request;
    FILE *spool;
    size_t next,end,last,count,capacity;
    double complex *buffer;
} ProductionSpool;

static OMXStatus load_production_cwf(size_t irr,const double complex **coeff,
    size_t *capacity,void *context)
{
    ProductionSpool *p=context;
    size_t count;
    if(irr==p->last){*coeff=p->buffer;*capacity=p->count;return OMX_OK;}
    if(irr!=p->next || irr>=p->end)return OMX_E_GEOMETRY;
    if(omx_checked_multiply(p->request->irreducible_g[irr].n_g,
        p->request->n_cwf,&count)!=OMX_OK || count>p->capacity)
        return OMX_E_CAPACITY;
    if(fread(p->buffer,sizeof(*p->buffer),count,p->spool)!=count)
        return OMX_E_RANGE;
    p->last=irr;p->next++;p->count=count;
    *coeff=p->buffer;*capacity=count;
    return OMX_OK;
}

static OMXStatus load_production_window(size_t irr,OMXP1G3SourceWindow *out,
    void *context)
{
    const OMXP1G23SerialRequest *r=context;
    if(!r->source_windows || irr>=r->source_window_count)return OMX_E_CAPACITY;
    *out=r->source_windows[irr];return OMX_OK;
}

OMXStatus omx_p1g23_production_shard_write(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *r,size_t rank)
{
    OMXStatus st=validate(run,r);
    FILE *files[PROD_COUNT]={0},*spool=NULL;
    int root=-1,dir=-1;
    size_t b,e,fb,fe,done=0,nwan=0,nwindow=0,max=0;
    ProductionSpool cache={0};
    OMXP1G23SerialRequest local;
    if(st!=OMX_OK)return st;
    if(rank>=run->nranks)return OMX_E_RANGE;
    interval(r->points->n_irr,run->nranks,rank,&b,&e);
    st=full_interval(r,b,e,&fb,&fe);
    if(st!=OMX_OK)return st;
    st=OMX_E_RANGE;
    root=private_dir(run->directory);if(root<0)goto done;
    dir=rank_dir(root,rank,1);if(dir<0)goto done;
    for(size_t i=0;i<PROD_COUNT;++i)
        if(!(files[i]=file_at(dir,production_names[i],1)))goto done;
    spool=omx_scratch_stream();if(!spool)goto done;
    local=*r;
    local.private_wfn=files[PROD_WFN];local.private_kg=files[PROD_KG];
    local.private_nkm=files[PROD_NKM];
    st=omx_p1g23_emit_irr_range(&local,b,e,run->source_sha256,spool,&done);
    if(st!=OMX_OK)goto done;
    st=OMX_E_RANGE;
    if(done!=e-b || fflush(spool)!=0 || fseeko(spool,0,SEEK_SET)!=0)goto done;
    for(size_t i=b;i<e;++i)if(r->irreducible_g[i].n_g>max)
        max=r->irreducible_g[i].n_g;
    if(omx_checked_multiply(max,r->n_cwf,&cache.capacity)!=OMX_OK ||
       cache.capacity>SIZE_MAX/sizeof(*cache.buffer)){
        st=OMX_E_OVERFLOW;goto done;
    }
    if(cache.capacity){
        cache.buffer=malloc(cache.capacity*sizeof(*cache.buffer));
        if(!cache.buffer){st=OMX_E_MEMORY;goto done;}
    }
    cache.request=r;cache.spool=spool;cache.next=b;cache.end=e;cache.last=SIZE_MAX;
    OMXP1G3WANFullStream wan={
        .points=r->points,.operations=r->operations,.n_operations=r->n_operations,
        .map=r->map,.map_capacity=r->map_capacity,
        .irreducible_g=r->irreducible_g,.irreducible_g_capacity=r->irreducible_g_capacity,
        .full_g=r->full_g,.full_g_capacity=r->full_g_capacity,
        .unitaries_by_full_k=r->unitaries_by_full_k,.unitary_count=r->unitary_count,
        .n_cwf=r->n_cwf,.load_source=load_production_cwf,.source_context=&cache,
        .private_empty_scratch=files[PROD_WAN],.completed_records=&nwan};
    st=omx_p1g3_stream_scalar_wan_range(&wan,fb,fe);
    if(st!=OMX_OK)goto done;
    if(nwan!=fe-fb||cache.next!=e||!end(spool)){st=OMX_E_GEOMETRY;goto done;}
    OMXP1G3WindowFullStream win={
        .points=r->points,.operations=r->operations,.n_operations=r->n_operations,
        .map=r->map,.map_capacity=r->map_capacity,
        .unitaries_by_full_k=r->unitaries_by_full_k,.unitary_count=r->unitary_count,
        .n_ks=r->n_ks,.n_cwf=r->n_cwf,
        .load_source=load_production_window,.source_context=(void *)r,
        .private_empty_umat=files[PROD_UMAT],.private_empty_nsnb=files[PROD_NSNB],
        .completed_full_k=&nwindow};
    st=omx_p1g3_stream_scalar_window_range(&win,fb,fe);
    if(st!=OMX_OK)goto done;
    if(nwindow!=fe-fb)st=OMX_E_GEOMETRY;
done:
    if(spool && fclose(spool)!=0 && st==OMX_OK)st=OMX_E_RANGE;
    for(size_t i=0;i<PROD_COUNT;++i)
        if(files[i] && fclose(files[i])!=0 && st==OMX_OK)st=OMX_E_RANGE;
    free(cache.buffer);
    if(dir>=0)close(dir);
    if(root>=0)close(root);
    return st;
}

static int stream_copy(FILE *in,FILE *out,uint64_t expected,int binary,int nonempty)
{
    struct stat sb;
    unsigned char buf[65536];
    size_t n;uint64_t count=0;
    int last=0;
    if(fstat(fileno(in),&sb)!=0 || sb.st_size<0)return 0;
    if(binary && (uint64_t)sb.st_size!=expected)return 0;
    if(nonempty!=(sb.st_size>0))return 0;
    while((n=fread(buf,1,sizeof(buf),in))!=0){
        if(count>UINT64_MAX-n || fwrite(buf,1,n,out)!=n)return 0;
        count+=n;last=buf[n-1];
    }
    return !ferror(in) && count==(uint64_t)sb.st_size &&
        (binary||!nonempty||last=='\n');
}

OMXStatus omx_p1g23_production_shards_merge(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *r)
{
    OMXStatus st=validate(run,r);
    FILE *out[PROD_COUNT];
    int root;
    if(st!=OMX_OK)return st;
    if(!r->completed_irr||!r->completed_full||!r->full_g||
        r->full_g_capacity<r->points->n_full||r->n_cwf>INT32_MAX)
        return OMX_E_RANGE;
    out[PROD_WFN]=r->private_wfn;out[PROD_KG]=r->private_kg;
    out[PROD_NKM]=r->private_nkm;out[PROD_WAN]=r->private_wan;
    out[PROD_UMAT]=r->private_umat;out[PROD_NSNB]=r->private_nsnb;
    for(size_t i=0;i<PROD_COUNT;++i){
        if(!empty(out[i]))return OMX_E_RANGE;
        for(size_t j=0;j<i;++j)if(out[i]==out[j])return OMX_E_DUPLICATE;
    }
    root=private_dir(run->directory);if(root<0)return OMX_E_RANGE;
    st=omx_native_write_i32_record(out[PROD_WFN],1);
    if(st==OMX_OK)st=omx_native_write_i32_record(out[PROD_WAN],(int32_t)r->n_cwf);
    if(st==OMX_OK && fprintf(out[PROD_UMAT],"%zu\n",r->n_cwf)<0)st=OMX_E_RANGE;
    for(size_t rank=0;st==OMX_OK && rank<run->nranks;++rank){
        size_t b,e,fb,fe;
        uint64_t wfn=0,wan=0;
        int dir;
        interval(r->points->n_irr,run->nranks,rank,&b,&e);
        st=full_interval(r,b,e,&fb,&fe);if(st!=OMX_OK)break;
        for(size_t k=b;k<e;++k){
            uint64_t record=16u*(uint64_t)r->irreducible_g[k].n_g+8u;
            if(r->n_ks>(UINT64_MAX-wfn)/record){st=OMX_E_OVERFLOW;break;}
            wfn+=record*r->n_ks;
        }
        for(size_t k=fb;st==OMX_OK&&k<fe;++k){
            size_t ng=r->full_g[k].n_g;
            if(!ng||ng>(size_t)INT32_MAX/16u/r->n_cwf||
                16u*(uint64_t)ng*r->n_cwf+8u>UINT64_MAX-wan){
                st=OMX_E_OVERFLOW;break;
            }
            wan+=16u*(uint64_t)ng*r->n_cwf+8u;
        }
        if(st!=OMX_OK)break;
        dir=rank_dir(root,rank,0);
        if(dir<0){st=OMX_E_RANGE;break;}
        for(size_t i=0;i<PROD_COUNT;++i){
            FILE *f=file_at(dir,production_names[i],0);
            int binary=i==PROD_WFN||i==PROD_WAN;
            uint64_t expected=i==PROD_WFN?wfn:wan;
            int nonempty=i<=PROD_NKM?b<e:fb<fe;
            int ok=f && stream_copy(f,out[i],expected,binary,nonempty);
            if(f && fclose(f)!=0)ok=0;
            if(!ok){st=OMX_E_RANGE;break;}
        }
        close(dir);
    }
    close(root);
    for(size_t i=0;i<PROD_COUNT;++i)
        if(fflush(out[i])!=0 && st==OMX_OK)st=OMX_E_RANGE;
    if(st==OMX_OK){*r->completed_irr=r->points->n_irr;
        *r->completed_full=r->points->n_full;}
    return st;
}

void omx_p1g23_production_shards_discard(const OMXP1G23ShardRun *run)
{
    int root=private_dir(run->directory);
    if(root<0)return;
    for(size_t rank=0;rank<run->nranks;++rank){
        char name[64];
        int dir=rank_dir(root,rank,0);
        if(dir<0)continue;
        for(size_t i=0;i<PROD_COUNT;++i)(void)unlinkat(dir,production_names[i],0);
        close(dir);
        if(snprintf(name,sizeof(name),"rank-%zu",rank)>0)
            (void)unlinkat(root,name,AT_REMOVEDIR);
    }
    close(root);
    (void)rmdir(run->directory);
}
#endif
