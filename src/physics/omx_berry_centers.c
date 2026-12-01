/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_berry_centers.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_native.h"
#include <sys/types.h>
#endif
#include <mkl_lapacke.h>
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef double complex Z;
typedef struct { long long d[3]; double b[3],length,weight; } Step;
typedef struct { size_t id; double length; } Order;

static void *alloc(size_t n,size_t bytes,size_t *budget)
{
    size_t count;
    if(omx_checked_multiply(n,bytes,&count)!=OMX_OK||count>*budget)
        return NULL;
    void *p=calloc(n,bytes);
    if(p)*budget-=count;
    return p;
}
static int cmp_order(const void *a,const void *b)
{
    double x=((const Order *)a)->length,y=((const Order *)b)->length;
    if(x!=y)return (x>y)-(x<y);
    size_t i=((const Order *)a)->id,j=((const Order *)b)->id;
    return (i>j)-(i<j);
}
static int same_step(const long long a[3],const long long b[3])
{
    return a[0]==b[0]&&a[1]==b[1]&&a[2]==b[2];
}

/* Shortest complete prefix of equal-length shells, as in the existing
 * finite-mesh center algorithm. No fit to atomic centers. */
static OMXStatus stencil(Step *s,size_t nn,size_t *budget)
{
    Order *order=alloc(nn,sizeof(*order),budget);
    size_t *shell=alloc(nn,sizeof(*shell),budget);
    double cols[12][9]={{0}},length[12]={0};
    size_t ns=0;
    OMXStatus st=OMX_E_GEOMETRY;
    if(!order||!shell){st=OMX_E_MEMORY;goto done;}
    for(size_t i=0;i<nn;++i){
        for(size_t j=0;j<3;++j)s[i].length+=s[i].b[j]*s[i].b[j];
        if(!isfinite(s[i].length)||s[i].length<=1e-20)goto done;
        order[i]=(Order){i,s[i].length};
    }
    qsort(order,nn,sizeof(*order),cmp_order);
    for(size_t j=0;j<nn;++j){
        size_t i=order[j].id;
        if(!ns||fabs(s[i].length-length[ns-1])>1e-9*fmax(s[i].length,1.0)){
            if(ns==12)goto done;
            length[ns++]=s[i].length;
        }
        shell[i]=ns-1;
        for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)
            cols[ns-1][3*a+b]+=s[i].b[a]*s[i].b[b];
    }
    for(size_t n=1;n<=ns&&n<=9;++n){
        double a[81]={0},rhs[9]={1,0,0,0,1,0,0,0,1},sv[9];
        lapack_int rank=0;
        for(size_t i=0;i<9;++i)for(size_t j=0;j<n;++j)a[i*n+j]=cols[j][i];
        if(LAPACKE_dgelsd(LAPACK_ROW_MAJOR,9,(lapack_int)n,1,a,
            (lapack_int)n,rhs,1,sv,9*DBL_EPSILON,&rank)!=0){st=OMX_E_RANGE;goto done;}
        if(rank!=(lapack_int)n)continue;
        int ok=1;
        for(size_t j=0;j<n;++j)if(!isfinite(rhs[j])||rhs[j]<-1e-12)ok=0;
        for(size_t i=0;i<9;++i){
            double x=0;
            for(size_t j=0;j<n;++j)x+=cols[j][i]*fmax(0.,rhs[j]);
            if(!isfinite(x)||fabs(x-(i%4==0?1.:0.))>1e-10)ok=0;
        }
        if(!ok)continue;
        for(size_t i=0;i<nn;++i)s[i].weight=shell[i]<n?fmax(0.,rhs[shell[i]]):0.;
        st=OMX_OK;break;
    }
done:
    free(order);free(shell);return st;
}

OMXStatus omx_berry_centers_mmn(const char *path,const OMXInputCWF *c,
    const OMXInputSCFOUT *scf,double (*centers)[3],size_t capacity,
    size_t budget,char *error,size_t cap)
{
    FILE *f=NULL;
    char header[4096];
    size_t nk,nb,nc,nn,nq,nlink,nd,nmn,grid_product=1,ns=0,first=SIZE_MAX;
    size_t *neighbor=NULL,*mesh_seen=NULL;
    long long (*key)[3]=NULL;
    Step *step=NULL;
    Z *q=NULL,*tmp=NULL,*diag=NULL;
    double (*result)[3]=NULL;
    OMXStatus st=OMX_E_GEOMETRY;
    const char *stage="input dimensions";
    if(!path||!c||!scf||!centers||!c->amn||!c->k_frac)return OMX_E_NULL;
    nk=c->n_k;nb=c->n_band;nc=c->n_cwf;
    if(!nk||!nc||nc>nb||nc>capacity||!c->has_mp_grid||!c->has_win_cell)
        goto done;
    for(size_t a=0;a<3;++a){
        if(!c->mp_grid[a]||c->mp_grid[a]>INT_MAX||
           omx_checked_multiply(grid_product,c->mp_grid[a],&grid_product)!=OMX_OK)
            goto done;
        for(size_t b=0;b<3;++b)
            if(!isfinite(c->win_cell_bohr[a][b])||
               !isfinite(scf->direct_bohr[a][b])||
               fabs(c->win_cell_bohr[a][b]-scf->direct_bohr[a][b])>1e-8)
                goto done;
    }
    if(grid_product!=nk)goto done;
    stage="MMN header";
    f=fopen(path,"r");
    if(!f){st=OMX_E_RANGE;goto done;}
    size_t mb,mk;
    if(!fgets(header,sizeof(header),f)||!strchr(header,'\n')||
       fscanf(f,"%zu%zu%zu",&mb,&mk,&nn)!=3||mb!=nb||mk!=nk||!nn)
        goto done;
    if(omx_checked_multiply(nb,nc,&nmn)!=OMX_OK||
       omx_checked_multiply(nk,nmn,&nq)!=OMX_OK||
       omx_checked_multiply(nk,nn,&nlink)!=OMX_OK||
       omx_checked_multiply(nlink,nc,&nd)!=OMX_OK){st=OMX_E_OVERFLOW;goto done;}
    stage="workspace";
    q=alloc(nq,sizeof(*q),&budget);tmp=alloc(nmn,sizeof(*tmp),&budget);
    diag=alloc(nd,sizeof(*diag),&budget);step=alloc(nn,sizeof(*step),&budget);
    key=alloc(nk,sizeof(*key),&budget);mesh_seen=alloc(nk,sizeof(*mesh_seen),&budget);
    neighbor=alloc(nlink,sizeof(*neighbor),&budget);
    result=alloc(nc,sizeof(*result),&budget);
    if(!q||!tmp||!diag||!step||!key||!mesh_seen||!neighbor||!result){
        st=OMX_E_MEMORY;goto done;
    }
    /* Bound the temporary thin-polar allocations in the shared SVD. */
    if(nmn>budget/sizeof(Z)||nc>SIZE_MAX/nc||
       nc*nc>(budget-nmn*sizeof(Z))/sizeof(Z)||
       nc>(budget-nmn*sizeof(Z)-nc*nc*sizeof(Z))/sizeof(double)){
        st=OMX_E_MEMORY;goto done;
    }
    stage="WIN mesh and exported AMN polar";
    for(size_t i=0;i<nk;++i){
        size_t id=0;
        for(size_t a=0;a<3;++a){
            double x=c->k_frac[i][a]*(double)c->mp_grid[a];
            if(!isfinite(x)||fabs(x)>INT_MAX||fabs(x-nearbyint(x))>1e-8)goto done;
            key[i][a]=(long long)nearbyint(x);
            long long g=(long long)c->mp_grid[a],v=key[i][a]%g;
            if(v<0)v+=g;
            id=id*c->mp_grid[a]+(size_t)v;
        }
        if(mesh_seen[id])goto done;
        mesh_seen[id]=1;
        st=omx_cwf_export_polar(c->amn+i*nmn,nb,nc,q+i*nmn);
        if(st!=OMX_OK)goto done;
        st=OMX_E_GEOMETRY;
    }
    for(size_t l=0;l<nlink;++l)neighbor[l]=SIZE_MAX;
    stage="MMN neighbor links";
    for(size_t l=0;l<nlink;++l){
        size_t i,j,idx;
        long long shift[3],d[3];
        if(fscanf(f,"%zu%zu%lld%lld%lld",&i,&j,&shift[0],&shift[1],&shift[2])!=5||
           !i||i>nk||!j||j>nk)goto done;
        --i;--j;
        for(size_t a=0;a<3;++a){
            if(shift[a]<INT_MIN||shift[a]>INT_MAX)goto done;
            d[a]=key[j][a]-key[i][a]+(long long)c->mp_grid[a]*shift[a];
        }
        if(!d[0]&&!d[1]&&!d[2])goto done;
        if(first==SIZE_MAX)first=i;
        for(idx=0;idx<ns;++idx)if(same_step(step[idx].d,d))break;
        if(idx==ns){
            if(i!=first||ns==nn)goto done;
            memcpy(step[ns++].d,d,sizeof(d));
        }
        if(neighbor[i*nn+idx]!=SIZE_MAX)goto done;
        neighbor[i*nn+idx]=j;
        memset(tmp,0,nmn*sizeof(*tmp));
        /* MMN is column-major. Form M Q_j without storing the KS matrix. */
        for(size_t b=0;b<nb;++b)for(size_t a=0;a<nb;++a){
            double re,im;
            if(fscanf(f,"%lf%lf",&re,&im)!=2||!isfinite(re)||!isfinite(im))
                goto done;
            Z z=re+I*im;
            for(size_t n=0;n<nc;++n)tmp[a*nc+n]+=z*q[j*nmn+b*nc+n];
        }
        for(size_t n=0;n<nc;++n){
            Z z=0;
            for(size_t a=0;a<nb;++a)z+=conj(q[i*nmn+a*nc+n])*tmp[a*nc+n];
            if(!isfinite(creal(z))||!isfinite(cimag(z))||cabs(z)<=1e-8)
                goto done;
            diag[(i*nn+idx)*nc+n]=z;
        }
    }
    if(ns!=nn||fscanf(f," %1s",header)!=EOF||ferror(f))goto done;
    if(fclose(f)!=0){f=NULL;st=OMX_E_RANGE;goto done;}
    f=NULL;
    for(size_t l=0;l<nn;++l){
        long long neg[3];
        size_t rev=0;
        for(size_t a=0;a<3;++a)neg[a]=-step[l].d[a];
        while(rev<nn&&!same_step(step[rev].d,neg))++rev;
        if(rev==nn)goto done;
        for(size_t i=0;i<nk;++i){
            size_t j=neighbor[i*nn+l];
            if(j>=nk||neighbor[j*nn+rev]!=i)goto done;
        }
        for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)
            step[l].b[b]+=(double)step[l].d[a]/c->mp_grid[a]*scf->reciprocal_inv_bohr[a][b];
    }
    stage="Cartesian stencil";
    st=stencil(step,nn,&budget);if(st!=OMX_OK)goto done;
    stage="Berry phase";
    for(size_t i=0;i<nk;++i)for(size_t l=0;l<nn;++l)for(size_t n=0;n<nc;++n){
        double phase=carg(diag[(i*nn+l)*nc+n]);
        for(size_t a=0;a<3;++a)
            result[n][a]-=step[l].weight*step[l].b[a]*phase/(double)nk;
    }
    for(size_t n=0;n<nc;++n)for(size_t a=0;a<3;++a)
        if(!isfinite(result[n][a])){st=OMX_E_NONFINITE;goto done;}
    memcpy(centers,result,nc*sizeof(*centers));
    st=OMX_OK;
done:
    if(st!=OMX_OK&&error&&cap)snprintf(error,cap,"Berry centers: %s",stage);
    if(f)fclose(f);
    free(q);free(tmp);free(diag);free(step);free(key);free(mesh_seen);
    free(neighbor);free(result);
    return st;
}

#ifdef OMX_PRODUCTION_BUILD
/* The writer and this reader use the same native CWF-major records.
 * Full-k G order is either lexicographic or its reverse (TR). */
static int gcmp(const OMXGIndex *a,const OMXGIndex *b)
{
    for(size_t d=0;d<3;++d)if(a->v[d]!=b->v[d])
        return a->v[d]<b->v[d]?-1:1;
    return 0;
}
static size_t asc_index(size_t i,const OMXGList *g)
{
    return gcmp(g->g,g->g+g->n_g-1)>0?g->n_g-1-i:i;
}
static double f64le(const unsigned char *p)
{
    uint64_t v=0;
    double x;
    for(size_t i=0;i<8;++i)v|=(uint64_t)p[i]<<(8*i);
    memcpy(&x,&v,sizeof(x));
    return x;
}
static Z coefficient(const unsigned char *p,size_t a,size_t ng,size_t g)
{
    p+=16*(a*ng+g);
    return f64le(p)+I*f64le(p+8);
}

/* Integer mesh keys retain the actual representative of k; only the
 * flattened lookup folds the point modulo reciprocal lattice vectors. */
static int mesh_key(const double k[3],const size_t mesh[3],long long key[3])
{
    for(size_t d=0;d<3;++d){
        double x=k[d]*(double)mesh[d],r=nearbyint(x);
        if(!isfinite(x)||fabs(x-r)>1e-8||fabs(r)>INT_MAX)return 0;
        key[d]=(long long)r;
    }
    return 1;
}
static size_t mesh_id(const long long key[3],const size_t mesh[3])
{
    size_t id=0;
    for(size_t d=0;d<3;++d){
        long long m=(long long)mesh[d],x=key[d]%m;
        if(x<0)x+=m;
        id=id*mesh[d]+(size_t)x;
    }
    return id;
}
static int read_wan(FILE *f,off_t pos,size_t bytes,unsigned char *data)
{
    size_t got=0;
    return fseeko(f,pos,SEEK_SET)==0 &&
        omx_native_read_record(f,data,bytes,&got)==OMX_OK && got==bytes;
}

/* MMN contributes only the mesh topology. The old gauge-dependent KS
 * matrix elements are skipped, never parsed as numerical input. */
static OMXStatus topology(const char *path,const OMXInputCWF *c,
    Step **steps,size_t *nstep,size_t *budget)
{
    FILE *f=fopen(path,"r");
    char line[4096],extra;
    size_t nb,nk,nn,nlink,nmatrix,first=SIZE_MAX,ns=0;
    Step *step=NULL;
    long long (*key)[3]=NULL;
    size_t *neighbors=NULL;
    OMXStatus st=OMX_E_GEOMETRY;
    if(!f)return OMX_E_RANGE;
    if(!fgets(line,sizeof(line),f)||!strchr(line,'\n')||
       !fgets(line,sizeof(line),f)||!strchr(line,'\n')||
       sscanf(line,"%zu%zu%zu %c",&nb,&nk,&nn,&extra)!=3||
       nb!=c->n_band||nk!=c->n_k||!nn||
       omx_checked_multiply(nk,nn,&nlink)!=OMX_OK||
       omx_checked_multiply(nb,nb,&nmatrix)!=OMX_OK)goto done;
    size_t local=*budget;
    step=alloc(nn,sizeof(*step),&local);
    key=alloc(nk,sizeof(*key),&local);
    neighbors=alloc(nlink,sizeof(*neighbors),&local);
    if(!step||!key||!neighbors){st=OMX_E_MEMORY;goto done;}
    for(size_t k=0;k<nk;++k)
        if(!mesh_key(c->k_frac[k],c->mp_grid,key[k]))goto done;
    for(size_t i=0;i<nlink;++i)neighbors[i]=SIZE_MAX;
    for(size_t l=0;l<nlink;++l){
        size_t i,j,z;
        long long shift[3],d[3];
        if(!fgets(line,sizeof(line),f)||!strchr(line,'\n')||
           sscanf(line,"%zu%zu%lld%lld%lld %c",&i,&j,shift,shift+1,shift+2,&extra)!=5||
           !i||i>nk||!j||j>nk)goto done;
        --i;--j;
        for(size_t a=0;a<3;++a){
            if(shift[a]<INT_MIN||shift[a]>INT_MAX)goto done;
            d[a]=key[j][a]-key[i][a]+(long long)c->mp_grid[a]*shift[a];
            /* Bound later mesh additions and reciprocal shifts. */
            if(d[a]<INT_MIN||d[a]>INT_MAX)goto done;
        }
        if(!d[0]&&!d[1]&&!d[2])goto done;
        if(first==SIZE_MAX)first=i;
        for(z=0;z<ns;++z)if(same_step(step[z].d,d))break;
        if(z==ns){
            if(i!=first||ns==nn)goto done;
            memcpy(step[ns++].d,d,sizeof(d));
        }
        if(neighbors[i*nn+z]!=SIZE_MAX)goto done;
        neighbors[i*nn+z]=j;
        for(size_t m=0;m<nmatrix;++m)
            if(!fgets(line,sizeof(line),f)||!strchr(line,'\n'))goto done;
    }
    if(ns!=nn||fscanf(f," %c",&extra)!=EOF||ferror(f))goto done;
    for(size_t l=0;l<nn;++l){
        long long neg[3];
        size_t rev=0;
        for(size_t a=0;a<3;++a)neg[a]=-step[l].d[a];
        while(rev<nn&&!same_step(step[rev].d,neg))++rev;
        if(rev==nn)goto done;
        for(size_t i=0;i<nk;++i){
            size_t j=neighbors[i*nn+l];
            if(j>=nk||neighbors[j*nn+rev]!=i)goto done;
        }
    }
    *steps=step;*nstep=nn;*budget-=nn*sizeof(*step);
    step=NULL;st=OMX_OK;
done:
    if(fclose(f)!=0&&st==OMX_OK)st=OMX_E_RANGE;
    free(step);free(key);free(neighbors);
    return st;
}

/* M_nn(k,b) = sum_G conj(C_nk(G)) C_n,k'(G+L), k+b=k'+L.
 * Outside either finite PW sphere the coefficient is zero. */
static OMXStatus diagonal_links(const OMXGList *a,const OMXGList *b,
    const unsigned char *x,const unsigned char *y,const int64_t shift[3],
    size_t nc,Z *link)
{
    size_t i=0,j=0,matches=0;
    memset(link,0,nc*sizeof(*link));
    while(i<a->n_g&&j<b->n_g){
        size_t ia=asc_index(i,a),jb=asc_index(j,b);
        OMXGIndex want=a->g[ia];
        for(size_t d=0;d<3;++d)want.v[d]+=shift[d];
        int cmp=gcmp(&want,&b->g[jb]);
        if(cmp<0){++i;continue;}
        if(cmp>0){++j;continue;}
        for(size_t n=0;n<nc;++n)
            link[n]+=conj(coefficient(x,n,a->n_g,ia))*coefficient(y,n,b->n_g,jb);
        ++i;++j;++matches;
    }
    if(!matches)return OMX_E_GEOMETRY;
    for(size_t n=0;n<nc;++n)
        if(!isfinite(creal(link[n]))||!isfinite(cimag(link[n]))||
           cabs(link[n])<=1e-8)return OMX_E_GEOMETRY;
    return OMX_OK;
}

OMXStatus omx_berry_centers_pw(const char *mmn,const OMXInputCWF *c,
    const OMXInputSCFOUT *scf,const OMXKPointSet *points,const OMXGList *g,
    FILE *wan,double (*centers)[3],size_t capacity,size_t budget,
    char *error,size_t cap)
{
    size_t nk,nc,nn=0,maxbytes=0,grid=1;
    long long (*key)[3]=NULL;
    size_t *lookup=NULL;
    off_t *offset=NULL;
    Step *step=NULL;
    unsigned char *x=NULL,*y=NULL;
    Z *link=NULL;
    double (*result)[3]=NULL;
    const char *stage="input mesh";
    OMXStatus st=OMX_E_GEOMETRY;
    if(!mmn||!c||!scf||!points||!g||!wan||!centers||!c->k_frac||
       !points->full||!c->has_mp_grid||!c->has_win_cell)return OMX_E_NULL;
    nk=c->n_k;nc=c->n_cwf;
    if(!nk||!nc||nc>capacity||nc>INT32_MAX||nk!=points->n_full||
       points->full_capacity<nk)return OMX_E_RANGE;
    for(size_t a=0;a<3;++a){
        if(!c->mp_grid[a]||c->mp_grid[a]>INT_MAX||
           omx_checked_multiply(grid,c->mp_grid[a],&grid)!=OMX_OK)goto done;
        for(size_t b=0;b<3;++b)
            if(!isfinite(c->win_cell_bohr[a][b])||
               !isfinite(scf->direct_bohr[a][b])||
               fabs(c->win_cell_bohr[a][b]-scf->direct_bohr[a][b])>1e-8)goto done;
    }
    if(grid!=nk)goto done;
    stage="MMN topology";
    st=topology(mmn,c,&step,&nn,&budget);
    if(st!=OMX_OK)goto done;
    st=OMX_E_GEOMETRY;
    for(size_t l=0;l<nn;++l)
        for(size_t a=0;a<3;++a)for(size_t b=0;b<3;++b)
            step[l].b[b]+=(double)step[l].d[a]/c->mp_grid[a]*scf->reciprocal_inv_bohr[a][b];
    stage="Cartesian stencil";
    st=stencil(step,nn,&budget);if(st!=OMX_OK)goto done;
    stage="native record index";
    key=alloc(nk,sizeof(*key),&budget);
    lookup=alloc(nk,sizeof(*lookup),&budget);
    offset=alloc(nk,sizeof(*offset),&budget);
    link=alloc(nc,sizeof(*link),&budget);
    result=alloc(nc,sizeof(*result),&budget);
    if(!key||!lookup||!offset||!link||!result){st=OMX_E_MEMORY;goto done;}
    for(size_t k=0;k<nk;++k)lookup[k]=SIZE_MAX;
    /* Check WIN and emitted meshes separately. The order need not agree. */
    for(size_t k=0;k<nk;++k){
        long long wk[3];
        if(!mesh_key(c->k_frac[k],c->mp_grid,wk)){st=OMX_E_GEOMETRY;goto done;}
        size_t id=mesh_id(wk,c->mp_grid);
        if(lookup[id]!=SIZE_MAX){st=OMX_E_DUPLICATE;goto done;}
        lookup[id]=k;
    }
    for(size_t k=0;k<nk;++k)lookup[k]=SIZE_MAX;
    uint64_t pos=12;
    for(size_t k=0;k<nk;++k){
        size_t bytes;
        if(!mesh_key(points->full[k].fractional,c->mp_grid,key[k])||
           !g[k].g||!g[k].n_g||g[k].capacity<g[k].n_g||
           omx_checked_multiply(g[k].n_g,nc,&bytes)!=OMX_OK||
           omx_checked_multiply(bytes,16,&bytes)!=OMX_OK||
           bytes>INT32_MAX||pos>INT64_MAX-8-(uint64_t)bytes){
            st=OMX_E_GEOMETRY;goto done;
        }
        size_t id=mesh_id(key[k],c->mp_grid);
        if(lookup[id]!=SIZE_MAX){st=OMX_E_DUPLICATE;goto done;}
        lookup[id]=k;offset[k]=(off_t)pos;pos+=bytes+8;
        if(bytes>maxbytes)maxbytes=bytes;
    }
    if(fflush(wan)!=0||fseeko(wan,0,SEEK_END)!=0||
       ftello(wan)<0||(uint64_t)ftello(wan)!=pos||fseeko(wan,0,SEEK_SET)!=0){
        st=OMX_E_RANGE;goto done;
    }
    unsigned char head[4];
    size_t got=0;
    if(omx_native_read_record(wan,head,sizeof(head),&got)!=OMX_OK||got!=4||
       ((uint32_t)head[0]|(uint32_t)head[1]<<8|(uint32_t)head[2]<<16|(uint32_t)head[3]<<24)!=(uint32_t)nc){
        st=OMX_E_GEOMETRY;goto done;
    }
    /* The native reader has one additional record-sized temporary. */
    if(maxbytes>budget/3){st=OMX_E_CAPACITY;goto done;}
    x=alloc(maxbytes,1,&budget);y=alloc(maxbytes,1,&budget);
    if(!x||!y){st=OMX_E_MEMORY;goto done;}
    stage="new CWF Berry links";
    for(size_t k=0;k<nk;++k){
        if(!read_wan(wan,offset[k],16*g[k].n_g*nc,x)){st=OMX_E_RANGE;goto done;}
        for(size_t l=0;l<nn;++l){
            if(step[l].weight==0)continue;
            long long neighbor[3];
            int64_t shift[3];
            for(size_t a=0;a<3;++a)neighbor[a]=key[k][a]+step[l].d[a];
            size_t j=lookup[mesh_id(neighbor,c->mp_grid)];
            if(j>=nk){st=OMX_E_GEOMETRY;goto done;}
            for(size_t a=0;a<3;++a){
                long long d=neighbor[a]-key[j][a],m=(long long)c->mp_grid[a];
                if(d%m){st=OMX_E_GEOMETRY;goto done;}
                shift[a]=d/m;
            }
            if(!read_wan(wan,offset[j],16*g[j].n_g*nc,y)){st=OMX_E_RANGE;goto done;}
            st=diagonal_links(g+k,g+j,x,y,shift,nc,link);
            if(st!=OMX_OK)goto done;
            for(size_t n=0;n<nc;++n)for(size_t a=0;a<3;++a)
                result[n][a]-=step[l].weight*step[l].b[a]*carg(link[n])/(double)nk;
        }
    }
    for(size_t n=0;n<nc;++n)for(size_t a=0;a<3;++a)
        if(!isfinite(result[n][a])){st=OMX_E_NONFINITE;goto done;}
    if(fseeko(wan,0,SEEK_END)!=0){st=OMX_E_RANGE;goto done;}
    memcpy(centers,result,nc*sizeof(*centers));
    st=OMX_OK;
done:
    if(st!=OMX_OK&&error&&cap)snprintf(error,cap,"Covariant Berry centers: %s",stage);
    free(step);free(key);free(lookup);free(offset);free(link);free(result);free(x);free(y);
    return st;
}
#endif
