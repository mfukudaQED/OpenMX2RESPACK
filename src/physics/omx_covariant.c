/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_covariant.h"
#include "omx_p1g3_real_angular.h"
#include "omx_p1g3_angular_blocks.h"
#include "omx_p1g3_ao_symmetry.h"
#include "omx_p1g3_guide_rep.h"
#include "omx_p1g3_ao_linear_guide.h"
#include "omx_p1g3_spglib_cwf.h"
#include <ctype.h>
#include <stdio.h>
#include <mkl_cblas.h>
#include <mkl_lapacke.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    size_t atom, neighbor, block;
    int32_t r[3];
} BlockKey;

static int keycmp(const void *va, const void *vb)
{
    const BlockKey *a=va, *b=vb;
    if(a->atom!=b->atom)return a->atom<b->atom?-1:1;
    if(a->neighbor!=b->neighbor)return a->neighbor<b->neighbor?-1:1;
    for(size_t d=0;d<3;++d)
        if(a->r[d]!=b->r[d])return a->r[d]<b->r[d]?-1:1;
    return 0;
}

void omx_covariant_free(OMXCovariantHS *w)
{
    if(!w)return;
    free(w->scf.h);free(w->scf.s);
    memset(w,0,sizeof(*w));
}

static int closed(const OMXSpglibResult *g,double tol)
{
    size_t na=g->n_atom, ng=g->n_operations;
    int identity=0;
    for(size_t a=0;a<ng;++a){
        int isid=1;
        if(g->operations[a].time_reversal)return 0;
        for(size_t i=0;i<3;++i){
            double x=g->operations[a].fractional_translation[i];
            if(!isfinite(x))return 0;
            isid &= fabs(x-nearbyint(x))<=tol;
            for(size_t j=0;j<3;++j)isid &= g->direct[a][i][j]==(i==j);
        }
        for(size_t i=0;i<na;++i){
            if(g->atom_map[a*na+i]>=na)return 0;
            isid &= g->atom_map[a*na+i]==i;
        }
        identity|=isid;
    }
    if(!identity)return 0;
    for(size_t a=0;a<ng;++a)for(size_t b=0;b<ng;++b){
        int64_t r[3][3]={{0}};
        double t[3];
        for(size_t i=0;i<3;++i){
            t[i]=g->operations[a].fractional_translation[i];
            for(size_t j=0;j<3;++j){
                t[i]+=(double)g->direct[a][i][j]*g->operations[b].fractional_translation[j];
                for(size_t k=0;k<3;++k)
                    r[i][k]+=(int64_t)g->direct[a][i][j]*g->direct[b][j][k];
            }
        }
        int found=0;
        for(size_t c=0;c<ng&&!found;++c){
            int same=1;
            for(size_t i=0;i<3;++i){
                double d=t[i]-g->operations[c].fractional_translation[i];
                same &= isfinite(d)&&fabs(d-nearbyint(d))<=tol;
                for(size_t j=0;j<3;++j)same &= r[i][j]==g->direct[c][i][j];
            }
            for(size_t i=0;i<na&&same;++i)
                same &= g->atom_map[c*na+i]==g->atom_map[a*na+g->atom_map[b*na+i]];
            found=same;
        }
        if(!found)return 0;
    }
    return 1;
}

static OMXStatus covariant_transform(const OMXInputSCFOUT *raw,
    const OMXCrystal *crystal,const OMXBasis *basis,
    const OMXSpglibResult *group,double tol,OMXCovariantHS *out,unsigned char *screen)
{
    OMXStatus st=OMX_E_RANGE;
    OMXCovariantHS w={0};
    BlockKey *keys=NULL;
    double complex **local=NULL;
    size_t *cap=NULL;
    int32_t (*shift)[3]=NULL;
    unsigned char *occupied=NULL;
    size_t na=0;
    if(!raw||!crystal||!basis||!group||!out)return OMX_E_NULL;
    na=raw->n_atom;
    if(out->scf.h||out->scf.s||!na||!raw->n_block||!raw->n_coeff||
       !raw->h||!raw->s||!raw->blocks||!raw->translations||
       !raw->ao_offsets||!raw->ao_per_atom||raw->version!=3||raw->spin||
       group->n_atom!=na||crystal->n_atom!=na||basis->n_atom!=na||
       basis->n_ao!=raw->n_ao||!group->n_operations||!group->operations||
       !group->direct||!group->atom_map||group->n_operations>SIZE_MAX/na||
       !isfinite(tol)||tol<=0||tol>1e-6||
       raw->n_coeff>SIZE_MAX/sizeof(double)||
       raw->n_block>SIZE_MAX/sizeof(*keys)||na>SIZE_MAX/sizeof(*local)||
       na>SIZE_MAX/sizeof(*shift))return OMX_E_RANGE;
    st=omx_validate_basis(crystal,basis);if(st!=OMX_OK)return st;
    for(size_t g=0;g<group->n_operations;++g){
        st=omx_kmap_validate_crystal_operation(crystal,&group->operations[g],
            (const int32_t (*)[3])group->direct[g],tol);
        if(st!=OMX_OK)return st;
    }
    if(!closed(group,tol))return OMX_E_GEOMETRY;
    w.scf=*raw;w.scf.h=calloc(raw->n_coeff,sizeof(double));
    w.scf.s=calloc(raw->n_coeff,sizeof(double));
    keys=calloc(raw->n_block,sizeof(*keys));local=calloc(na,sizeof(*local));
    cap=calloc(na,sizeof(*cap));shift=calloc(na,sizeof(*shift));
    occupied=calloc(raw->n_coeff,1);
    if(!w.scf.h||!w.scf.s||!keys||!local||!cap||!shift||!occupied){
        st=OMX_E_MEMORY;goto done;
    }
    for(size_t a=0;a<na;++a){
        size_t n=raw->ao_per_atom[a];
        if(!n||omx_checked_multiply(n,n,&cap[a])!=OMX_OK||
           cap[a]>SIZE_MAX/sizeof(**local)){st=OMX_E_OVERFLOW;goto done;}
        local[a]=calloc(cap[a],sizeof(**local));
        if(!local[a]){st=OMX_E_MEMORY;goto done;}
    }
    for(size_t b=0;b<raw->n_block;++b){
        const OMXInputHSBlock *v=raw->blocks+b;
        size_t count;
        if(v->atom>=na||v->neighbor>=na||v->translation>raw->n_cell||
           v->rows!=raw->ao_per_atom[v->atom]||v->cols!=raw->ao_per_atom[v->neighbor]||
           omx_checked_multiply(v->rows,v->cols,&count)!=OMX_OK||
           v->offset>raw->n_coeff||count>raw->n_coeff-v->offset){
            st=OMX_E_GEOMETRY;goto done;
        }
        keys[b].atom=v->atom;keys[b].neighbor=v->neighbor;keys[b].block=b;
        memcpy(keys[b].r,raw->translations[v->translation],sizeof(keys[b].r));
        for(size_t i=0;i<count;++i){
            size_t j=v->offset+i;
            if(occupied[j]||!isfinite(raw->h[j])||!isfinite(raw->s[j])){
                st=OMX_E_GEOMETRY;goto done;
            }
            occupied[j]=1;
        }
    }
    for(size_t i=0;i<raw->n_coeff;++i)if(!occupied[i]){
        st=OMX_E_GEOMETRY;goto done;
    }
    qsort(keys,raw->n_block,sizeof(*keys),keycmp);
    for(size_t b=1;b<raw->n_block;++b)if(!keycmp(keys+b-1,keys+b)){
        st=OMX_E_DUPLICATE;goto done;
    }
    for(size_t g=0;g<group->n_operations;++g){
        if(screen){
            if(!screen[g])continue;
            memset(w.scf.h,0,raw->n_coeff*sizeof(double));
            memset(w.scf.s,0,raw->n_coeff*sizeof(double));
        }
        const double divisor=screen?1.0:(double)group->n_operations;
        double complex d[4][49]={{0}};
        OMXP1G3AngularRepresentation rep[4];
        const int32_t (*rot)[3]=(const int32_t (*)[3])group->direct[g];
        const size_t *map=group->atom_map+g*na;
        for(int l=0;l<=3;++l){
            size_t n=(size_t)(2*l+1);
            st=omx_p1g3_real_angular_rotation(raw,rot,l,tol,d[l],n*n);
            if(st!=OMX_OK)goto done;
            rep[l]=(OMXP1G3AngularRepresentation){l,d[l],n*n};
        }
        st=omx_p1g3_build_local_angular_blocks(crystal,basis,rep,4,local,cap,na,tol);
        if(st!=OMX_OK)goto done;
        for(size_t a=0;a<na;++a){
            if(crystal->atom_species[a]!=crystal->atom_species[map[a]]){
                st=OMX_E_GEOMETRY;goto done;
            }
            for(size_t i=0;i<3;++i){
                double x=group->operations[g].fractional_translation[i]-crystal->atom_frac[map[a]][i];
                for(size_t j=0;j<3;++j)x+=rot[i][j]*crystal->atom_frac[a][j];
                double y=nearbyint(x);
                if(!isfinite(x)||fabs(x-y)>tol||y<INT32_MIN||y>INT32_MAX){
                    st=OMX_E_GEOMETRY;goto done;
                }
                shift[a][i]=(int32_t)y;
            }
        }
        for(size_t b=0;b<raw->n_block;++b){
            const BlockKey *v=keys+b;
            BlockKey dst={.atom=map[v->atom],.neighbor=map[v->neighbor]};
            for(size_t i=0;i<3;++i){
                int64_t x=(int64_t)shift[v->neighbor][i]-shift[v->atom][i];
                for(size_t j=0;j<3;++j)x+=(int64_t)rot[i][j]*v->r[j];
                if(x<INT32_MIN||x>INT32_MAX){st=OMX_E_RANGE;goto done;}
                dst.r[i]=(int32_t)x;
            }
            const BlockKey *found=bsearch(&dst,keys,raw->n_block,sizeof(*keys),keycmp);
            const OMXInputHSBlock *a=raw->blocks+v->block;
            if(!found){
                int zero=1;
                for(size_t i=0;i<a->rows*a->cols;++i)
                    zero &= raw->h[a->offset+i]==0&&raw->s[a->offset+i]==0;
                if(zero)continue;
                if(screen){screen[g]=0;break;}
                st=OMX_E_GEOMETRY;goto done;
            }
            const OMXInputHSBlock *z=raw->blocks+found->block;
            if(z->rows!=a->rows||z->cols!=a->cols){st=OMX_E_GEOMETRY;goto done;}
            const double complex *u=local[v->atom],*vrot=local[v->neighbor];
            for(size_t i=0;i<a->rows;++i)for(size_t j=0;j<a->cols;++j){
                size_t src=a->offset+i*a->cols+j;
                double h=raw->h[src]/divisor;
                double s=raw->s[src]/divisor;
                if(h==0&&s==0)continue;
                for(size_t x=0;x<z->rows;++x){
                    double ax=creal(u[i*z->rows+x]);
                    if(ax==0)continue;
                    for(size_t y=0;y<z->cols;++y){
                        double c=ax*creal(vrot[j*z->cols+y]);
                        size_t dest=z->offset+x*z->cols+y;
                        w.scf.h[dest]+=c*h;w.scf.s[dest]+=c*s;
                    }
                }
            }
        }
        if(screen&&screen[g]){
            /* Selection only: never use these tolerances as EIG acceptance. */
            for(size_t i=0;i<raw->n_coeff;++i){
                double dh=fabs(w.scf.h[i]-raw->h[i]),ds=fabs(w.scf.s[i]-raw->s[i]);
                if(!isfinite(dh)||!isfinite(ds)){st=OMX_E_NONFINITE;goto done;}
                if(dh>1e-6||ds>1e-8){screen[g]=0;break;}
            }
        }
    }
    if(screen){st=OMX_OK;goto done;}
    /* Hermitize only the private symmetry-averaged real-space blocks. */
    for(size_t b=0;b<raw->n_block;++b){
        const BlockKey *v=keys+b;
        BlockKey reverse={.atom=v->neighbor,.neighbor=v->atom};
        for(size_t d=0;d<3;++d){
            if(v->r[d]==INT32_MIN){st=OMX_E_RANGE;goto done;}
            reverse.r[d]=-v->r[d];
        }
        const BlockKey *rev=bsearch(&reverse,keys,raw->n_block,sizeof(*keys),keycmp);
        if(!rev){st=OMX_E_GEOMETRY;goto done;}
        const OMXInputHSBlock *a=raw->blocks+v->block,*z=raw->blocks+rev->block;
        for(size_t i=0;i<a->rows;++i)for(size_t j=0;j<a->cols;++j){
            size_t x=a->offset+i*a->cols+j,y=z->offset+j*z->cols+i;
            if(x<=y){
                double h=0.5*w.scf.h[x]+0.5*w.scf.h[y];
                double t=0.5*w.scf.s[x]+0.5*w.scf.s[y];
                w.scf.h[x]=w.scf.h[y]=h;
                w.scf.s[x]=w.scf.s[y]=t;
            }
        }
    }
    for(size_t i=0;i<raw->n_coeff;++i){
        if(!isfinite(w.scf.h[i])||!isfinite(w.scf.s[i])){st=OMX_E_NONFINITE;goto done;}
        w.max_delta_h=fmax(w.max_delta_h,fabs(w.scf.h[i]-raw->h[i]));
        w.max_delta_s=fmax(w.max_delta_s,fabs(w.scf.s[i]-raw->s[i]));
    }
    *out=w;memset(&w,0,sizeof(w));st=OMX_OK;
done:
    if(local)for(size_t a=0;a<na;++a)free(local[a]);
    free(local);free(cap);free(shift);free(keys);free(occupied);
    omx_covariant_free(&w);
    return st;
}


OMXStatus omx_covariant_average(const OMXInputSCFOUT *raw,
    const OMXCrystal *crystal,const OMXBasis *basis,
    const OMXSpglibResult *group,double tol,OMXCovariantHS *out)
{
    return covariant_transform(raw,crystal,basis,group,tol,out,NULL);
}

/* Intersect the reference-site stabilizer with the uniform mesh stabilizer.
 * Both are subgroups; operation order is retained for native output. */
OMXStatus omx_covariant_filter(OMXSpglibResult *g,const size_t dims[3],double tol)
{
    if(!g||!dims||!g->operations||!g->direct||!g->atom_map||
       !g->n_atom||!g->n_operations||g->n_operations>SIZE_MAX/g->n_atom)
        return OMX_E_RANGE;
    for(size_t i=0;i<3;++i)if(!dims[i]||dims[i]>INT32_MAX)return OMX_E_RANGE;
    size_t used=0;
    for(size_t a=0;a<g->n_operations;++a){
        int keep=g->atom_map[a*g->n_atom]==0;
        for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j){
            int64_t x=(int64_t)g->operations[a].reciprocal_rotation[i][j]*(int64_t)dims[i];
            if(x%(int64_t)dims[j])keep=0;
        }
        if(!keep)continue;
        if(used!=a){
            g->operations[used]=g->operations[a];
            memcpy(g->direct[used],g->direct[a],sizeof(*g->direct));
            memmove(g->atom_map+used*g->n_atom,g->atom_map+a*g->n_atom,
                    g->n_atom*sizeof(*g->atom_map));
        }
        ++used;
    }
    g->n_operations=used;
    return used&&closed(g,tol)?OMX_OK:OMX_E_GEOMETRY;
}

/* All dense matrices below use the Phase 1 row-major AO/band convention. */
static double complex unpack(OMXInputComplex z)
{
    return z.real+I*z.imag;
}
static OMXInputComplex pack(double complex z)
{
    return (OMXInputComplex){creal(z),cimag(z)};
}
static void mm(size_t n,CBLAS_TRANSPOSE ta,const double complex *a,
    const double complex *b,double complex *c)
{
    const double complex one=1,zero=0;
    cblas_zgemm(CblasRowMajor,ta,CblasNoTrans,(int)n,(int)n,(int)n,
        &one,a,(int)n,b,(int)n,&zero,c,(int)n);
}
static size_t component(size_t *parent,size_t i)
{
    while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}
    return i;
}

OMXStatus omx_covariant_multiplets(const OMXInputSCFOUT *scf,
    const OMXCrystal *crystal,const OMXBasis *basis,const OMXSpglibResult *group,
    const double k[3],const OMXInputComplex *h,const OMXInputComplex *s,
    OMXInputComplex *c,double *energy,size_t max_bytes)
{
    size_t n,n2,na,bytes;
    OMXStatus st=OMX_E_RANGE;
    double complex *H=NULL,*S=NULL,*C=NULL,*A=NULL,*T=NULL,*V=NULL,*R=NULL;
    double complex **local=NULL;
    size_t *caps=NULL,*parent=NULL;
    double *e=NULL;
    if(!scf||!crystal||!basis||!group||!k||!h||!s||!c||!energy)
        return OMX_E_NULL;
    n=scf->n_ao;na=scf->n_atom;
    if(!n||n>INT_MAX||!na||basis->n_ao!=n||basis->n_atom!=na||
       group->n_atom!=na||!group->operations||!group->direct||
       omx_checked_multiply(n,n,&n2)!=OMX_OK||
       omx_checked_multiply(n2,10*sizeof(double complex),&bytes)!=OMX_OK)
        return OMX_E_RANGE;
    if(bytes>max_bytes)return OMX_E_CAPACITY;
    H=calloc(n2,sizeof(*H));S=calloc(n2,sizeof(*S));C=calloc(n2,sizeof(*C));
    A=calloc(n2,sizeof(*A));T=calloc(n2,sizeof(*T));V=calloc(n2,sizeof(*V));
    R=calloc(n2,sizeof(*R));local=calloc(na,sizeof(*local));
    caps=calloc(na,sizeof(*caps));parent=calloc(n,sizeof(*parent));
    e=calloc(n,sizeof(*e));
    if(!H||!S||!C||!A||!T||!V||!R||!local||!caps||!parent||!e){
        st=OMX_E_MEMORY;goto done;
    }
    for(size_t a=0;a<na;++a){
        size_t m=scf->ao_per_atom[a];
        if(!m||omx_checked_multiply(m,m,&caps[a])!=OMX_OK){
            st=OMX_E_RANGE;goto done;
        }
        local[a]=calloc(caps[a],sizeof(**local));
        if(!local[a]){st=OMX_E_MEMORY;goto done;}
    }
    double scale=1.0,err=0;
    const double eps=128.0*DBL_EPSILON*(double)n;
    for(size_t i=0;i<n2;++i){H[i]=unpack(h[i]);S[i]=unpack(s[i]);C[i]=unpack(c[i]);}
    for(size_t i=0;i<n;++i){
        if(!isfinite(energy[i])||(i&&energy[i]<energy[i-1])){
            st=OMX_E_RANGE;goto done;
        }
        e[i]=energy[i];parent[i]=i;scale=fmax(scale,fabs(e[i]));
    }
    mm(n,CblasNoTrans,H,C,T);
    mm(n,CblasNoTrans,S,C,V);
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)T[i*n+j]-=V[i*n+j]*e[j];
    mm(n,CblasConjTrans,C,T,R);
    for(size_t i=0;i<n;++i){
        double row=0;
        for(size_t j=0;j<n;++j)row+=cabs(R[i*n+j]);
        if(!isfinite(row)){st=OMX_E_NONFINITE;goto done;}
        err=fmax(err,row);
    }
    const double bound=eps*scale+err;
    if(!isfinite(bound)){st=OMX_E_NONFINITE;goto done;}
    /* Use only actual little-group operations; near energies alone do not
     * authorize averaging. The retained band span must fit the residual. */
    for(size_t g=0;g<group->n_operations;++g){
        const OMXKSymmetry *op=group->operations+g;
        int fixed=1;
        for(size_t i=0;i<3;++i){
            double x=-k[i];
            for(size_t j=0;j<3;++j)x+=op->reciprocal_rotation[i][j]*k[j];
            fixed &= isfinite(x)&&fabs(x-nearbyint(x))<=1e-8;
        }
        if(!fixed)continue;
        double complex d[4][49]={{0}};
        OMXP1G3AngularRepresentation rep[4];
        for(int l=0;l<=3;++l){
            size_t m=(size_t)(2*l+1);
            st=omx_p1g3_real_angular_rotation(scf,
                (const int32_t (*)[3])group->direct[g],l,1e-8,d[l],m*m);
            if(st!=OMX_OK)goto done;
            rep[l]=(OMXP1G3AngularRepresentation){l,d[l],m*m};
        }
        st=omx_p1g3_build_local_angular_blocks(crystal,basis,rep,4,local,caps,na,1e-8);
        if(st!=OMX_OK)goto done;
        OMXP1G3AOActionRequest a={
            .crystal=crystal,.operation=op,
            .direct_rotation=(const int32_t (*)[3])group->direct[g],
            .atom_ao_offsets=basis->atom_ao_offsets,.offset_capacity=basis->offset_capacity,
            .n_ao=n,.local_orbital_blocks=(const double complex *const *)local,
            .local_block_count=na,.local_block_capacities=caps,.block_capacity_count=na,
            .target_k_frac=k,.tolerance=1e-8,.ao_action=A,.action_capacity=n2};
        st=omx_p1g3_build_site_ao_action(&a);if(st!=OMX_OK)goto done;
        mm(n,CblasNoTrans,A,C,T);
        mm(n,CblasNoTrans,S,T,V);
        mm(n,CblasConjTrans,C,V,R);
        for(size_t i=0;i<n;++i)for(size_t j=i+1;j<n;++j){
            double aij=cabs(R[i*n+j]),aji=cabs(R[j*n+i]);
            double coupling=fmax(aij,aji),gap=fabs(e[j]-e[i]);
            if(!isfinite(aij)||!isfinite(aji)||coupling*gap>bound){
                st=OMX_E_GEOMETRY;goto done;
            }
            if(coupling>eps&&gap<=bound){
                size_t x=component(parent,i),y=component(parent,j);
                parent[y]=x;
            }
        }
    }
    for(size_t i=0;i<n;++i)parent[i]=component(parent,i);
    for(size_t r=0;r<n;++r)if(parent[r]==r){
        size_t count=0;
        double lo=INFINITY,hi=-INFINITY,sum=0;
        for(size_t i=0;i<n;++i)if(parent[i]==r){
            lo=fmin(lo,e[i]);hi=fmax(hi,e[i]);sum+=e[i];++count;
        }
        if(count<2)continue;
        if(hi-lo>bound||!isfinite(sum)){st=OMX_E_GEOMETRY;goto done;}
        for(size_t i=0;i<n;++i)if(parent[i]==r)e[i]=sum/(double)count;
    }
    /* Preserve pairing even for noncontiguous components. */
    for(size_t i=1;i<n;++i)for(size_t j=i;j&&e[j]<e[j-1];--j){
        double x=e[j];e[j]=e[j-1];e[j-1]=x;
        for(size_t a=0;a<n;++a){
            double complex z=C[a*n+j];C[a*n+j]=C[a*n+j-1];C[a*n+j-1]=z;
        }
    }
    for(size_t i=0;i<n2;++i)c[i]=pack(C[i]);
    memcpy(energy,e,n*sizeof(*energy));st=OMX_OK;
done:
    if(local)for(size_t i=0;i<na;++i)free(local[i]);
    free(local);free(caps);free(parent);free(e);
    free(H);free(S);free(C);free(A);free(T);free(V);free(R);
    return st;
}

/* Diagonalize Q Q^H only inside exactly equal-energy blocks. Rotate C,
 * Q and weighted AMN together; C Q and the CWF Hamiltonian are invariant.
 * Phase 1 stores Q and weights in window-local (not full-band) order. */
OMXStatus omx_covariant_projector(size_t n,size_t nc,const double *energy,
    OMXBandWindow win,const double *weights,OMXInputComplex *c,
    OMXInputComplex *q,OMXInputComplex *amn,size_t max_bytes)
{
    OMXStatus st=OMX_OK;
    if(!n||!nc||nc>n||!energy||!weights||!c||!q||!amn||
       win.band_start>n||win.n_window_band>n-win.band_start||n>INT_MAX)
        return OMX_E_RANGE;
    const size_t end=win.band_start+win.n_window_band;
    for(size_t first=0;first<n;){
        size_t last=first+1;
        while(last<n&&energy[last]==energy[first])++last;
        size_t m=last-first;
        if(m>1&&first<end&&last>win.band_start){
            if(first<win.band_start||last>end)return OMX_E_UNSUPPORTED;
            size_t off=first-win.band_start;
            for(size_t i=1;i<m;++i)if(weights[off+i]!=weights[off])
                return OMX_E_UNSUPPORTED;
            size_t mm2,nm,mc,need;
            if(omx_checked_multiply(m,m,&mm2)!=OMX_OK||
               omx_checked_multiply(n,m,&nm)!=OMX_OK||
               omx_checked_multiply(m,nc,&mc)!=OMX_OK||
               omx_checked_multiply(nm,8*sizeof(double complex),&need)!=OMX_OK)
                return OMX_E_OVERFLOW;
            if(need>max_bytes)return OMX_E_CAPACITY;
            lapack_complex_double *d=calloc(mm2,sizeof(*d));
            double *eval=calloc(m,sizeof(*eval));
            OMXInputComplex *tmp=calloc(nm,sizeof(*tmp));
            if(!d||!eval||!tmp){free(d);free(eval);free(tmp);return OMX_E_MEMORY;}
            for(size_t i=0;i<m;++i)for(size_t j=0;j<m;++j){
                double complex v=0;
                for(size_t a=0;a<nc;++a)
                    v+=unpack(q[(off+i)*nc+a])*conj(unpack(q[(off+j)*nc+a]));
                d[i+j*m]=(lapack_complex_double){creal(v),cimag(v)};
            }
            int info=LAPACKE_zheevd(LAPACK_COL_MAJOR,'V','L',(lapack_int)m,d,(lapack_int)m,eval);
            if(info){st=OMX_E_GEOMETRY;goto block_done;}
            for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j){
                double complex v=0;
                for(size_t k=0;k<m;++k){
                    lapack_complex_double u=d[k+j*m];
                    v+=unpack(c[i*n+first+k])*(u.real+I*u.imag);
                }
                tmp[i*m+j]=pack(v);
            }
            for(size_t i=0;i<n;++i)memcpy(c+i*n+first,tmp+i*m,m*sizeof(*tmp));
            OMXInputComplex *arrays[2]={q,amn};
            for(size_t a=0;a<2;++a){
                for(size_t i=0;i<m;++i)for(size_t j=0;j<nc;++j){
                    double complex v=0;
                    for(size_t k=0;k<m;++k){
                        lapack_complex_double u=d[k+i*m];
                        v+=conj(u.real+I*u.imag)*unpack(arrays[a][(off+k)*nc+j]);
                    }
                    tmp[i*nc+j]=pack(v);
                }
                memcpy(arrays[a]+off*nc,tmp,mc*sizeof(*tmp));
            }
block_done:
            free(d);free(eval);free(tmp);
            if(st!=OMX_OK)return st;
        }
        first=last;
    }
    return st;
}

OMXStatus omx_covariant_copy_group(const OMXSpglibResult *src,OMXSpglibResult *out)
{
    OMXSpglibResult x={0};
    size_t count;
    if(!src||!out||!src->operations||!src->direct||!src->atom_map||
       !src->n_operations||!src->n_atom||out->operations||
       omx_checked_multiply(src->n_atom,src->n_operations,&count)!=OMX_OK||
       count>SIZE_MAX/sizeof(*x.atom_map)||
       src->n_operations>SIZE_MAX/sizeof(*x.operations)||
       src->n_operations>SIZE_MAX/sizeof(*x.direct))return OMX_E_RANGE;
    x=*src;
    x.operations=malloc(src->n_operations*sizeof(*x.operations));
    x.direct=malloc(src->n_operations*sizeof(*x.direct));
    x.atom_map=malloc(count*sizeof(*x.atom_map));
    if(!x.operations||!x.direct||!x.atom_map){
        omx_spglib_free(&x);return OMX_E_MEMORY;
    }
    memcpy(x.operations,src->operations,src->n_operations*sizeof(*x.operations));
    memcpy(x.direct,src->direct,src->n_operations*sizeof(*x.direct));
    memcpy(x.atom_map,src->atom_map,count*sizeof(*x.atom_map));
    *out=x;return OMX_OK;
}

static size_t product_index(const OMXSpglibResult *g,size_t a,size_t b,double tol)
{
    int64_t r[3][3]={{0}};
    double t[3];
    for(size_t i=0;i<3;++i){
        t[i]=g->operations[a].fractional_translation[i];
        for(size_t j=0;j<3;++j){
            t[i]+=(double)g->direct[a][i][j]*g->operations[b].fractional_translation[j];
            for(size_t k=0;k<3;++k)
                r[i][k]+=(int64_t)g->direct[a][i][j]*g->direct[b][j][k];
        }
    }
    for(size_t c=0;c<g->n_operations;++c){
        int same=1;
        for(size_t i=0;i<3;++i){
            double d=t[i]-g->operations[c].fractional_translation[i];
            same &= isfinite(d)&&fabs(d-nearbyint(d))<=tol;
            for(size_t j=0;j<3;++j)same &= r[i][j]==g->direct[c][i][j];
        }
        for(size_t i=0;i<g->n_atom&&same;++i)
            same &= g->atom_map[c*g->n_atom+i]==
                g->atom_map[a*g->n_atom+g->atom_map[b*g->n_atom+i]];
        if(same)return c;
    }
    return SIZE_MAX;
}


/* Keep a closed subgroup generated by eligible operations, in the original
 * operation order. A thresholded eligible set need not itself be closed. */
static OMXStatus select_eligible_subgroup(OMXSpglibResult *group,
    const unsigned char *eligible,double tol)
{
    size_t ng=group->n_operations,na=group->n_atom,identity=SIZE_MAX;
    size_t mul[48*48];
    unsigned char selected[48]={0},trial[48];
    if(!ng||ng>48||!na||!closed(group,tol))return OMX_E_GEOMETRY;
    for(size_t a=0;a<ng;++a)for(size_t b=0;b<ng;++b){
        mul[a*ng+b]=product_index(group,a,b,tol);
        if(mul[a*ng+b]==SIZE_MAX)return OMX_E_GEOMETRY;
        if(a==b&&mul[a*ng+b]==a)identity=a;
    }
    if(identity==SIZE_MAX||!eligible[identity])return OMX_E_GEOMETRY;
    selected[identity]=1;
    for(size_t g=0;g<ng;++g)if(eligible[g]&&!selected[g]){
        memcpy(trial,selected,ng);trial[g]=1;
        int changed=1,ok=1;
        while(changed&&ok){
            changed=0;
            for(size_t a=0;a<ng&&ok;++a)if(trial[a])
                for(size_t b=0;b<ng;++b)if(trial[b]){
                    size_t c=mul[a*ng+b];
                    if(!eligible[c]){ok=0;break;}
                    if(!trial[c]){trial[c]=1;changed=1;}
                }
        }
        if(ok)memcpy(selected,trial,ng);
    }
    size_t used=0;
    for(size_t g=0;g<ng;++g)if(selected[g]){
        if(used!=g){
            group->operations[used]=group->operations[g];
            memcpy(group->direct[used],group->direct[g],sizeof(*group->direct));
            memmove(group->atom_map+used*na,group->atom_map+g*na,
                    na*sizeof(*group->atom_map));
        }
        ++used;
    }
    group->n_operations=used;
    return closed(group,tol)?OMX_OK:OMX_E_GEOMETRY;
}

/* Map the existing unshifted WIN mesh by integer indices. */
static int electronic_mesh_id(const double k[3],const size_t n[3],
    size_t *id,double tol)
{
    size_t x=0;
    for(size_t i=0;i<3;++i){
        double v=k[i]*(double)n[i],r=nearbyint(v);
        if(!isfinite(v)||fabs(v-r)>tol||fabs(r)>INT64_MAX/2.0)return 0;
        int64_t d=(int64_t)n[i],j=(int64_t)r%d;
        if(j<0)j+=d;
        x=x*n[i]+(size_t)j;
    }
    *id=x;return 1;
}

OMXStatus omx_covariant_filter_electronic(OMXSpglibResult *group,
    const OMXInputSCFOUT *raw,const OMXCrystal *crystal,const OMXBasis *basis,
    const OMXInputCWF *cwf,const size_t grid[3],double tol,size_t budget,int report)
{
    OMXStatus st=OMX_E_RANGE;
    OMXCovariantHS scratch={0};
    size_t nk=1,ne,ng=group?group->n_operations:0,bytes=0,need=0;
    size_t ngrid=0,neig=0,nhs=0;
    size_t *lookup=NULL;
    unsigned char eligible[48]={0};
    if(!group||!raw||!crystal||!basis||!cwf||!grid||!ng||ng>48||
       !group->operations||!group->direct||!group->atom_map||
       !raw->ao_per_atom||group->n_atom!=raw->n_atom||
       !isfinite(tol)||tol<=0||tol>1e-6||
       !cwf->has_mp_grid||!cwf->k_frac||!cwf->eigen_ev||!cwf->n_band)
        return OMX_E_RANGE;
    for(size_t i=0;i<3;++i){
        if(!grid[i]||grid[i]>INT32_MAX||!cwf->mp_grid[i]||cwf->mp_grid[i]>INT32_MAX||
           omx_checked_multiply(nk,cwf->mp_grid[i],&nk)!=OMX_OK)return OMX_E_RANGE;
    }
    if(nk!=cwf->n_k||omx_checked_multiply(nk,cwf->n_band,&ne)!=OMX_OK||
       omx_checked_multiply(nk,sizeof(*lookup),&bytes)!=OMX_OK||
       omx_checked_multiply(raw->n_coeff,2*sizeof(double)+1,&need)!=OMX_OK||
       bytes>budget||need>budget-bytes)return OMX_E_CAPACITY;
    /* Include sorted keys, local AO rotations and index work arrays. */
    budget-=bytes+need;
    if(omx_checked_multiply(raw->n_block,sizeof(BlockKey),&need)!=OMX_OK||need>budget)
        return OMX_E_CAPACITY;
    budget-=need;
    if(omx_checked_multiply(raw->n_atom,sizeof(double complex *)+sizeof(size_t)+3*sizeof(int32_t),&need)!=OMX_OK||need>budget)
        return OMX_E_CAPACITY;
    budget-=need;
    for(size_t a=0;a<raw->n_atom;++a){
        size_t n2;
        if(omx_checked_multiply(raw->ao_per_atom[a],raw->ao_per_atom[a],&n2)!=OMX_OK||
           omx_checked_multiply(n2,sizeof(double complex),&need)!=OMX_OK||need>budget)
            return OMX_E_CAPACITY;
        budget-=need;
    }
    lookup=malloc(bytes);if(!lookup)return OMX_E_MEMORY;
    for(size_t i=0;i<nk;++i)lookup[i]=SIZE_MAX;
    for(size_t i=0;i<nk;++i){
        size_t id;
        if(!electronic_mesh_id(cwf->k_frac[i],cwf->mp_grid,&id,tol)||lookup[id]!=SIZE_MAX)
            goto done;
        lookup[id]=i;
    }
    for(size_t i=0;i<ne;++i)if(!isfinite(cwf->eigen_ev[i])){
        st=OMX_E_NONFINITE;goto done;
    }
    for(size_t g=0;g<ng;++g){
        int keep=1;
        const OMXKSymmetry *op=group->operations+g;
        for(size_t i=0;i<3;++i){
            double t=(double)grid[i]*op->fractional_translation[i];
            if(!isfinite(t)||fabs(t-nearbyint(t))>tol)keep=0;
            for(size_t j=0;j<3;++j)
                if(((int64_t)grid[i]*group->direct[g][i][j])%(int64_t)grid[j])keep=0;
        }
        if(!keep)continue;
        ++ngrid;
        double worst=0;
        for(size_t k=0;k<nk&&keep;++k){
            double target[3]={0};
            size_t id;
            for(size_t i=0;i<3;++i)for(size_t j=0;j<3;++j)
                target[i]+=op->reciprocal_rotation[i][j]*cwf->k_frac[k][j];
            if(!electronic_mesh_id(target,cwf->mp_grid,&id,tol)||lookup[id]>=nk)
                goto done;
            size_t dest=lookup[id];
            for(size_t b=0;b<cwf->n_band;++b)
                worst=fmax(worst,fabs(cwf->eigen_ev[k*cwf->n_band+b]-
                    cwf->eigen_ev[dest*cwf->n_band+b]));
            if(worst>1e-6)keep=0; /* Same eV scale as existing EIG comparison. */
        }
        eligible[g]=(unsigned char)keep;
        if(keep)++neig;
    }
    free(lookup);lookup=NULL;
    /* Reuse the exact block transform; the temporary arrays are reused for
     * each surviving operation, not a separate per-operation dataset. */
    st=covariant_transform(raw,crystal,basis,group,tol,&scratch,eligible);
    if(st==OMX_OK){
        for(size_t g=0;g<ng;++g)if(eligible[g])++nhs;
        st=select_eligible_subgroup(group,eligible,tol);
    }
    if(st==OMX_OK&&report)
        printf("COVARIANT_ELECTRONIC_GRID %zu %zu %zu candidates=%zu grid=%zu eig=%zu hs=%zu operations=%zu\n",
            grid[0],grid[1],grid[2],ng,ngrid,neig,nhs,group->n_operations);
done:
    free(lookup);omx_covariant_free(&scratch);return st;
}

/* A k-independent linear AO guide can acquire a phase per source column
 * when every contributing AO has the same integer cell shift for g.
 * This sufficient condition plus unitary span closure at k=0 guarantees
 * unitary guide transport throughout the uniform mesh. */
OMXStatus omx_covariant_filter_guides(OMXSpglibResult *group,
    const OMXInputSCFOUT *scf,const OMXCrystal *crystal,const OMXBasis *basis,
    const double complex *guide,size_t nc,double tol,size_t max_bytes)
{
    size_t n,na,ng,n2,nc2,bytes;
    OMXStatus st=OMX_E_RANGE;
    double complex *A=NULL,*metric=NULL,*U=NULL,**local=NULL;
    size_t *cap=NULL;
    int32_t (*shift)[3]=NULL;
    unsigned char *eligible=NULL;
    if(!group||!scf||!crystal||!basis||!guide)return OMX_E_NULL;
    n=basis->n_ao;na=basis->n_atom;ng=group->n_operations;
    if(!n||!na||!nc||nc>n||scf->n_ao!=n||scf->n_atom!=na||
       group->n_atom!=na||!ng||ng>48||!closed(group,tol)||
       omx_checked_multiply(n,n,&n2)!=OMX_OK||
       omx_checked_multiply(nc,nc,&nc2)!=OMX_OK||
       omx_checked_multiply(n2,8*sizeof(double complex),&bytes)!=OMX_OK)
        return OMX_E_RANGE;
    if(bytes>max_bytes)return OMX_E_CAPACITY;
    A=calloc(n2,sizeof(*A));metric=calloc(n2,sizeof(*metric));U=calloc(nc2,sizeof(*U));
    local=calloc(na,sizeof(*local));cap=calloc(na,sizeof(*cap));
    shift=calloc(na,sizeof(*shift));eligible=calloc(ng,1);
    if(!A||!metric||!U||!local||!cap||!shift||!eligible){
        st=OMX_E_MEMORY;goto done;
    }
    for(size_t i=0;i<n;++i)metric[i*n+i]=1;
    for(size_t i=0;i<n*nc;++i)
        if(!isfinite(creal(guide[i]))||cimag(guide[i])!=0){
            st=OMX_E_UNSUPPORTED;goto done;
        }
    for(size_t a=0;a<na;++a){
        size_t m=scf->ao_per_atom[a];
        if(omx_checked_multiply(m,m,&cap[a])!=OMX_OK||
           cap[a]>SIZE_MAX/sizeof(**local)){st=OMX_E_OVERFLOW;goto done;}
        local[a]=calloc(cap[a],sizeof(**local));
        if(!local[a]){st=OMX_E_MEMORY;goto done;}
    }
    for(size_t g=0;g<ng;++g){
        const size_t *map=group->atom_map+g*na;
        const int32_t (*rot)[3]=(const int32_t (*)[3])group->direct[g];
        int keep=1;
        for(size_t a=0;a<na;++a)for(size_t i=0;i<3;++i){
            double x=group->operations[g].fractional_translation[i]-crystal->atom_frac[map[a]][i];
            for(size_t j=0;j<3;++j)x+=rot[i][j]*crystal->atom_frac[a][j];
            double y=nearbyint(x);
            if(!isfinite(x)||fabs(x-y)>tol||y<INT32_MIN||y>INT32_MAX){
                st=OMX_E_GEOMETRY;goto done;
            }
            shift[a][i]=(int32_t)y;
        }
        for(size_t col=0;col<nc&&keep;++col){
            size_t first=SIZE_MAX;
            for(size_t i=0;i<n;++i)if(guide[i*nc+col]!=0){
                size_t a=basis->orbitals[i].atom_index;
                if(a>=na){st=OMX_E_GEOMETRY;goto done;}
                if(first==SIZE_MAX)first=a;
                else if(memcmp(shift[first],shift[a],sizeof(*shift)))keep=0;
            }
            if(first==SIZE_MAX){st=OMX_E_GEOMETRY;goto done;}
        }
        if(!keep)continue;
        double complex d[4][49]={{0}};
        OMXP1G3AngularRepresentation rep[4];
        for(int l=0;l<=3;++l){
            size_t m=(size_t)(2*l+1);
            st=omx_p1g3_real_angular_rotation(scf,rot,l,tol,d[l],m*m);
            if(st!=OMX_OK)goto done;
            rep[l]=(OMXP1G3AngularRepresentation){l,d[l],m*m};
        }
        st=omx_p1g3_build_local_angular_blocks(crystal,basis,rep,4,local,cap,na,tol);
        if(st!=OMX_OK)goto done;
        const double zero[3]={0,0,0};
        OMXP1G3AOActionRequest request={
            .crystal=crystal,.operation=&group->operations[g],.direct_rotation=rot,
            .atom_ao_offsets=basis->atom_ao_offsets,.offset_capacity=basis->offset_capacity,
            .n_ao=n,.local_orbital_blocks=(const double complex *const *)local,
            .local_block_count=na,.local_block_capacities=cap,.block_capacity_count=na,
            .target_k_frac=zero,.tolerance=tol,.ao_action=A,.action_capacity=n2};
        st=omx_p1g3_build_site_ao_action(&request);if(st!=OMX_OK)goto done;
        st=omx_p1g3_derive_guide_unitary(n,nc,A,guide,guide,metric,metric,0,tol,U,nc2);
        if(st==OMX_OK)eligible[g]=1;
        else if(st!=OMX_E_GEOMETRY&&st!=OMX_E_RANGE&&st!=OMX_E_UNSUPPORTED)goto done;
    }
    st=select_eligible_subgroup(group,eligible,tol);
done:
    if(local)for(size_t a=0;a<na;++a)free(local[a]);
    free(local);free(cap);free(shift);
    free(eligible);free(A);free(metric);free(U);
    return st;
}

/* User-facing sparse real guide input, using the original AO index order.
 * The existing generic builder supplies normalization and rank checks. */
OMXStatus omx_covariant_read_guides(const char *path,const OMXCrystal *crystal,
    const OMXBasis *basis,size_t nc,double complex *guide,size_t capacity)
{
    FILE *f=NULL;
    OMXP1G3AOLinearGuideTerm *terms=NULL;
    size_t n=0,max=0,allocated=0;
    char line[4096];
    OMXStatus st=OMX_E_RANGE;
    if(!path||!crystal||!basis||!nc||!guide||
       omx_checked_multiply(basis->n_ao,nc,&max)!=OMX_OK||
       max>capacity||max>SIZE_MAX/sizeof(*terms))return OMX_E_RANGE;
    f=fopen(path,"r");if(!f)return OMX_E_RANGE;
    while(fgets(line,sizeof(line),f)){
        char *s=line,*comment;
        if(!strchr(line,'\n')&&!feof(f))goto done;
        if((comment=strchr(s,'#'))) *comment=0;
        while(isspace((unsigned char)*s))++s;
        if(!*s)continue;
        size_t col,ao;double value;char extra;
        if(sscanf(s,"%zu%zu%lf %c",&col,&ao,&value,&extra)!=3||
           !col||col>nc||!ao||ao>basis->n_ao||
           !isfinite(value)||value==0.0||n==max)goto done;
        if(n==allocated){
            size_t next=allocated?allocated+(allocated<max-allocated?allocated:max-allocated): (max<32?max:32);
            OMXP1G3AOLinearGuideTerm *tmp=realloc(terms,next*sizeof(*terms));
            if(!tmp){st=OMX_E_MEMORY;goto done;}
            terms=tmp;allocated=next;
        }
        const OMXOrbital *o=basis->orbitals+ao-1;
        terms[n++]=(OMXP1G3AOLinearGuideTerm){ao-1,col-1,o->atom_index,
            o->l,o->m,o->radial_index,value};
    }
    if(ferror(f)||!n)goto done;
    OMXP1G3AOLinearGuideRequest r={crystal,basis,terms,n,nc,guide,capacity};
    st=omx_p1g3_build_ao_linear_guide(&r);
done:
    if(fclose(f)!=0&&st==OMX_OK)st=OMX_E_RANGE;
    free(terms);return st;
}

/* The existing native TR/translation PW convention has not been
 * independently established for nonzero fractional translations.
 * Restrict the new Berry branch to origin-preserving operations. */
OMXStatus omx_covariant_origin_group(OMXSpglibResult *g,double tol)
{
    if(!g||!g->operations||!g->direct||!g->atom_map||!g->n_atom||
       !g->n_operations||g->n_operations>SIZE_MAX/g->n_atom||
       !isfinite(tol)||tol<=0)return OMX_E_RANGE;
    size_t used=0;
    for(size_t a=0;a<g->n_operations;++a){
        int keep=1;
        for(size_t i=0;i<3;++i)
            keep &= isfinite(g->operations[a].fractional_translation[i]) &&
                fabs(g->operations[a].fractional_translation[i]-
                     nearbyint(g->operations[a].fractional_translation[i]))<=tol;
        if(!keep)continue;
        if(used!=a){
            g->operations[used]=g->operations[a];
            memcpy(g->direct[used],g->direct[a],sizeof(*g->direct));
            memmove(g->atom_map+used*g->n_atom,g->atom_map+a*g->n_atom,
                    g->n_atom*sizeof(*g->atom_map));
        }
        memset(g->operations[used].fractional_translation,0,sizeof(g->operations[used].fractional_translation));
        ++used;
    }
    g->n_operations=used;
    return used&&closed(g,tol)?OMX_OK:OMX_E_GEOMETRY;
}

/* Validate the center representation against the same AO guide
 * representation used in the full-k writer. For a real guide column
 * whose supports share a cell shift T, U(k)=exp(i k.T) U(0).
 * Matching T modulo the mesh period establishes the center phase
 * condition at every emitted k, without repeating dense AO rotations. */
OMXStatus omx_covariant_check_centers(const OMXInputSCFOUT *scf,
    const OMXCrystal *crystal,const OMXBasis *basis,const OMXSpglibResult *group,
    const double complex *guides,size_t nc,const size_t mesh[3],
    const double (*centers)[3],double tol,size_t budget)
{
    double complex *metric=NULL,*action=NULL,*u=NULL;
    double (*frac)[3]=NULL;
    size_t n,n2,nc2,need;
    OMXStatus st=OMX_E_RANGE;
    if(!scf||!crystal||!basis||!group||!guides||!centers||!mesh)return OMX_E_NULL;
    n=basis->n_ao;
    if(!n||!nc||nc>n||!group->n_operations||group->n_atom!=basis->n_atom||
       !mesh[0]||!mesh[1]||!mesh[2]||
       omx_checked_multiply(n,n,&n2)!=OMX_OK||
       omx_checked_multiply(nc,nc,&nc2)!=OMX_OK||
       omx_checked_multiply(n2,10*sizeof(*metric),&need)!=OMX_OK)
        return OMX_E_RANGE;
    if(need>budget)return OMX_E_CAPACITY;
    metric=calloc(n2,sizeof(*metric));action=calloc(n2,sizeof(*action));
    u=calloc(nc2,sizeof(*u));frac=calloc(nc,sizeof(*frac));
    if(!metric||!action||!u||!frac){st=OMX_E_MEMORY;goto done;}
    for(size_t i=0;i<n;++i)metric[i*n+i]=1;
    for(size_t i=0;i<nc;++i)for(size_t d=0;d<3;++d){
        for(size_t a=0;a<3;++a)
            frac[i][d]+=centers[i][a]*scf->reciprocal_inv_bohr[d][a]/(2*acos(-1.0));
        if(!isfinite(frac[i][d])){st=OMX_E_NONFINITE;goto done;}
    }
    for(size_t g=0;g<group->n_operations;++g){
        OMXKPoint gamma={0};size_t zero=0;
        OMXKMapEntry entry={0};OMXSpglibKMap map={0};
        OMXKSymmetry op=group->operations[g];
        OMXP1G3SpglibGuideRequest r={0};
        map.points=(OMXKPointSet){1,1,&gamma,1,&gamma,1,&zero,1};
        map.operations=&op;map.entries=&entry;map.full_to_irr=&zero;map.n_operations=1;
        r.context=(OMXP1G3SpglibCWFContext){group,&map,crystal,0,tol};
        r.basis=basis;r.scf=scf;r.n_cwf=nc;
        r.guide_source=guides;r.guide_target=guides;r.metric_source=metric;r.metric_target=metric;
        r.ao_action=action;r.ao_action_capacity=n2;r.guide_u=u;r.guide_u_capacity=nc2;
        st=omx_p1g3_spglib_derive_guide_u(&r);if(st!=OMX_OK)goto done;
        for(size_t a=0;a<nc;++a)for(size_t b=0;b<nc;++b){
            if(cabs(u[a*nc+b])<=1e-14)continue;
            for(size_t d=0;d<3;++d){
                double delta=op.fractional_translation[d]-frac[b][d];
                for(size_t j=0;j<3;++j)delta+=group->direct[g][d][j]*frac[a][j];
                if(!isfinite(delta)||fabs(delta-nearbyint(delta))>tol){
                    st=OMX_E_GEOMETRY;goto done;
                }
                for(size_t i=0;i<n;++i)if(guides[i*nc+a]!=0){
                    size_t site=basis->orbitals[i].atom_index;
                    if(site>=group->n_atom){st=OMX_E_GEOMETRY;goto done;}
                    size_t dst=group->atom_map[g*group->n_atom+site];
                    if(dst>=group->n_atom){st=OMX_E_GEOMETRY;goto done;}
                    double cell=op.fractional_translation[d]-crystal->atom_frac[dst][d];
                    for(size_t j=0;j<3;++j)
                        cell+=group->direct[g][d][j]*crystal->atom_frac[site][j];
                    double diff=(delta-nearbyint(cell))/(double)mesh[d];
                    if(!isfinite(cell)||fabs(cell-nearbyint(cell))>tol||
                       !isfinite(diff)||fabs(diff-nearbyint(diff))*(double)mesh[d]>tol){
                        st=OMX_E_GEOMETRY;goto done;
                    }
                }
            }
        }
    }
    st=OMX_OK;
done:
    free(metric);free(action);free(u);free(frac);return st;
}
