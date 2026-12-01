/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g3_spglib.h"

#include <dlfcn.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

typedef int (*SpgMultiplicity)(const double (*)[3],
                               const double (*)[3],const int *,int,double);
typedef int (*SpgSymmetry)(int (*)[3][3],double (*)[3],int,
                           const double (*)[3],const double (*)[3],
                           const int *,int,double);
typedef int (*SpgVersion)(void);

typedef struct {
    int32_t v[9];
    size_t op;
} RotationIndex;

static int symbol(void *handle,const char *name,void *ptr,size_t size)
{
    void *address=dlsym(handle,name);
    if(!address || size!=sizeof(address))return 0;
    memcpy(ptr,&address,size);
    return 1;
}

static int64_t determinant(const int32_t a[3][3])
{
    return (int64_t)a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
        -(int64_t)a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
        +(int64_t)a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
}

/* Reciprocal integer rotation is the exact cofactor matrix / det(D). */
static OMXStatus reciprocal(const int32_t d[3][3],OMXKSymmetry *op)
{
    int64_t c[3][3],det=determinant(d);
    size_t i,j;
    if(det!=1 && det!=-1)return OMX_E_GEOMETRY;
    c[0][0]=(int64_t)d[1][1]*d[2][2]-(int64_t)d[1][2]*d[2][1];
    c[0][1]=(int64_t)d[1][2]*d[2][0]-(int64_t)d[1][0]*d[2][2];
    c[0][2]=(int64_t)d[1][0]*d[2][1]-(int64_t)d[1][1]*d[2][0];
    c[1][0]=(int64_t)d[0][2]*d[2][1]-(int64_t)d[0][1]*d[2][2];
    c[1][1]=(int64_t)d[0][0]*d[2][2]-(int64_t)d[0][2]*d[2][0];
    c[1][2]=(int64_t)d[0][1]*d[2][0]-(int64_t)d[0][0]*d[2][1];
    c[2][0]=(int64_t)d[0][1]*d[1][2]-(int64_t)d[0][2]*d[1][1];
    c[2][1]=(int64_t)d[0][2]*d[1][0]-(int64_t)d[0][0]*d[1][2];
    c[2][2]=(int64_t)d[0][0]*d[1][1]-(int64_t)d[0][1]*d[1][0];
    for(i=0;i<3;++i)
        for(j=0;j<3;++j) {
            int64_t v=c[i][j]/det;
            if(v>INT32_MAX || v<INT32_MIN)return OMX_E_OVERFLOW;
            op->reciprocal_rotation[i][j]=(int32_t)v;
        }
    return omx_kmap_validate_symmetry(op);
}

static double mod_one(double x)
{
    double y=x-floor(x);
    return y>=1.0-1e-12 ? 0.0:y;
}

static int same_mod_one(double x,double y,double tolerance)
{
    double d=x-y;
    return isfinite(d) &&
           fabs(d-nearbyint(d))<=tolerance;
}

/* Verify an unambiguous source-to-target species/position permutation. */
static OMXStatus site_map(
    const OMXCrystal *crystal,
    const int32_t d[3][3],const OMXKSymmetry *op,
    size_t *dest,size_t n,size_t offset,double tolerance)
{
    unsigned char *used=calloc(n,1);
    size_t i,j,k;
    OMXStatus st=OMX_OK;
    if(!used)return OMX_E_MEMORY;
    for(i=0;i<n;++i) {
        double rotated[3];
        size_t found=SIZE_MAX,nmatch=0;
        for(j=0;j<3;++j) {
            rotated[j]=op->fractional_translation[j];
            for(k=0;k<3;++k)
                rotated[j]+=(double)d[j][k]*crystal->atom_frac[i][k];
        }
        for(j=0;j<n;++j) {
            int equal=crystal->atom_species[i]==crystal->atom_species[j];
            for(k=0;k<3 && equal;++k)
                equal=same_mod_one(rotated[k],
                                   crystal->atom_frac[j][k],tolerance);
            if(equal) {found=j;++nmatch;}
        }
        if(nmatch!=1 || used[found]) {
            st=OMX_E_GEOMETRY;break;
        }
        used[found]=1;
        dest[offset+i]=found;
    }
    free(used);
    return st;
}

static int compare_rot(const void *pa,const void *pb)
{
    const RotationIndex *a=(const RotationIndex *)pa;
    const RotationIndex *b=(const RotationIndex *)pb;
    size_t i;
    for(i=0;i<9;++i) {
        if(a->v[i]<b->v[i])return -1;
        if(a->v[i]>b->v[i])return 1;
    }
    return 0;
}
static int compare_key(const int32_t key[9],const RotationIndex *b)
{
    size_t i;
    for(i=0;i<9;++i) {
        if(key[i]<b->v[i])return -1;
        if(key[i]>b->v[i])return 1;
    }
    return 0;
}

/*
 * Independently verify identity, duplicate-free operations, and finite
 * group closure, including fractional translations modulo the lattice.
 * Sorted rotation search avoids O(n_operations^3) on supercells.
 */
static OMXStatus group_check(const OMXSpglibResult *r)
{
    RotationIndex *sorted=NULL;
    size_t i,j,k,l,lo,hi,mid;
    int has_identity=0;
    const double tol=1e-7;
    OMXStatus st=OMX_OK;
    if(r->n_operations>SIZE_MAX/sizeof(*sorted))
        return OMX_E_OVERFLOW;
    sorted=malloc(r->n_operations*sizeof(*sorted));
    if(!sorted)return OMX_E_MEMORY;
    for(i=0;i<r->n_operations;++i) {
        sorted[i].op=i;
        for(j=0;j<3;++j)
            for(k=0;k<3;++k)
                sorted[i].v[3*j+k]=r->direct[i][j][k];
        for(j=0;j<3;++j)
            for(k=0;k<3;++k)
                if(r->direct[i][j][k]!=(j==k?1:0))
                    goto next_identity;
        for(j=0;j<3;++j)
            if(!same_mod_one(r->operations[i].fractional_translation[j],
                             0.0,tol))goto next_identity;
        has_identity=1;
next_identity:;
    }
    if(!has_identity) {st=OMX_E_GEOMETRY;goto done;}
    qsort(sorted,r->n_operations,sizeof(*sorted),compare_rot);
    for(i=0;i<r->n_operations;++i)
        for(j=i+1;j<r->n_operations &&
                  compare_rot(&sorted[i],&sorted[j])==0;++j) {
            const size_t x=sorted[i].op,y=sorted[j].op;
            int same=1;
            for(k=0;k<3;++k)
                same&=same_mod_one(
                    r->operations[x].fractional_translation[k],
                    r->operations[y].fractional_translation[k],tol);
            if(same) {st=OMX_E_DUPLICATE;goto done;}
        }
    for(i=0;i<r->n_operations;++i)
        for(j=0;j<r->n_operations;++j) {
            int32_t rot[9];
            double trans[3];
            int found=0;
            for(k=0;k<3;++k) {
                trans[k]=r->operations[i].fractional_translation[k];
                for(l=0;l<3;++l)
                    trans[k]+=(double)r->direct[i][k][l]*
                           r->operations[j].fractional_translation[l];
                for(l=0;l<3;++l) {
                    int64_t val=0;
                    for(size_t m=0;m<3;++m)
                        val+=(int64_t)r->direct[i][k][m]*
                              r->direct[j][m][l];
                    if(val>INT32_MAX || val<INT32_MIN) {
                        st=OMX_E_OVERFLOW;goto done;
                    }
                    rot[3*k+l]=(int32_t)val;
                }
            }
            lo=0;hi=r->n_operations;
            while(lo<hi) {
                mid=lo+(hi-lo)/2;
                if(compare_key(rot,&sorted[mid])>0)lo=mid+1;
                else hi=mid;
            }
            while(lo<r->n_operations &&
                  compare_key(rot,&sorted[lo])==0) {
                int same=1;
                size_t candidate=sorted[lo].op;
                for(k=0;k<3;++k)
                    same&=same_mod_one(
                        trans[k],
                        r->operations[candidate].fractional_translation[k],
                        tol);
                if(same){found=1;break;}
                ++lo;
            }
            if(!found) {st=OMX_E_GEOMETRY;goto done;}
        }
done:
    free(sorted);
    return st;
}

void omx_spglib_free(OMXSpglibResult *out)
{
    if(!out)return;
    free(out->operations);
    free(out->direct);
    free(out->atom_map);
    *out=(OMXSpglibResult){0};
}

OMXStatus omx_spglib_discover(
    const OMXSpglibRequest *r,OMXSpglibResult *out)
{
    struct stat sb;
    void *library=NULL;
    SpgSymmetry spg_sym=NULL;
    SpgMultiplicity spg_count=NULL;
    SpgVersion major=NULL,minor=NULL,micro=NULL;
    OMXSpglibResult tmp={0};
    int (*raw_rot)[3][3]=NULL;
    double (*raw_trans)[3]=NULL;
    double (*pos)[3]=NULL;
    double spg_lattice[3][3]; /* C API has lattice vectors as columns. */
    int *types=NULL, n_ops,n_count;
    size_t n,i,j;
    OMXStatus st=OMX_OK;
    if(!r || !out || !r->crystal || !r->spglib_shared_object)
        return OMX_E_NULL;
    if(out->operations || out->direct || out->atom_map)
        return OMX_E_RANGE;
    st=omx_validate_crystal(r->crystal);
    if(st!=OMX_OK)return st;
    n=r->crystal->n_atom;
    if(!isfinite(r->symprec_bohr) || r->symprec_bohr<=0 ||
       r->symprec_bohr>1e-3 || !r->max_operations ||
       r->max_operations>INT_MAX || n>INT_MAX ||
       n>SIZE_MAX/sizeof(*pos))
        return OMX_E_RANGE;
    if(lstat(r->spglib_shared_object,&sb)!=0 ||
       !S_ISREG(sb.st_mode))return OMX_E_UNSUPPORTED;
    library=dlopen(r->spglib_shared_object,RTLD_NOW|RTLD_LOCAL);
    if(!library)return OMX_E_UNSUPPORTED;
    if(!symbol(library,"spg_get_symmetry",&spg_sym,sizeof(spg_sym)) ||
       !symbol(library,"spg_get_multiplicity",&spg_count,
               sizeof(spg_count)) ||
       !symbol(library,"spg_get_major_version",&major,sizeof(major)) ||
       !symbol(library,"spg_get_minor_version",&minor,sizeof(minor)) ||
       !symbol(library,"spg_get_micro_version",&micro,sizeof(micro))) {
        st=OMX_E_UNSUPPORTED;goto done;
    }
    for(i=0;i<3;++i)
        for(j=0;j<3;++j)
            spg_lattice[i][j]=r->crystal->direct_bohr[j][i];
    pos=calloc(n,sizeof(*pos));
    types=calloc(n,sizeof(*types));
    if(!pos || !types) {st=OMX_E_MEMORY;goto done;}
    for(i=0;i<n;++i) {
        if(r->crystal->atom_species[i]>=INT_MAX) {
            st=OMX_E_OVERFLOW;goto done;
        }
        types[i]=(int)r->crystal->atom_species[i]+1;
        for(j=0;j<3;++j)
            pos[i][j]=mod_one(r->crystal->atom_frac[i][j]);
    }
    n_count=spg_count((const double (*)[3])spg_lattice,
                      (const double (*)[3])pos,types,(int)n,
                      r->symprec_bohr);
    if(n_count<=0 || (size_t)n_count>r->max_operations) {
        st=OMX_E_CAPACITY;goto done;
    }
    tmp.n_atom=n;
    tmp.n_operations=(size_t)n_count;
    if(tmp.n_operations>SIZE_MAX/n ||
       tmp.n_operations*n>SIZE_MAX/sizeof(*tmp.atom_map)) {
        st=OMX_E_OVERFLOW;goto done;
    }
    tmp.operations=calloc(tmp.n_operations,sizeof(*tmp.operations));
    tmp.direct=calloc(tmp.n_operations,sizeof(*tmp.direct));
    tmp.atom_map=calloc(tmp.n_operations*n,sizeof(*tmp.atom_map));
    raw_rot=calloc(tmp.n_operations,sizeof(*raw_rot));
    raw_trans=calloc(tmp.n_operations,sizeof(*raw_trans));
    if(!tmp.operations || !tmp.direct || !tmp.atom_map ||
       !raw_rot || !raw_trans) {st=OMX_E_MEMORY;goto done;}
    n_ops=spg_sym(raw_rot,raw_trans,n_count,
                  (const double (*)[3])spg_lattice,
                  (const double (*)[3])pos,types,(int)n,
                  r->symprec_bohr);
    if(n_ops!=n_count) {st=OMX_E_GEOMETRY;goto done;}
    tmp.version_major=major();
    tmp.version_minor=minor();
    tmp.version_micro=micro();
    if(tmp.version_major<=0 || tmp.version_minor<0 ||
       tmp.version_micro<0) {st=OMX_E_UNSUPPORTED;goto done;}
    for(i=0;i<tmp.n_operations;++i) {
        for(j=0;j<3;++j) {
            if(!isfinite(raw_trans[i][j])) {
                st=OMX_E_NONFINITE;goto done;
            }
            tmp.operations[i].fractional_translation[j]=
                mod_one(raw_trans[i][j]);
            for(size_t k=0;k<3;++k) {
                int value=raw_rot[i][j][k];
                if(value<-16 || value>16) {
                    st=OMX_E_OVERFLOW;goto done;
                }
                tmp.direct[i][j][k]=(int32_t)value;
            }
        }
        st=reciprocal((const int32_t (*)[3])tmp.direct[i],
                      &tmp.operations[i]);
        if(st!=OMX_OK)goto done;
        st=omx_kmap_validate_crystal_operation(
            r->crystal,&tmp.operations[i],
            (const int32_t (*)[3])tmp.direct[i],1e-6);
        if(st!=OMX_OK)goto done;
        st=site_map(r->crystal,
                    (const int32_t (*)[3])tmp.direct[i],
                    &tmp.operations[i],
                    tmp.atom_map,n,i*n,1e-6);
        if(st!=OMX_OK)goto done;
    }
    st=group_check(&tmp);
    if(st==OMX_OK) {
        *out=tmp;
        tmp=(OMXSpglibResult){0};
    }
done:
    omx_spglib_free(&tmp);
    free(raw_rot);
    free(raw_trans);
    free(pos);
    free(types);
    (void)dlclose(library);
    return st;
}
