/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_g_cutoff.h"

#include <float.h>
#include <math.h>
#include <stdint.h>

#define TWO_PI 6.283185307179586476925286766559

/*
 * The bounding box may be much larger than the physical ellipsoid in an
 * extremely skew cell. Reject pathological work before any output writes.
 */
#define MAX_G_CANDIDATES UINT64_C(50000000)

static int finite_vector(const double v[3])
{
    return isfinite(v[0]) && isfinite(v[1]) && isfinite(v[2]);
}

static OMXStatus source_bounds(const OMXGCutoffRequest *r,
                               int64_t low[3], int64_t high[3])
{
    const double (*a)[3] = r->scf->direct_bohr;
    const double (*b)[3] = r->scf->reciprocal_inv_bohr;
    double qmax = sqrt(r->ecut_ry);
    uint64_t product = 1;
    size_t i, j, h;
    if(!finite_vector(r->k_frac) || !isfinite(r->ecut_ry) ||
       !(r->ecut_ry > 0.0) || !isfinite(qmax))
        return OMX_E_NONFINITE;
    for(i=0;i<3;++i) {
        double sq=0.0, span, lo, hi;
        for(j=0;j<3;++j) {
            double dot=0.0;
            if(!isfinite(a[i][j]) || !isfinite(b[i][j]))
                return OMX_E_NONFINITE;
            sq+=a[i][j]*a[i][j];
            for(h=0;h<3;++h)
                dot+=a[i][h]*b[j][h];
            if(!isfinite(dot) || fabs(dot-(i==j?TWO_PI:0.0))>1e-8)
                return OMX_E_GEOMETRY;
        }
        if(!(sq>0.0) || !isfinite(sq)) return OMX_E_GEOMETRY;
        span=qmax*sqrt(sq)/TWO_PI;
        lo=ceil(-r->k_frac[i]-span);
        hi=floor(-r->k_frac[i]+span);
        if(!isfinite(lo) || !isfinite(hi) ||
           fabs(lo)>(double)INT64_MAX/4 ||
           fabs(hi)>(double)INT64_MAX/4)
            return OMX_E_OVERFLOW;
        low[i]=(int64_t)lo;
        high[i]=(int64_t)hi;
        if(high[i]<low[i])return OMX_E_RANGE;
        {
            uint64_t length=(uint64_t)(high[i]-low[i])+UINT64_C(1);
            if(length>MAX_G_CANDIDATES/product)
                return OMX_E_CAPACITY;
            product*=length;
        }
    }
    return OMX_OK;
}

static double norm_kg2(const OMXGCutoffRequest *r,
                       int64_t x,int64_t y,int64_t z)
{
    const double (*b)[3] = r->scf->reciprocal_inv_bohr;
    const int64_t g[3]={x,y,z};
    double q[3]={0.,0.,0.};
    for(size_t i=0;i<3;++i)
        for(size_t j=0;j<3;++j)
            q[j]+=(r->k_frac[i]+(double)g[i])*b[i][j];
    return q[0]*q[0]+q[1]*q[1]+q[2]*q[2];
}

OMXStatus omx_g_cutoff_native(const OMXGCutoffRequest *r)
{
    int64_t low[3],high[3];
    size_t count=0;
    OMXStatus st;
    if(!r || !r->scf || !r->n_g || !r->g)return OMX_E_NULL;
    st=source_bounds(r,low,high);
    if(st!=OMX_OK)return st;
    for(int64_t i=low[0];i<=high[0];++i)
        for(int64_t j=low[1];j<=high[1];++j)
            for(int64_t k=low[2];k<=high[2];++k) {
                double q2=norm_kg2(r,i,j,k);
                if(!isfinite(q2))return OMX_E_OVERFLOW;
                if(q2<=r->ecut_ry) {
                    if(count==SIZE_MAX)return OMX_E_OVERFLOW;
                    ++count;
                }
            }
    if(count==0)return OMX_E_RANGE;
    if(count>r->capacity)return OMX_E_CAPACITY;
    count=0;
    for(int64_t i=low[0];i<=high[0];++i)
        for(int64_t j=low[1];j<=high[1];++j)
            for(int64_t k=low[2];k<=high[2];++k)
                if(norm_kg2(r,i,j,k)<=r->ecut_ry) {
                    r->g[count].v[0]=i;
                    r->g[count].v[1]=j;
                    r->g[count].v[2]=k;
                    ++count;
                }
    *r->n_g=count;
    return OMX_OK;
}


OMXStatus omx_g_cutoff_native_visit(const OMXGCutoffRequest *r,
                                    OMXGCutoffVisit callback,
                                    void *context,size_t *n_total)
{
    int64_t low[3],high[3];
    size_t count=0;
    OMXStatus st;
    if(!r || !r->scf || !callback || !n_total)return OMX_E_NULL;
    st=source_bounds(r,low,high);
    if(st!=OMX_OK)return st;
    for(int64_t i=low[0];i<=high[0];++i)
        for(int64_t j=low[1];j<=high[1];++j)
            for(int64_t k=low[2];k<=high[2];++k) {
                const double norm2=norm_kg2(r,i,j,k);
                OMXGIndex g={{i,j,k}};
                if(!isfinite(norm2))return OMX_E_OVERFLOW;
                if(norm2<=r->ecut_ry) {
                    if(count==SIZE_MAX)return OMX_E_OVERFLOW;
                    st=callback(&g,context);
                    if(st!=OMX_OK)return st;
                    ++count;
                }
            }
    if(!count)return OMX_E_RANGE;
    *n_total=count;
    return OMX_OK;
}
