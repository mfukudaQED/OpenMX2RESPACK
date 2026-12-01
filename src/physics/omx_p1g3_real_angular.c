/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_real_angular.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

#define OMX_TWOPI 6.283185307179586476925286766559
#define OMX_GOLDEN_ANGLE 2.399963229728653322231555506633
#define OMX_SAMPLES 96
#define OMX_HOLDOUT 37

OMXStatus omx_p1g3_real_harmonics(
    int l, const double direction[3], double components[7])
{
    double x,y,z,n,ux,uy,uz;
    size_t i;
    if (!direction || !components) return OMX_E_NULL;
    if (l<0 || l>3) return OMX_E_UNSUPPORTED;
    for (i=0;i<3;++i)
        if (!isfinite(direction[i])) return OMX_E_NONFINITE;
    n=hypot(hypot(direction[0],direction[1]),direction[2]);
    if (!isfinite(n) || !(n>1e-14)) return OMX_E_RANGE;
    x=direction[0]/n; y=direction[1]/n; z=direction[2]/n;
    ux=x*x; uy=y*y; uz=z*z;
    for (i=0;i<7;++i) components[i]=0.0;
    if (l==0) {
        components[0]=0.282094791773878;
    } else if (l==1) {
        components[0]=0.48860251190292*x;
        components[1]=0.48860251190292*y;
        components[2]=0.48860251190292*z;
    } else if (l==2) {
        components[0]=0.94617469575756*uz-0.31539156525252;
        components[1]=0.54627421529604*(ux-uy);
        components[2]=1.09254843059208*x*y;
        components[3]=1.09254843059208*x*z;
        components[4]=1.09254843059208*y*z;
    } else {
        components[0]=0.373176332590116*(5.0*uz*z-3.0*z);
        components[1]=0.457045799464466*x*(5.0*uz-1.0);
        components[2]=0.457045799464466*y*(5.0*uz-1.0);
        components[3]=1.44530572132028*z*(ux-uy);
        components[4]=2.89061144264055*x*y*z;
        components[5]=0.590043589926644*x*(ux-3.0*uy);
        components[6]=0.590043589926644*y*(3.0*ux-uy);
    }
    return OMX_OK;
}

static void direction(size_t sample, size_t count, int holdout,
                      double unit[3])
{
    const double f=(double)sample+0.5;
    const double z=2.0*f/(double)count-1.0;
    const double azimuth=OMX_GOLDEN_ANGLE*f+
        (holdout ? 0.5141592653589793 : 0.0);
    const double radial=sqrt(fmax(0.0,1.0-z*z));
    unit[0]=radial*cos(azimuth);
    unit[1]=radial*sin(azimuth);
    unit[2]=z;
}

/* Solve the SPD sampled Gram with all 2l+1 source functions as RHS. */
static OMXStatus solve_gram(double augmented[7][14], size_t n)
{
    size_t i,j,pivot,k;
    for (i=0;i<n;++i) {
        double best=fabs(augmented[i][i]);
        pivot=i;
        for (j=i+1;j<n;++j) {
            if (fabs(augmented[j][i])>best) {
                best=fabs(augmented[j][i]);
                pivot=j;
            }
        }
        if (!isfinite(best) || best<1e-12) return OMX_E_GEOMETRY;
        if (pivot!=i) {
            for (k=0;k<2*n;++k) {
                double t=augmented[i][k];
                augmented[i][k]=augmented[pivot][k];
                augmented[pivot][k]=t;
            }
        }
        {
            const double diagonal=augmented[i][i];
            for (k=0;k<2*n;++k) augmented[i][k]/=diagonal;
        }
        for (j=0;j<n;++j) {
            double factor;
            if (j==i) continue;
            factor=augmented[j][i];
            for (k=0;k<2*n;++k)
                augmented[j][k]-=factor*augmented[i][k];
        }
    }
    return OMX_OK;
}

OMXStatus omx_p1g3_real_angular_rotation(
    const OMXInputSCFOUT *scf, const int32_t direct_rotation[3][3],
    int l, double tolerance, double complex *d_out, size_t capacity)
{
    double cart[3][3]={{0.0}}, augmented[7][14]={{0.0}};
    double derived[7][7]={{0.0}};
    size_t n, row,col,i,j,a,b,sample;
    OMXStatus st;
    const double metric_tolerance=1e-9;
    if (!scf || !direct_rotation || !d_out) return OMX_E_NULL;
    if (l<0 || l>3) return OMX_E_UNSUPPORTED;
    if (!isfinite(tolerance) || tolerance<=0 || tolerance>1e-6)
        return OMX_E_RANGE;
    n=(size_t)(2*l+1);
    if (capacity<n*n) return OMX_E_CAPACITY;
    /* Cartesian R = A^T D A^-T; reciprocal rows = 2pi A^-T. */
    for (i=0;i<3;++i) {
        for (j=0;j<3;++j) {
            double value=0.0;
            for (a=0;a<3;++a) {
                for (b=0;b<3;++b) {
                    double position=scf->direct_bohr[a][i];
                    double reciprocal=scf->reciprocal_inv_bohr[b][j];
                    if (!isfinite(position) || !isfinite(reciprocal))
                        return OMX_E_NONFINITE;
                    if (direct_rotation[a][b]<-1000 ||
                        direct_rotation[a][b]>1000)
                        return OMX_E_OVERFLOW;
                    value+=position*(double)direct_rotation[a][b]*
                           reciprocal/OMX_TWOPI;
                }
            }
            cart[i][j]=value;
        }
    }
    for (i=0;i<3;++i) {
        for (j=0;j<3;++j) {
            double metric=0.0, dual=0.0;
            for (a=0;a<3;++a) {
                metric+=cart[a][i]*cart[a][j];
                dual+=scf->direct_bohr[i][a]*
                      scf->reciprocal_inv_bohr[j][a];
            }
            if (!isfinite(metric) || !isfinite(dual))
                return OMX_E_NONFINITE;
            if (fabs(metric-(i==j ? 1.0:0.0))>metric_tolerance ||
                fabs(dual-(i==j ? OMX_TWOPI:0.0))>metric_tolerance)
                return OMX_E_GEOMETRY;
        }
    }
    for (sample=0;sample<OMX_SAMPLES;++sample) {
        double unit[3], inverse[3]={0.0};
        double y[7], rotated[7];
        direction(sample,OMX_SAMPLES,0,unit);
        for (i=0;i<3;++i)
            for (j=0;j<3;++j)
                inverse[i]+=cart[j][i]*unit[j];
        st=omx_p1g3_real_harmonics(l,unit,y);
        if (st!=OMX_OK) return st;
        st=omx_p1g3_real_harmonics(l,inverse,rotated);
        if (st!=OMX_OK) return st;
        for (i=0;i<n;++i) {
            for (j=0;j<n;++j) {
                augmented[i][j]+=y[i]*y[j];
                augmented[i][n+j]+=y[i]*rotated[j];
            }
        }
    }
    st=solve_gram(augmented,n);
    if (st!=OMX_OK) return st;
    for (a=0;a<n;++a)
        for (b=0;b<n;++b)
            derived[a][b]=augmented[b][n+a];

    /* Independent unitarity and unseen-direction acceptance. */
    for (row=0;row<n;++row) {
        for (col=0;col<n;++col) {
            double sum=0.0;
            for (i=0;i<n;++i)
                sum+=derived[i][row]*derived[i][col];
            if (!isfinite(sum) ||
                fabs(sum-(row==col ? 1.0:0.0))>tolerance)
                return OMX_E_GEOMETRY;
        }
    }
    for (sample=0;sample<OMX_HOLDOUT;++sample) {
        double unit[3], inverse[3]={0.0}, y[7], y_inv[7];
        direction(sample,OMX_HOLDOUT,1,unit);
        for (i=0;i<3;++i)
            for (j=0;j<3;++j)
                inverse[i]+=cart[j][i]*unit[j];
        st=omx_p1g3_real_harmonics(l,unit,y);
        if (st!=OMX_OK) return st;
        st=omx_p1g3_real_harmonics(l,inverse,y_inv);
        if (st!=OMX_OK) return st;
        for (a=0;a<n;++a) {
            double predicted=0.0;
            for (b=0;b<n;++b)
                predicted+=derived[a][b]*y[b];
            if (!isfinite(predicted) ||
                fabs(predicted-y_inv[a])>tolerance)
                return OMX_E_GEOMETRY;
        }
    }
    for (a=0;a<n;++a)
        for (b=0;b<n;++b)
            d_out[a*n+b]=derived[a][b];
    return OMX_OK;
}
