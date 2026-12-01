/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_center_mixing.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int valid_complex(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

static OMXStatus check_unitary(const double complex *m, size_t n)
{
    size_t a, b, j;
    for (a=0; a<n; ++a) {
        for (b=0; b<n; ++b) {
            double complex dot = 0.0;
            for (j=0; j<n; ++j)
                dot += conj(m[j*n+a]) * m[j*n+b];
            if (!valid_complex(dot))
                return OMX_E_NONFINITE;
            if (cabs(dot-(a==b ? 1.0 : 0.0)) > 1.0e-8)
                return OMX_E_GEOMETRY;
        }
    }
    return OMX_OK;
}

OMXStatus omx_p1g3_build_center_mixing(
    const OMXKSymmetry *operation,
    const int32_t direct_rotation[3][3],
    const int64_t bz_shift[3],
    const double source_k[3], const double target_k[3],
    const double (*source_centers)[3],
    const double (*target_centers)[3], size_t n_cwf,
    const double complex *orbital_unitary,
    double tolerance,
    double complex *result, size_t result_capacity)
{
    double complex *scratch = NULL;
    size_t a,b,j,l;
    const long double two_pi =
        6.283185307179586476925286766559005768L;
    OMXStatus status;
    if (!operation || !direct_rotation || !bz_shift || !source_k ||
        !target_k || !source_centers || !target_centers ||
        !orbital_unitary || !result)
        return OMX_E_NULL;
    if (n_cwf==0 || !isfinite(tolerance) ||
        tolerance<=0.0 || tolerance>1.0e-6)
        return OMX_E_RANGE;
    if (n_cwf>SIZE_MAX/n_cwf)
        return OMX_E_OVERFLOW;
    if (result_capacity<n_cwf*n_cwf)
        return OMX_E_CAPACITY;
    if (n_cwf*n_cwf>SIZE_MAX/sizeof(*scratch))
        return OMX_E_OVERFLOW;
    status=omx_kmap_validate_symmetry(operation);
    if (status!=OMX_OK)
        return status;
    for (j=0; j<3; ++j) {
        long double k = 0.0L;
        for (l=0; l<3; ++l) {
            int64_t dual=0;
            for (size_t z=0; z<3; ++z)
                dual += (int64_t)direct_rotation[z][j] *
                        operation->reciprocal_rotation[z][l];
            if (dual!=(j==l ? 1 : 0))
                return OMX_E_GEOMETRY;
            if (!isfinite(source_k[l]) || !isfinite(target_k[l]))
                return OMX_E_NONFINITE;
            k += (long double)operation->reciprocal_rotation[j][l] *
                 (long double)source_k[l];
        }
        k = (operation->time_reversal ? -k : k) -
            (long double)bz_shift[j];
        if (fabsl(k-(long double)target_k[j])>tolerance)
            return OMX_E_GEOMETRY;
    }
    for (a=0; a<n_cwf*n_cwf; ++a) {
        if (!valid_complex(orbital_unitary[a]))
            return OMX_E_NONFINITE;
    }
    status=check_unitary(orbital_unitary,n_cwf);
    if (status!=OMX_OK)
        return status;
    scratch=(double complex *)malloc(n_cwf*n_cwf*sizeof(*scratch));
    if (!scratch)
        return OMX_E_MEMORY;
    for (a=0; a<n_cwf; ++a) {
        for (b=0; b<n_cwf; ++b) {
            long double cell[3], angle=0.0L;
            double rad;
            if (cabs(orbital_unitary[a*n_cwf+b])<=1.0e-14) {
                scratch[a*n_cwf+b]=0.0;
                continue;
            }
            for (j=0; j<3; ++j) {
                long double delta = (long double)operation->fractional_translation[j] -
                    (long double)target_centers[b][j];
                if (!isfinite(target_centers[b][j]))
                    { status=OMX_E_NONFINITE; goto done; }
                for (l=0; l<3; ++l) {
                    if (!isfinite(source_centers[a][l]))
                        { status=OMX_E_NONFINITE; goto done; }
                    delta+=(long double)direct_rotation[j][l] *
                           (long double)source_centers[a][l];
                }
                cell[j]=nearbyintl(delta);
                if (!isfinite(cell[j]) || fabsl(delta-cell[j])>tolerance)
                    { status=OMX_E_GEOMETRY; goto done; }
                angle+=(long double)target_k[j]*cell[j];
            }
            rad=(double)remainderl(two_pi*angle,two_pi);
            scratch[a*n_cwf+b]=orbital_unitary[a*n_cwf+b] *
                (cos(rad)+I*sin(rad));
            if (!valid_complex(scratch[a*n_cwf+b]))
                { status=OMX_E_NONFINITE; goto done; }
        }
    }
    status=check_unitary(scratch,n_cwf);
    if (status!=OMX_OK)
        goto done;
    memcpy(result,scratch,n_cwf*n_cwf*sizeof(*scratch));
done:
    free(scratch);
    return status;
}
