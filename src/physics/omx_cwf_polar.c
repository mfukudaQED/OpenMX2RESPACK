/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_cwf_polar.h"
#include "omx_berry_centers.h"
#include "omx_types.h"

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef double complex Z;

static Z val(OMXInputComplex a) { return a.real + I * a.imag; }

static OMXInputComplex pack(Z a)
{
    OMXInputComplex b = {creal(a), cimag(a)};
    return b;
}

static int finite_z(Z z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

static double max2(double a, double b) { return a > b ? a : b; }

/*
 * One-sided complex Jacobi: A V = B with orthogonal columns B.
 * Right unitary rotations preserve B B^dagger, and V is accumulated.
 * No singular-value regularization is performed.
 */
static OMXStatus thin_svd(Z *b, Z *v, double *sigma,
                          size_t m, size_t n, size_t *used)
{
    size_t i, j, p, q, sweep;
    const double orth_tol = 2e-14;
    const size_t max_sweeps = 80;
    for (i = 0; i < n; ++i) v[i * n + i] = 1.0;

    for (sweep = 0; sweep < max_sweeps; ++sweep) {
        int converged = 1;
        for (p = 0; p < n; ++p)
            for (q = p + 1; q < n; ++q) {
                double xp = 0.0, xq = 0.0, r, tau, t, c, s;
                Z overlap = 0.0, phase;
                for (i = 0; i < m; ++i) {
                    Z bp = b[i * n + p], bq = b[i * n + q];
                    xp += creal(conj(bp) * bp);
                    xq += creal(conj(bq) * bq);
                    overlap += conj(bp) * bq;
                }
                r = cabs(overlap);
                if (!isfinite(xp) || !isfinite(xq) || !isfinite(r))
                    return OMX_E_NONFINITE;
                if (xp == 0.0 || xq == 0.0 || r == 0.0) continue;
                if (r <= orth_tol * sqrt(xp) * sqrt(xq)) continue;
                converged = 0;
                tau = (xq - xp) / (2.0 * r);
                if (!isfinite(tau)) return OMX_E_NONFINITE;
                t = copysign(1.0, tau) / (fabs(tau) + hypot(1.0, tau));
                c = 1.0 / hypot(1.0, t);
                s = c * t;
                phase = overlap / r;
                for (i = 0; i < m; ++i) {
                    Z bp = b[i * n + p], bq = b[i * n + q];
                    Z bp_new = c * bp - s * conj(phase) * bq;
                    Z bq_new = s * phase * bp + c * bq;
                    if (!finite_z(bp_new) || !finite_z(bq_new))
                        return OMX_E_NONFINITE;
                    b[i * n + p] = bp_new;
                    b[i * n + q] = bq_new;
                }
                for (j = 0; j < n; ++j) {
                    Z vp = v[j * n + p], vq = v[j * n + q];
                    Z vp_new = c * vp - s * conj(phase) * vq;
                    Z vq_new = s * phase * vp + c * vq;
                    if (!finite_z(vp_new) || !finite_z(vq_new))
                        return OMX_E_NONFINITE;
                    v[j * n + p] = vp_new;
                    v[j * n + q] = vq_new;
                }
            }
        if (converged) break;
    }
    if (sweep == max_sweeps) return OMX_E_RANGE;
    *used = sweep;
    for (j = 0; j < n; ++j) {
        double x = 0.0;
        for (i = 0; i < m; ++i) {
            Z z = b[i * n + j];
            x += creal(conj(z) * z);
        }
        if (!isfinite(x) || x < 0.0) return OMX_E_NONFINITE;
        sigma[j] = sqrt(x);
    }
    return OMX_OK;
}


/* Polar factor of the exported weighted AMN, using the same thin SVD
 * as the AO projector kernel. No independent projector is constructed. */
OMXStatus omx_cwf_export_polar(const OMXInputComplex *a,size_t m,size_t n,
    double complex *q)
{
    size_t mn,nn,sweeps;
    Z *b=NULL,*v=NULL;
    double *sigma=NULL,smin=INFINITY,smax=0;
    OMXStatus st=OMX_E_RANGE;
    if(!a||!q||!n||m<n)return OMX_E_RANGE;
    if(omx_checked_multiply(m,n,&mn)!=OMX_OK ||
       omx_checked_multiply(n,n,&nn)!=OMX_OK ||
       mn>SIZE_MAX/sizeof(Z)||nn>SIZE_MAX/sizeof(Z)||
       n>SIZE_MAX/sizeof(double))return OMX_E_OVERFLOW;
    b=calloc(mn,sizeof(*b));v=calloc(nn,sizeof(*v));sigma=calloc(n,sizeof(*sigma));
    if(!b||!v||!sigma){st=OMX_E_MEMORY;goto done;}
    for(size_t i=0;i<mn;++i){
        b[i]=val(a[i]);
        if(!finite_z(b[i])){st=OMX_E_NONFINITE;goto done;}
    }
    st=thin_svd(b,v,sigma,m,n,&sweeps);if(st!=OMX_OK)goto done;
    st=OMX_E_RANGE;
    for(size_t i=0;i<n;++i){smin=fmin(smin,sigma[i]);smax=fmax(smax,sigma[i]);}
    if(smin<=1e-8||smin/smax<1e-10)goto done;
    for(size_t i=0;i<m;++i)for(size_t j=0;j<n;++j){
        Z z=0;
        for(size_t k=0;k<n;++k)z+=b[i*n+k]/sigma[k]*conj(v[j*n+k]);
        q[i*n+j]=z;
    }
    for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){
        Z z=0;
        for(size_t k=0;k<m;++k)z+=conj(q[k*n+i])*q[k*n+j];
        if(!finite_z(z)||cabs(z-(i==j?1.:0.))>1e-10)goto done;
    }
    st=OMX_OK;
done:
    free(b);free(v);free(sigma);return st;
}

OMXStatus omx_cwf_polar_projectors(
    const OMXCWFPolarRequest *r, OMXCWFPolarDiagnostics *out)
{
    size_t m, n, ao, ao2, mn, cn, mm, nn;
    size_t i, j, k, l;
    Z *b = NULL, *v = NULL, *q = NULL, *p = NULL, *phi = NULL;
    Z *f = NULL, *pa = NULL, *h = NULL, *sc = NULL;
    double *sigma = NULL, *sorted = NULL;
    OMXCWFPolarDiagnostics d = {0};
    OMXStatus st = OMX_OK;

    if (!r || !out || !r->window_source_band_ids0 ||
        !r->energy_window_ha || !r->a_weighted ||
        !r->c_window || !r->s || !r->q || !r->p_band ||
        !r->p_ao || !r->h_cwf || !r->singular_values)
        return OMX_E_NULL;
    m = r->n_window; n = r->n_cwf; ao = r->n_ao;
    if (!m || !n || !ao || m < n || m > ao || m > r->n_source_band)
        return OMX_E_RANGE;
    st = omx_checked_multiply(m, n, &mn);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(ao, m, &cn);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(m, m, &mm);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(ao, ao, &ao2);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(n, n, &nn);
    if (st != OMX_OK) return st;
    if (mn > SIZE_MAX / sizeof(Z) || cn > SIZE_MAX / sizeof(Z) ||
        mm > SIZE_MAX / sizeof(Z) || ao2 > SIZE_MAX / sizeof(Z) ||
        nn > SIZE_MAX / sizeof(Z) ||
        n > SIZE_MAX / sizeof(double)) return OMX_E_OVERFLOW;
    if (r->window_ids_capacity < m || r->energy_capacity < m ||
        r->a_capacity < mn || r->c_capacity < cn ||
        r->s_capacity < ao2 || r->q_capacity < mn ||
        r->p_band_capacity < mm || r->p_ao_capacity < ao2 ||
        r->h_capacity < nn || r->singular_capacity < n)
        return OMX_E_CAPACITY;
    for (i = 0; i < m; ++i) {
        if (r->window_source_band_ids0[i] >= r->n_source_band)
            return OMX_E_RANGE;
        if (!isfinite(r->energy_window_ha[i])) return OMX_E_NONFINITE;
        for (j = 0; j < i; ++j)
            if (r->window_source_band_ids0[i] ==
                r->window_source_band_ids0[j]) return OMX_E_DUPLICATE;
    }
    for (i = 0; i < mn; ++i)
        if (!finite_z(val(r->a_weighted[i]))) return OMX_E_NONFINITE;
    for (i = 0; i < cn; ++i)
        if (!finite_z(val(r->c_window[i]))) return OMX_E_NONFINITE;
    for (i = 0; i < ao2; ++i)
        if (!finite_z(val(r->s[i]))) return OMX_E_NONFINITE;

    for (i = 0; i < ao; ++i)
        for (j = i; j < ao; ++j)
            if (cabs(val(r->s[i * ao + j]) -
                     conj(val(r->s[j * ao + i]))) > 1e-8)
                return OMX_E_GEOMETRY;

    b = calloc(mn, sizeof(*b));
    v = calloc(nn, sizeof(*v));
    q = calloc(mn, sizeof(*q));
    p = calloc(mm, sizeof(*p));
    phi = calloc(ao * n, sizeof(*phi));
    f = calloc(ao2, sizeof(*f));
    pa = calloc(ao2, sizeof(*pa));
    h = calloc(nn, sizeof(*h));
    sc = calloc(cn, sizeof(*sc));
    sigma = calloc(n, sizeof(*sigma));
    sorted = calloc(n, sizeof(*sorted));
    if (!b || !v || !q || !p || !phi || !f || !pa || !h ||
        !sc || !sigma || !sorted) {
        st = OMX_E_MEMORY;
        goto done;
    }

    for (i = 0; i < mn; ++i) b[i] = val(r->a_weighted[i]);
    st = thin_svd(b, v, sigma, m, n, &d.jacobi_sweeps);
    if (st != OMX_OK) goto done;
    d.sigma_max = 0.0;
    d.sigma_min = INFINITY;
    for (j = 0; j < n; ++j) {
        d.sigma_max = max2(d.sigma_max, sigma[j]);
        if (sigma[j] < d.sigma_min) d.sigma_min = sigma[j];
        sorted[j] = sigma[j];
    }
    if (d.sigma_max <= 0.0 || d.sigma_min / d.sigma_max < 1e-10) {
        st = OMX_E_RANGE;
        goto done;
    }
    d.condition_number = d.sigma_max / d.sigma_min;
    if (!isfinite(d.condition_number)) {
        st = OMX_E_NONFINITE;
        goto done;
    }

    /* Polar factor Q = (B Sigma^{-1}) V^dagger. */
    for (i = 0; i < m; ++i)
        for (j = 0; j < n; ++j) {
            Z z = 0.0;
            for (k = 0; k < n; ++k)
                z += (b[i * n + k] / sigma[k]) * conj(v[j * n + k]);
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            q[i * n + j] = z;
        }
    for (j = 0; j < n; ++j)
        for (l = 0; l < n; ++l) {
            Z z = 0.0;
            for (i = 0; i < m; ++i)
                z += conj(q[i * n + j]) * q[i * n + l];
            d.max_q_orthogonality = max2(d.max_q_orthogonality,
                cabs(z - (j == l ? 1.0 : 0.0)));
        }
    if (!isfinite(d.max_q_orthogonality) ||
        d.max_q_orthogonality > 1e-8) {
        st = OMX_E_RANGE;
        goto done;
    }

    /* Validate the source KS window in the supplied nonorthogonal metric. */
    for (i = 0; i < ao; ++i)
        for (j = 0; j < m; ++j) {
            Z z = 0.0;
            for (k = 0; k < ao; ++k)
                z += val(r->s[i * ao + k]) *
                     val(r->c_window[k * m + j]);
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            sc[i * m + j] = z;
        }
    for (j = 0; j < m; ++j)
        for (l = 0; l < m; ++l) {
            Z z = 0.0;
            for (i = 0; i < ao; ++i)
                z += conj(val(r->c_window[i * m + j])) * sc[i * m + l];
            d.max_c_s_orthogonality = max2(d.max_c_s_orthogonality,
                cabs(z - (j == l ? 1.0 : 0.0)));
        }
    if (!isfinite(d.max_c_s_orthogonality) ||
        d.max_c_s_orthogonality > 1e-8) {
        st = OMX_E_RANGE;
        goto done;
    }

    /* KS-band projector, and Hermitian CWF Hamiltonian in absolute Ha. */
    for (i = 0; i < m; ++i)
        for (j = 0; j < m; ++j) {
            Z z = 0.0;
            for (k = 0; k < n; ++k)
                z += q[i * n + k] * conj(q[j * n + k]);
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            p[i * m + j] = z;
        }
    for (i = 0; i < n; ++i)
        for (j = 0; j < n; ++j) {
            Z z = 0.0;
            for (k = 0; k < m; ++k)
                z += conj(q[k * n + i]) * r->energy_window_ha[k] *
                     q[k * n + j];
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            h[i * n + j] = z;
        }
    {
        Z trace = 0.0;
        for (i = 0; i < m; ++i) trace += p[i * m + i];
        d.band_trace_error = cabs(trace - (double)n);
    }
    for (i = 0; i < m; ++i)
        for (j = 0; j < m; ++j) {
            Z pp = 0.0;
            for (k = 0; k < m; ++k)
                pp += p[i * m + k] * p[k * m + j];
            d.max_band_idempotence = max2(d.max_band_idempotence,
                cabs(pp - p[i * m + j]));
            d.max_band_hermiticity = max2(d.max_band_hermiticity,
                cabs(p[i * m + j] - conj(p[j * m + i])));
        }
    for (i = 0; i < n; ++i)
        for (j = 0; j < n; ++j)
            d.max_h_hermiticity = max2(d.max_h_hermiticity,
                cabs(h[i * n + j] - conj(h[j * n + i])));

    /* AO-space S-orthogonal projector Phi Phi^dagger S. */
    for (i = 0; i < ao; ++i)
        for (j = 0; j < n; ++j) {
            Z z = 0.0;
            for (k = 0; k < m; ++k)
                z += val(r->c_window[i * m + k]) * q[k * n + j];
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            phi[i * n + j] = z;
        }
    for (i = 0; i < ao; ++i)
        for (j = 0; j < ao; ++j) {
            Z z = 0.0;
            for (k = 0; k < n; ++k)
                z += phi[i * n + k] * conj(phi[j * n + k]);
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            f[i * ao + j] = z;
        }
    for (i = 0; i < ao; ++i)
        for (j = 0; j < ao; ++j) {
            Z z = 0.0;
            for (k = 0; k < ao; ++k)
                z += f[i * ao + k] * val(r->s[k * ao + j]);
            if (!finite_z(z)) {
                st = OMX_E_NONFINITE;
                goto done;
            }
            pa[i * ao + j] = z;
        }
    for (i = 0; i < ao; ++i)
        for (j = 0; j < ao; ++j) {
            Z pp = 0.0, spij = 0.0, spji = 0.0;
            for (k = 0; k < ao; ++k) {
                pp += pa[i * ao + k] * pa[k * ao + j];
                spij += val(r->s[i * ao + k]) * pa[k * ao + j];
                spji += val(r->s[j * ao + k]) * pa[k * ao + i];
            }
            d.max_ao_idempotence = max2(d.max_ao_idempotence,
                cabs(pp - pa[i * ao + j]));
            d.max_ao_s_hermiticity = max2(d.max_ao_s_hermiticity,
                cabs(spij - conj(spji)));
        }

    if (!isfinite(d.max_band_idempotence) ||
        !isfinite(d.max_band_hermiticity) ||
        !isfinite(d.band_trace_error) ||
        !isfinite(d.max_ao_idempotence) ||
        !isfinite(d.max_ao_s_hermiticity) ||
        !isfinite(d.max_h_hermiticity)) {
        st = OMX_E_NONFINITE;
        goto done;
    }
    if (d.max_band_idempotence > 1e-8 ||
        d.max_band_hermiticity > 1e-8 ||
        d.band_trace_error > 1e-8 ||
        d.max_ao_idempotence > 1e-8 ||
        d.max_ao_s_hermiticity > 1e-8 ||
        d.max_h_hermiticity > 1e-8) {
        st = OMX_E_RANGE;
        goto done;
    }

    /* Descending singular values; only commit caller outputs on success. */
    for (i = 1; i < n; ++i) {
        double s = sorted[i];
        j = i;
        while (j && sorted[j - 1] < s) {
            sorted[j] = sorted[j - 1];
            --j;
        }
        sorted[j] = s;
    }
    for (i = 0; i < mn; ++i) r->q[i] = pack(q[i]);
    for (i = 0; i < mm; ++i) r->p_band[i] = pack(p[i]);
    for (i = 0; i < ao2; ++i) r->p_ao[i] = pack(pa[i]);
    for (i = 0; i < nn; ++i) r->h_cwf[i] = pack(h[i]);
    for (i = 0; i < n; ++i) r->singular_values[i] = sorted[i];
    *out = d;

done:
    free(b);
    free(v);
    free(q);
    free(p);
    free(phi);
    free(f);
    free(pa);
    free(h);
    free(sc);
    free(sigma);
    free(sorted);
    return st;
}
