/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_ks_subspace.h"

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef double complex Z;

static Z value(OMXInputComplex a) { return a.real + I * a.imag; }

static OMXInputComplex pair(Z a)
{
    OMXInputComplex v = {creal(a), cimag(a)};
    return v;
}

static int finite_complex(OMXInputComplex a)
{
    return isfinite(a.real) && isfinite(a.imag);
}

static double larger(double a, double b) { return a > b ? a : b; }

/* Two-pass, fail-closed group construction for arbitrary source band counts. */
OMXStatus omx_ks_build_shared_groups(
    const double *source_energy_ha, size_t source_capacity,
    const double *solved_energy_ha, size_t solved_capacity,
    size_t n_band, double degeneracy_tol_ha,
    size_t *group_offsets0, size_t offsets_capacity,
    size_t *n_group)
{
    size_t j, groups=1, index=1;
    double low, high;
    if (!source_energy_ha || !solved_energy_ha ||
        !group_offsets0 || !n_group) return OMX_E_NULL;
    if (!n_band || n_band == SIZE_MAX ||
        !isfinite(degeneracy_tol_ha) || degeneracy_tol_ha <= 0.0)
        return OMX_E_RANGE;
    if (source_capacity < n_band || solved_capacity < n_band)
        return OMX_E_CAPACITY;
    low=0.9*degeneracy_tol_ha;
    high=1.1*degeneracy_tol_ha;
    if (!isfinite(low) || !isfinite(high) || low <= 0.0)
        return OMX_E_RANGE;
    for (j=0; j<n_band; ++j) {
        double a=source_energy_ha[j], b=solved_energy_ha[j];
        if (!isfinite(a) || !isfinite(b))return OMX_E_NONFINITE;
        if (j) {
            double srcgap=a-source_energy_ha[j-1];
            double solgap=b-solved_energy_ha[j-1];
            if (!isfinite(srcgap) || !isfinite(solgap))
                return OMX_E_NONFINITE;
            if (srcgap < 0.0 || solgap < 0.0)return OMX_E_RANGE;
            if (srcgap < low && solgap < low)continue;
            if (srcgap > high && solgap > high) {
                ++groups;
                continue;
            }
            return OMX_E_UNSUPPORTED;
        }
    }
    if (offsets_capacity < groups+1)return OMX_E_CAPACITY;
    group_offsets0[0]=0;
    for (j=1; j<n_band; ++j) {
        double srcgap=source_energy_ha[j]-source_energy_ha[j-1];
        if (srcgap > high) group_offsets0[index++]=j;
    }
    group_offsets0[index]=n_band;
    *n_group=groups;
    return OMX_OK;
}

OMXStatus omx_ks_align_cwf_subspace(
    const OMXKSSubspaceGauge *v, OMXKSSubspaceDiagnostics *out)
{
    size_t ao2, cols, nn, wn, i, j, k, l, g;
    Z *src_metric = NULL, *sol_metric = NULL, *overlap = NULL;
    Z *aligned = NULL;
    size_t *band_group = NULL, *window_pos = NULL;
    OMXStatus status = OMX_OK;
    OMXKSSubspaceDiagnostics d = {0};

    if (!v || !out || !v->s || !v->c_source || !v->c_solved ||
        !v->energy_source_ha || !v->energy_solved_ha ||
        !v->solved_band_ids0 || !v->source_band_ids0 ||
        !v->group_offsets0 || !v->window_source_band_ids0 ||
        !v->t_source || !v->block_unitary || !v->t_aligned)
        return OMX_E_NULL;
    if (!v->n_ao || !v->n_band || !v->n_cwf || !v->n_group ||
        !v->n_window || v->n_band > v->n_ao ||
        v->n_window > v->n_band || v->n_window < v->n_cwf ||
        v->n_group > v->n_band || v->n_group == SIZE_MAX ||
        !isfinite(v->energy_tol_ha) || v->energy_tol_ha < 0.0 ||
        !isfinite(v->degeneracy_tol_ha) || v->degeneracy_tol_ha <= 0.0 ||
        !isfinite(v->gauge_tol) || v->gauge_tol <= 0.0 ||
        v->gauge_tol > 1e-8) return OMX_E_RANGE;

    status = omx_checked_multiply(v->n_ao, v->n_ao, &ao2);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_ao, v->n_band, &cols);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_band, v->n_band, &nn);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_window, v->n_cwf, &wn);
    if (status != OMX_OK) return status;
    if (cols > SIZE_MAX / sizeof(Z) || nn > SIZE_MAX / sizeof(Z) ||
        wn > SIZE_MAX / sizeof(Z) ||
        v->n_band > SIZE_MAX / sizeof(size_t)) return OMX_E_OVERFLOW;
    if (v->s_capacity < ao2 || v->source_capacity < cols ||
        v->solved_capacity < cols ||
        v->source_energy_capacity < v->n_band ||
        v->solved_energy_capacity < v->n_band ||
        v->source_ids_capacity < v->n_band ||
        v->solved_ids_capacity < v->n_band ||
        v->group_offsets_capacity < v->n_group + 1 ||
        v->window_ids_capacity < v->n_window ||
        v->t_source_capacity < wn || v->aligned_capacity < wn ||
        v->unitary_capacity < nn) return OMX_E_CAPACITY;

    for (i = 0; i < ao2; ++i)
        if (!finite_complex(v->s[i])) return OMX_E_NONFINITE;
    for (i = 0; i < cols; ++i)
        if (!finite_complex(v->c_source[i]) ||
            !finite_complex(v->c_solved[i])) return OMX_E_NONFINITE;
    for (i = 0; i < wn; ++i)
        if (!finite_complex(v->t_source[i])) return OMX_E_NONFINITE;

    for (i = 0; i < v->n_ao; ++i)
        for (j = i; j < v->n_ao; ++j)
            if (cabs(value(v->s[i * v->n_ao + j]) -
                     conj(value(v->s[j * v->n_ao + i]))) > v->gauge_tol)
                return OMX_E_GEOMETRY;

    for (j = 0; j < v->n_band; ++j) {
        double es = v->energy_source_ha[j], ec = v->energy_solved_ha[j];
        if (!isfinite(es) || !isfinite(ec)) return OMX_E_NONFINITE;
        /* This full-band adapter requires native source-index order. */
        if (v->source_band_ids0[j] != j ||
            v->solved_band_ids0[j] != j)
            return OMX_E_RANGE;
        d.max_energy_mismatch_ha = larger(d.max_energy_mismatch_ha,
                                          fabs(es - ec));
        if (fabs(es - ec) > v->energy_tol_ha) return OMX_E_RANGE;
    }

    if (v->group_offsets0[0] != 0 ||
        v->group_offsets0[v->n_group] != v->n_band)
        return OMX_E_RANGE;
    for (g = 0; g < v->n_group; ++g)
        if (v->group_offsets0[g] >= v->group_offsets0[g + 1] ||
            v->group_offsets0[g + 1] > v->n_band) return OMX_E_RANGE;

    /* Each source and solved energy gap must independently fit its group. */
    for (j = 1; j < v->n_band; ++j) {
        int boundary = 0;
        double srcgap = v->energy_source_ha[j] -
                        v->energy_source_ha[j - 1];
        double solgap = v->energy_solved_ha[j] -
                        v->energy_solved_ha[j - 1];
        for (g = 1; g < v->n_group; ++g)
            if (v->group_offsets0[g] == j) boundary = 1;
        if (srcgap < 0.0 || solgap < 0.0) return OMX_E_RANGE;
        if (boundary) {
            if (srcgap <= 1.1 * v->degeneracy_tol_ha ||
                solgap <= 1.1 * v->degeneracy_tol_ha)
                return OMX_E_UNSUPPORTED;
        } else if (srcgap >= 0.9 * v->degeneracy_tol_ha ||
                   solgap >= 0.9 * v->degeneracy_tol_ha) {
            return OMX_E_UNSUPPORTED;
        }
    }
    for (i = 0; i < v->n_window; ++i) {
        if (v->window_source_band_ids0[i] >= v->n_band)
            return OMX_E_RANGE;
        for (j = 0; j < i; ++j)
            if (v->window_source_band_ids0[i] ==
                v->window_source_band_ids0[j])
                return OMX_E_DUPLICATE;
    }
    for (g = 0; g < v->n_group; ++g) {
        size_t count = 0, begin = v->group_offsets0[g];
        size_t end = v->group_offsets0[g + 1];
        for (i = 0; i < v->n_window; ++i)
            if (v->window_source_band_ids0[i] >= begin &&
                v->window_source_band_ids0[i] < end) ++count;
        if (count && count != end - begin) return OMX_E_UNSUPPORTED;
    }

    src_metric = calloc(cols, sizeof(*src_metric));
    sol_metric = calloc(cols, sizeof(*sol_metric));
    overlap = calloc(nn, sizeof(*overlap));
    aligned = calloc(wn, sizeof(*aligned));
    band_group = calloc(v->n_band, sizeof(*band_group));
    window_pos = calloc(v->n_band, sizeof(*window_pos));
    if (!src_metric || !sol_metric || !overlap || !aligned ||
        !band_group || !window_pos) {
        status = OMX_E_MEMORY;
        goto done;
    }
    for (g = 0; g < v->n_group; ++g)
        for (j = v->group_offsets0[g]; j < v->group_offsets0[g + 1]; ++j)
            band_group[j] = g;
    for (j = 0; j < v->n_band; ++j) window_pos[j] = SIZE_MAX;
    for (j = 0; j < v->n_window; ++j)
        window_pos[v->window_source_band_ids0[j]] = j;

    for (i = 0; i < v->n_ao; ++i)
        for (j = 0; j < v->n_band; ++j) {
            Z ss = 0.0, sc = 0.0;
            for (k = 0; k < v->n_ao; ++k) {
                Z metric = value(v->s[i * v->n_ao + k]);
                ss += metric * value(v->c_source[k * v->n_band + j]);
                sc += metric * value(v->c_solved[k * v->n_band + j]);
            }
            if (!isfinite(creal(ss)) || !isfinite(cimag(ss)) ||
                !isfinite(creal(sc)) || !isfinite(cimag(sc))) {
                status = OMX_E_NONFINITE;
                goto done;
            }
            src_metric[i * v->n_band + j] = ss;
            sol_metric[i * v->n_band + j] = sc;
        }
    for (j = 0; j < v->n_band; ++j)
        for (l = 0; l < v->n_band; ++l) {
            Z ortho_source = 0.0, ortho_solved = 0.0, cross = 0.0;
            for (i = 0; i < v->n_ao; ++i) {
                ortho_source +=
                    conj(value(v->c_source[i * v->n_band + j])) *
                    src_metric[i * v->n_band + l];
                ortho_solved +=
                    conj(value(v->c_solved[i * v->n_band + j])) *
                    sol_metric[i * v->n_band + l];
                cross += conj(value(v->c_solved[i * v->n_band + j])) *
                         src_metric[i * v->n_band + l];
            }
            if (!isfinite(creal(ortho_source)) ||
                !isfinite(cimag(ortho_source)) ||
                !isfinite(creal(ortho_solved)) ||
                !isfinite(cimag(ortho_solved)) ||
                !isfinite(creal(cross)) || !isfinite(cimag(cross))) {
                status = OMX_E_NONFINITE;
                goto done;
            }
            d.max_s_orthogonality = larger(d.max_s_orthogonality,
                larger(cabs(ortho_source - (j == l ? 1.0 : 0.0)),
                       cabs(ortho_solved - (j == l ? 1.0 : 0.0))));
            if (band_group[j] == band_group[l])
                overlap[j * v->n_band + l] = cross;
            else
                d.max_intergroup_overlap = larger(
                    d.max_intergroup_overlap, cabs(cross));
        }
    if (!isfinite(d.max_s_orthogonality) ||
        !isfinite(d.max_intergroup_overlap)) {
        status = OMX_E_NONFINITE;
        goto done;
    }
    if (d.max_s_orthogonality > v->gauge_tol ||
        d.max_intergroup_overlap > v->gauge_tol) {
        status = OMX_E_RANGE;
        goto done;
    }
    for (g = 0; g < v->n_group; ++g)
        for (j = v->group_offsets0[g]; j < v->group_offsets0[g + 1]; ++j)
            for (l = v->group_offsets0[g]; l < v->group_offsets0[g + 1]; ++l) {
                Z udagu = 0.0;
                for (k = v->group_offsets0[g];
                     k < v->group_offsets0[g + 1]; ++k)
                    udagu += conj(overlap[k * v->n_band + j]) *
                             overlap[k * v->n_band + l];
                if (!isfinite(creal(udagu)) || !isfinite(cimag(udagu))) {
                    status = OMX_E_NONFINITE;
                    goto done;
                }
                d.max_group_unitarity_error = larger(
                    d.max_group_unitarity_error,
                    cabs(udagu - (j == l ? 1.0 : 0.0)));
            }
    if (!isfinite(d.max_group_unitarity_error)) {
        status = OMX_E_NONFINITE;
        goto done;
    }
    if (d.max_group_unitarity_error > v->gauge_tol) {
        status = OMX_E_RANGE;
        goto done;
    }
    for (j = 0; j < v->n_cwf; ++j)
        for (l = 0; l < v->n_cwf; ++l) {
            Z norm = 0.0;
            for (i = 0; i < v->n_window; ++i)
                norm += conj(value(v->t_source[i * v->n_cwf + j])) *
                        value(v->t_source[i * v->n_cwf + l]);
            if (!isfinite(creal(norm)) || !isfinite(cimag(norm))) {
                status = OMX_E_NONFINITE;
                goto done;
            }
            if (cabs(norm - (j == l ? 1.0 : 0.0)) > v->gauge_tol) {
                status = OMX_E_RANGE;
                goto done;
            }
        }
    for (i = 0; i < v->n_window; ++i) {
        size_t band_i = v->window_source_band_ids0[i];
        g = band_group[band_i];
        for (j = 0; j < v->n_cwf; ++j) {
            Z z = 0.0;
            for (k = v->group_offsets0[g];
                 k < v->group_offsets0[g + 1]; ++k)
                z += overlap[band_i * v->n_band + k] *
                     value(v->t_source[window_pos[k] * v->n_cwf + j]);
            if (!isfinite(creal(z)) || !isfinite(cimag(z))) {
                status = OMX_E_NONFINITE;
                goto done;
            }
            aligned[i * v->n_cwf + j] = z;
        }
    }
    for (i = 0; i < nn; ++i)
        v->block_unitary[i] = pair(overlap[i]);
    for (i = 0; i < wn; ++i) v->t_aligned[i] = pair(aligned[i]);
    *out = d;

done:
    free(src_metric);
    free(sol_metric);
    free(overlap);
    free(aligned);
    free(band_group);
    free(window_pos);
    return status;
}
