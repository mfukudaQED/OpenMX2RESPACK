/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_bloch.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

static double mag(OMXInputComplex x) { return hypot(x.real, x.imag); }

static int finite_complex(OMXInputComplex x)
{
    return isfinite(x.real) && isfinite(x.imag);
}

static double maxval(double a, double b) { return a > b ? a : b; }

OMXStatus omx_bloch_build(const OMXBlochBuild *v,
                          OMXBlochDiagnostics *diagnostics)
{
    const OMXInputSCFOUT *m;
    size_t n2, ib, ib2, i, j, atom_a, atom_b, oa, ob;
    OMXBlochDiagnostics d = {0};
    double kred[3];

    if (!v || !diagnostics || !v->scf || !v->h_k || !v->s_k)
        return OMX_E_NULL;
    m = v->scf;
    if (m->version != 3 || m->spin != 0)
        return OMX_E_UNSUPPORTED;
    if (m->n_ao == 0 || m->n_atom == 0 || m->n_block == 0 ||
        m->n_coeff == 0 || !m->ao_offsets || !m->ao_per_atom ||
        !m->translations || !m->blocks || !m->h || !m->s)
        return OMX_E_RANGE;
    if (omx_checked_multiply(m->n_ao, m->n_ao, &n2) != OMX_OK ||
        n2 > SIZE_MAX / sizeof(OMXInputComplex))
        return OMX_E_OVERFLOW;
    if (v->h_capacity < n2 || v->s_capacity < n2)
        return OMX_E_CAPACITY;
    for (i = 0; i < 3; ++i) {
        if (!isfinite(v->k_frac[i])) return OMX_E_NONFINITE;
        kred[i] = remainder(v->k_frac[i], 1.0);
    }
    if (m->ao_offsets[0] != 0 ||
        m->ao_offsets[m->n_atom] != m->n_ao) return OMX_E_RANGE;
    for (i = 0; i < m->n_atom; ++i)
        if (m->ao_offsets[i + 1] <= m->ao_offsets[i] ||
            m->ao_per_atom[i] != m->ao_offsets[i + 1] - m->ao_offsets[i])
            return OMX_E_RANGE;

    /* Preflight the complete untrusted view before touching output. */
    for (ib = 0; ib < m->n_block; ++ib) {
        const OMXInputHSBlock *b = &m->blocks[ib];
        size_t count;
        if (b->atom >= m->n_atom || b->neighbor >= m->n_atom ||
            b->translation > m->n_cell ||
            b->rows != m->ao_per_atom[b->atom] ||
            b->cols != m->ao_per_atom[b->neighbor])
            return OMX_E_RANGE;
        if (omx_checked_multiply(b->rows, b->cols, &count) != OMX_OK)
            return OMX_E_OVERFLOW;
        if (b->offset > m->n_coeff || count > m->n_coeff - b->offset)
            return OMX_E_RANGE;
        for (ib2 = 0; ib2 < count; ++ib2)
            if (!isfinite(m->h[b->offset + ib2]) ||
                !isfinite(m->s[b->offset + ib2]))
                return OMX_E_NONFINITE;
    }
    for (i = 0; i < n2; ++i) {
        v->h_k[i] = (OMXInputComplex){0.0, 0.0};
        v->s_k[i] = (OMXInputComplex){0.0, 0.0};
    }
    for (ib = 0; ib < m->n_block; ++ib) {
        const OMXInputHSBlock *b = &m->blocks[ib];
        const int32_t *translation = m->translations[b->translation];
        double kdotr = 0.0, angle, co, si;
        for (i = 0; i < 3; ++i)
            kdotr += kred[i] * (double)translation[i];
        angle = 2.0 * acos(-1.0) * remainder(kdotr, 1.0);
        co = cos(angle);
        si = sin(angle);
        if (!isfinite(co) || !isfinite(si)) return OMX_E_NONFINITE;
        atom_a = b->atom;
        atom_b = b->neighbor;
        oa = m->ao_offsets[atom_a];
        ob = m->ao_offsets[atom_b];
        for (i = 0; i < b->rows; ++i)
            for (j = 0; j < b->cols; ++j) {
                size_t dst = (oa + i) * m->n_ao + ob + j;
                size_t src = b->offset + i * b->cols + j;
                v->h_k[dst].real += m->h[src] * co;
                v->h_k[dst].imag += m->h[src] * si;
                v->s_k[dst].real += m->s[src] * co;
                v->s_k[dst].imag += m->s[src] * si;
                if (!finite_complex(v->h_k[dst]) ||
                    !finite_complex(v->s_k[dst]))
                    return OMX_E_NONFINITE;
            }
        ++d.blocks_accumulated;
    }
    for (i = 0; i < m->n_ao; ++i)
        for (j = i; j < m->n_ao; ++j) {
            size_t ij = i * m->n_ao + j, ji = j * m->n_ao + i;
            OMXInputComplex h = v->h_k[ij], hr = v->h_k[ji];
            OMXInputComplex s = v->s_k[ij], sr = v->s_k[ji];
            OMXInputComplex dh = {h.real - hr.real, h.imag + hr.imag};
            OMXInputComplex ds = {s.real - sr.real, s.imag + sr.imag};
            d.max_h_hermiticity = maxval(d.max_h_hermiticity, mag(dh));
            d.max_s_hermiticity = maxval(d.max_s_hermiticity, mag(ds));
        }
    *diagnostics = d;
    return OMX_OK;
}

OMXStatus omx_compare_openmx_cwf_eig(const OMXEIGCompare *v,
                                     OMXEIGDiagnostics *out)
{
    const OMXInputCWF *src;
    size_t total, start, j;
    double worst = 0.0;
    if (!v || !out || !v->source_eig || !v->ks_energies_ha)
        return OMX_E_NULL;
    src = v->source_eig;
    if (!src->eigen_ev || src->n_band == 0 || src->n_k == 0 ||
        v->n_ks == 0 || v->source_k_index >= src->n_k ||
        v->source_band_start > v->n_ks ||
        src->n_band > v->n_ks - v->source_band_start ||
        v->energy_capacity < v->n_ks ||
        !isfinite(v->chemical_potential_ha) ||
        !isfinite(v->absolute_tol_ev) || v->absolute_tol_ev <= 0.0)
        return OMX_E_RANGE;
    if (omx_checked_multiply(src->n_k, src->n_band, &total) != OMX_OK ||
        omx_checked_multiply(v->source_k_index, src->n_band, &start) != OMX_OK)
        return OMX_E_OVERFLOW;
    if (start > total || src->n_band > total - start)
        return OMX_E_RANGE;
    for (j = 0; j < src->n_band; ++j) {
        double expected, error;
        double source_ev = src->eigen_ev[start + j];
        double eigen_ha = v->ks_energies_ha[v->source_band_start + j];
        if (!isfinite(source_ev) || !isfinite(eigen_ha))
            return OMX_E_NONFINITE;
        expected = (eigen_ha - v->chemical_potential_ha) * 27.2113845;
        if (!isfinite(expected)) return OMX_E_NONFINITE;
        error = fabs(expected - source_ev);
        worst = maxval(worst, error);
    }
    out->max_abs_difference_ev = worst;
    out->compared_bands = src->n_band;
    return worst <= v->absolute_tol_ev ? OMX_OK : OMX_E_RANGE;
}
