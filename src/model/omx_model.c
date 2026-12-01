/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_types.h"

#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

OMXStatus omx_checked_multiply(size_t a, size_t b, size_t *product)
{
    if (product == NULL) {
        return OMX_E_NULL;
    }
    if (b != 0 && a > SIZE_MAX / b) {
        return OMX_E_OVERFLOW;
    }
    *product = a * b;
    return OMX_OK;
}

const char *omx_status_string(OMXStatus status)
{
    switch (status) {
    case OMX_OK: return "ok";
    case OMX_E_NULL: return "null required pointer";
    case OMX_E_CAPACITY: return "array capacity smaller than logical length";
    case OMX_E_OVERFLOW: return "size_t product or sum overflow";
    case OMX_E_RANGE: return "invalid dimension or index";
    case OMX_E_NONFINITE: return "nonfinite metadata";
    case OMX_E_GEOMETRY: return "singular or incompatible lattice";
    case OMX_E_WEIGHT: return "invalid k-point weights";
    case OMX_E_DUPLICATE: return "duplicate k point or G index";
    case OMX_E_UNSUPPORTED: return "unsupported physics mode";
    case OMX_E_MEMORY: return "insufficient memory for validation";
    }
    return "unknown status";
}

OMXStatus omx_validate_physics(const OMXPhysicsMode *mode)
{
    if (mode == NULL) {
        return OMX_E_NULL;
    }
    if (mode->spin_channels == 0) {
        return OMX_E_RANGE;
    }
    if (mode->spin_channels != 1 || mode->soc_enabled != 0 ||
        mode->spinor_enabled != 0) {
        return OMX_E_UNSUPPORTED;
    }
    return OMX_OK;
}

OMXStatus omx_validate_crystal(const OMXCrystal *c)
{
    size_t i, j, k;
    double det;
    const double twopi = 2.0 * acos(-1.0);

    if (c == NULL) {
        return OMX_E_NULL;
    }
    if (c->n_atom == 0 || c->n_species == 0) {
        return OMX_E_RANGE;
    }
    if (c->atom_frac == NULL || c->atom_species == NULL) {
        return OMX_E_NULL;
    }
    if (c->atom_capacity < c->n_atom || c->species_capacity < c->n_atom) {
        return OMX_E_CAPACITY;
    }
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            if (!isfinite(c->direct_bohr[i][j]) ||
                !isfinite(c->reciprocal_inv_bohr[i][j])) {
                return OMX_E_NONFINITE;
            }
        }
    }
    det = c->direct_bohr[0][0] *
          (c->direct_bohr[1][1] * c->direct_bohr[2][2] -
           c->direct_bohr[1][2] * c->direct_bohr[2][1])
        - c->direct_bohr[0][1] *
          (c->direct_bohr[1][0] * c->direct_bohr[2][2] -
           c->direct_bohr[1][2] * c->direct_bohr[2][0])
        + c->direct_bohr[0][2] *
          (c->direct_bohr[1][0] * c->direct_bohr[2][1] -
           c->direct_bohr[1][1] * c->direct_bohr[2][0]);
    if (!isfinite(det) || det == 0.0) {
        return OMX_E_GEOMETRY;
    }
    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            double dot = 0.0;
            double expected = i == j ? twopi : 0.0;
            for (k = 0; k < 3; ++k) {
                dot += c->direct_bohr[i][k] *
                       c->reciprocal_inv_bohr[j][k];
            }
            if (!isfinite(dot) ||
                fabs(dot - expected) > 1.0e-9 * (1.0 + fabs(expected))) {
                return OMX_E_GEOMETRY;
            }
        }
    }
    for (i = 0; i < c->n_atom; ++i) {
        if (c->atom_species[i] >= c->n_species) {
            return OMX_E_RANGE;
        }
        for (j = 0; j < 3; ++j) {
            if (!isfinite(c->atom_frac[i][j])) {
                return OMX_E_NONFINITE;
            }
        }
    }
    return OMX_OK;
}

static int valid_sha256(const char *s)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    size_t i;
    if (s == NULL) {
        return 0;
    }
    for (i = 0; i < 64; ++i) {
        unsigned char ch = (unsigned char)s[i];
        if (ch == 0 || !isxdigit(ch)) {
            return 0;
        }
    }
    return s[64] == '\0';
#endif
}

OMXStatus omx_validate_basis(const OMXCrystal *c, const OMXBasis *b)
{
    size_t i;
    OMXStatus st = omx_validate_crystal(c);
    if (st != OMX_OK) {
        return st;
    }
    if (b == NULL) {
        return OMX_E_NULL;
    }
    if (b->n_atom != c->n_atom || b->n_ao == 0 ||
        b->n_atom == SIZE_MAX) {
        return OMX_E_RANGE;
    }
    if (b->atom_ao_offsets == NULL || b->orbitals == NULL) {
        return OMX_E_NULL;
    }
    if (b->offset_capacity < b->n_atom + 1 ||
        b->orbital_capacity < b->n_ao) {
        return OMX_E_CAPACITY;
    }
    if (b->atom_ao_offsets[0] != 0 ||
        b->atom_ao_offsets[b->n_atom] != b->n_ao) {
        return OMX_E_RANGE;
    }
    for (i = 0; i < b->n_atom; ++i) {
        if (b->atom_ao_offsets[i] >= b->atom_ao_offsets[i + 1] ||
            b->atom_ao_offsets[i + 1] > b->n_ao) {
            return OMX_E_RANGE;
        }
    }
    for (i = 0; i < b->n_ao; ++i) {
        const OMXOrbital *o = &b->orbitals[i];
        if (o->atom_index >= b->n_atom ||
            o->species_index != c->atom_species[o->atom_index] ||
            o->l < 0 || o->m < -o->l || o->m > o->l ||
            i < b->atom_ao_offsets[o->atom_index] ||
            i >= b->atom_ao_offsets[o->atom_index + 1]) {
            return OMX_E_RANGE;
        }
        if (!valid_sha256(o->pao_sha256)) {
            return OMX_E_RANGE;
        }
    }
    return OMX_OK;
}

static OMXStatus validate_point_list(const OMXKPoint *p, size_t n,
                                     size_t capacity)
{
    size_t i, j, axis;
    long double weight_sum = 0.0L;
    if (n == 0) {
        return OMX_E_RANGE;
    }
    if (p == NULL) {
        return OMX_E_NULL;
    }
    if (capacity < n) {
        return OMX_E_CAPACITY;
    }
    for (i = 0; i < n; ++i) {
        if (!isfinite(p[i].weight)) {
            return OMX_E_NONFINITE;
        }
        if (p[i].weight < 0.0 || p[i].weight > 1.0) {
            return OMX_E_WEIGHT;
        }
        weight_sum += (long double)p[i].weight;
        for (axis = 0; axis < 3; ++axis) {
            if (!isfinite(p[i].fractional[axis])) {
                return OMX_E_NONFINITE;
            }
            if (fabs(p[i].fractional[axis]) > 1.0) {
                return OMX_E_RANGE;
            }
        }
    }
    if (fabsl(weight_sum - 1.0L) > 1.0e-9L) {
        return OMX_E_WEIGHT;
    }
    /* Quadratic reference implementation: optimize at P1-G1 scalability gate. */
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            int same = 1;
            for (axis = 0; axis < 3; ++axis) {
                double diff = p[i].fractional[axis] - p[j].fractional[axis];
                if (fabs(diff - nearbyint(diff)) > 1.0e-10) {
                    same = 0;
                    break;
                }
            }
            if (same) {
                return OMX_E_DUPLICATE;
            }
        }
    }
    return OMX_OK;
}

OMXStatus omx_validate_kpoint_set(const OMXKPointSet *points)
{
    size_t i;
    OMXStatus st;
    unsigned char *referenced;
    if (points == NULL) {
        return OMX_E_NULL;
    }
    /* Every irreducible representative must occur at least once in a
     * full-mesh reference list.  This checks only the index topology;
     * it does not prove an OpenMX symmetry, TR or gauge operation. */
    if (points->n_irr == 0 || points->n_full < points->n_irr) {
        return OMX_E_RANGE;
    }
    st = validate_point_list(points->irreducible, points->n_irr,
                             points->irr_capacity);
    if (st != OMX_OK) {
        return st;
    }
    st = validate_point_list(points->full, points->n_full,
                             points->full_capacity);
    if (st != OMX_OK) {
        return st;
    }
    if (points->full_to_irr == NULL) {
        return OMX_E_NULL;
    }
    if (points->map_capacity < points->n_full) {
        return OMX_E_CAPACITY;
    }
    referenced = (unsigned char *)calloc(points->n_irr, sizeof(*referenced));
    if (referenced == NULL) {
        return OMX_E_MEMORY;
    }
    for (i = 0; i < points->n_full; ++i) {
        if (points->full_to_irr[i] >= points->n_irr) {
            free(referenced);
            return OMX_E_RANGE;
        }
        referenced[points->full_to_irr[i]] = 1;
    }
    for (i = 0; i < points->n_irr; ++i) {
        if (!referenced[i]) {
            free(referenced);
            return OMX_E_RANGE;
        }
    }
    free(referenced);
    return OMX_OK;
}

static int compare_g(const void *a, const void *b)
{
    const OMXGIndex *x = (const OMXGIndex *)a;
    const OMXGIndex *y = (const OMXGIndex *)b;
    size_t i;
    for (i = 0; i < 3; ++i) {
        if (x->v[i] < y->v[i]) return -1;
        if (x->v[i] > y->v[i]) return 1;
    }
    return 0;
}

static OMXStatus validate_g_list(const OMXGList *list)
{
    OMXGIndex *copy;
    size_t i, bytes;
    OMXStatus st;
    if (list->n_g == 0) {
        return OMX_E_RANGE;
    }
    if (list->g == NULL) {
        return OMX_E_NULL;
    }
    if (list->capacity < list->n_g) {
        return OMX_E_CAPACITY;
    }
    st = omx_checked_multiply(list->n_g, sizeof(*copy), &bytes);
    if (st != OMX_OK) {
        return st;
    }
    copy = (OMXGIndex *)malloc(bytes);
    if (copy == NULL) {
        return OMX_E_MEMORY;
    }
    memcpy(copy, list->g, bytes);
    qsort(copy, list->n_g, sizeof(*copy), compare_g);
    for (i = 1; i < list->n_g; ++i) {
        if (compare_g(&copy[i - 1], &copy[i]) == 0) {
            free(copy);
            return OMX_E_DUPLICATE;
        }
    }
    free(copy);
    return OMX_OK;
}

OMXStatus omx_validate_k_shapes(const OMXKShapeTable *s)
{
    size_t i, count;
    OMXStatus st;
    if (s == NULL) {
        return OMX_E_NULL;
    }
    if (s->n_irr == 0 || s->n_ao == 0 || s->n_band == 0 ||
        s->n_cwf == 0 || s->n_cwf > s->n_band) {
        return OMX_E_RANGE;
    }
    if (s->windows == NULL || s->g_lists == NULL) {
        return OMX_E_NULL;
    }
    if (s->window_capacity < s->n_irr ||
        s->glist_capacity < s->n_irr) {
        return OMX_E_CAPACITY;
    }
    st = omx_checked_multiply(s->n_ao, s->n_band, &count);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(count, sizeof(double) * 2, &count);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(s->n_band, s->n_cwf, &count);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(count, sizeof(double) * 2, &count);
    if (st != OMX_OK) return st;
    for (i = 0; i < s->n_irr; ++i) {
        const OMXBandWindow *w = &s->windows[i];
        if (w->band_start >= s->n_band ||
            w->n_window_band < s->n_cwf ||
            w->n_window_band > s->n_band - w->band_start) {
            return OMX_E_RANGE;
        }
        st = validate_g_list(&s->g_lists[i]);
        if (st != OMX_OK) {
            return st;
        }
        st = omx_checked_multiply(s->g_lists[i].n_g, s->n_ao, &count);
        if (st != OMX_OK) return st;
        st = omx_checked_multiply(count, sizeof(double) * 2, &count);
        if (st != OMX_OK) return st;
    }
    return OMX_OK;
}
