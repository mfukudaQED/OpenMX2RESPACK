/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_kmap.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/*
 * Verify a user-supplied source crystallographic operation against a
 * crystal. No operation is inferred, and no Bloch or orbital phase is
 * produced. Direct fractional coordinates transform as r' = D r + tau;
 * reciprocal vectors transform as K = inverse(transpose(D)).
 */
OMXStatus omx_kmap_validate_crystal_operation(const OMXCrystal *crystal,
                                              const OMXKSymmetry *op,
                                              const int32_t direct[3][3],
                                              double tolerance)
{
    size_t i, j, k, u, v, atom, match;
    double metric[3][3];
    unsigned char *used;
    OMXStatus st;
    if (crystal == NULL || op == NULL || direct == NULL)
        return OMX_E_NULL;
    if (!isfinite(tolerance) || tolerance <= 0.0 || tolerance > 1.0e-6)
        return OMX_E_RANGE;
    st = omx_validate_crystal(crystal);
    if (st != OMX_OK) return st;
    st = omx_kmap_validate_symmetry(op);
    if (st != OMX_OK) return st;

    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            int64_t dot = 0;
            for (k = 0; k < 3; ++k) {
                if (direct[k][i] < -1000 || direct[k][i] > 1000)
                    return OMX_E_OVERFLOW;
                dot += (int64_t)direct[k][i] *
                       op->reciprocal_rotation[k][j];
            }
            if (dot != (i == j ? 1 : 0)) return OMX_E_GEOMETRY;
        }
    }

    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (k = 0; k < 3; ++k)
                dot += crystal->direct_bohr[i][k] *
                       crystal->direct_bohr[j][k];
            metric[i][j] = dot;
        }

    for (i = 0; i < 3; ++i) {
        for (j = 0; j < 3; ++j) {
            long double rotated = 0.0L;
            for (u = 0; u < 3; ++u)
                for (v = 0; v < 3; ++v)
                    rotated += (long double)direct[u][i] * metric[u][v] *
                               (long double)direct[v][j];
            if (fabsl(rotated - (long double)metric[i][j]) >
                tolerance * (1.0L + fabsl((long double)metric[i][j])))
                return OMX_E_GEOMETRY;
        }
    }

    used = (unsigned char *)calloc(crystal->n_atom, 1);
    if (used == NULL) return OMX_E_MEMORY;
    for (atom = 0; atom < crystal->n_atom; ++atom) {
        double rotated[3];
        int found = 0;
        for (i = 0; i < 3; ++i) {
            long double x = op->fractional_translation[i];
            for (j = 0; j < 3; ++j)
                x += (long double)direct[i][j] *
                     crystal->atom_frac[atom][j];
            rotated[i] = (double)x;
        }
        for (match = 0; match < crystal->n_atom; ++match) {
            int equal = 1;
            if (used[match] ||
                crystal->atom_species[atom] != crystal->atom_species[match])
                continue;
            for (i = 0; i < 3; ++i) {
                double delta = rotated[i] - crystal->atom_frac[match][i];
                if (!isfinite(delta) ||
                    fabs(delta - nearbyint(delta)) > tolerance) {
                    equal = 0;
                    break;
                }
            }
            if (equal) {
                used[match] = 1;
                found = 1;
                break;
            }
        }
        if (!found) {
            free(used);
            return OMX_E_GEOMETRY;
        }
    }
    free(used);
    return OMX_OK;
}
