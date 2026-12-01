/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_TYPES_H
#define OMX_TYPES_H

#include <stddef.h>
#include <stdint.h>
#include "omx_error.h"
#ifdef OMX_PRODUCTION_BUILD
#include <string.h>
/* Run-local references in legacy SHA fields; never content digests. */
static inline int omx_session_ref_valid(const char *s)
{
    return s && strncmp(s,"session:",8)==0 && s[8] && strlen(s)<65;
}
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * All pointers in these model views are borrowed read-only and owned by the
 * caller. Capacities are array element counts, not byte counts. Internal
 * band, atom, and k indices are zero-based. Lattice rows are vectors in Bohr.
 */
typedef struct {
    double direct_bohr[3][3];
    double reciprocal_inv_bohr[3][3];
    size_t n_atom;
    size_t n_species;
    const double (*atom_frac)[3];
    size_t atom_capacity;
    const size_t *atom_species;
    size_t species_capacity;
} OMXCrystal;

typedef struct {
    size_t atom_index;
    size_t species_index;
    int l;
    int m;
    size_t radial_index;
    const char *pao_sha256;
} OMXOrbital;

typedef struct {
    size_t n_atom;
    size_t n_ao;
    const size_t *atom_ao_offsets;
    size_t offset_capacity;
    const OMXOrbital *orbitals;
    size_t orbital_capacity;
} OMXBasis;

typedef struct {
    double fractional[3];
    double weight;
} OMXKPoint;

typedef struct {
    size_t n_irr;
    size_t n_full;
    const OMXKPoint *irreducible;
    size_t irr_capacity;
    const OMXKPoint *full;
    size_t full_capacity;
    const size_t *full_to_irr;
    size_t map_capacity;
} OMXKPointSet;

typedef struct {
    int64_t v[3];
} OMXGIndex;

typedef struct {
    const OMXGIndex *g;
    size_t n_g;
    size_t capacity;
} OMXGList;

typedef struct {
    size_t band_start;
    size_t n_window_band;
} OMXBandWindow;

typedef struct {
    size_t n_ao;
    size_t n_band;
    size_t n_cwf;
    size_t n_irr;
    const OMXBandWindow *windows;
    size_t window_capacity;
    const OMXGList *g_lists;
    size_t glist_capacity;
} OMXKShapeTable;

/* The initial supported domain has one scalar spin channel and no SOC. */
typedef struct {
    unsigned int spin_channels;
    int soc_enabled;
    int spinor_enabled;
} OMXPhysicsMode;

OMXStatus omx_validate_physics(const OMXPhysicsMode *mode);

/* This helper checks byte-size and dimension products before allocation. */
OMXStatus omx_checked_multiply(size_t a, size_t b, size_t *product);

OMXStatus omx_validate_crystal(const OMXCrystal *crystal);
OMXStatus omx_validate_basis(const OMXCrystal *crystal, const OMXBasis *basis);
OMXStatus omx_validate_kpoint_set(const OMXKPointSet *points);
OMXStatus omx_validate_k_shapes(const OMXKShapeTable *shapes);

#ifdef __cplusplus
}
#endif
#endif
