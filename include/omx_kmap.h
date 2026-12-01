/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_KMAP_H
#define OMX_KMAP_H

#include "omx_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Reciprocal rotation acts on fractional reciprocal column vectors.
 * It must be sourced from the validated real-space crystallographic
 * symmetry (R_recip = inverse(R_direct)^transpose), not guessed from k.
 * Translation is retained for later wavefunction/center phase handling.
 * This API only validates geometrical k/G mapping; it never transforms
 * KS eigenvectors, Wannier functions, or the nonsymmorphic phase.
 */
typedef struct {
    int32_t reciprocal_rotation[3][3];
    double fractional_translation[3];
    int time_reversal;
} OMXKSymmetry;

typedef struct {
    size_t full_index;
    size_t source_irr_index;
    size_t symmetry_index;
    int64_t bz_shift[3];
} OMXKMapEntry;

/*
 * All maps and source/target coordinates are borrowed read-only.
 * Entries must enumerate full native order, have a valid source and op,
 * and satisfy k_full = (TR ? -1 : 1) R k_irr - L.
 * Input point sets must already carry genuine, complete source metadata.
 */
OMXStatus omx_kmap_validate_symmetry(const OMXKSymmetry *op);
OMXStatus omx_kmap_validate_full(const OMXKPointSet *points,
                                const OMXKSymmetry *operations,
                                size_t n_operations,
                                const OMXKMapEntry *entries,
                                size_t entry_capacity, double tolerance);

/* G_full = (TR ? -1 : 1) R G_irr + L; output unchanged on failure. */
OMXStatus omx_kmap_transform_g(const OMXKSymmetry *op,
                              const int64_t bz_shift[3],
                              const OMXGIndex *source,
                              OMXGIndex *target);

/*
 * Build source-G -> target-native-G permutation without assuming G order.
 * The target list may be the canonical make_KG0 order supplied by the
 * native producer. Permutation output remains unchanged on any failure.
 * O(nG log nG) memory/time; caller owns all buffers.
 */
OMXStatus omx_kmap_build_g_permutation(const OMXKSymmetry *op,
                                       const int64_t bz_shift[3],
                                       const OMXGList *source,
                                       const OMXGList *target,
                                       size_t *source_to_target,
                                       size_t mapping_capacity);

/*
 * Validate a crystallographic direct fractional rotation and translation:
 * R_direct^transpose R_recip = identity, R_direct^transpose metric
 * R_direct = metric, and atom/species positions map bijectively modulo
 * lattice translations. Translation/center phases are NOT computed here.
 */
OMXStatus omx_kmap_validate_crystal_operation(const OMXCrystal *crystal,
                                              const OMXKSymmetry *op,
                                              const int32_t direct[3][3],
                                              double tolerance);

/*
 * Build explicit full-native-k -> source-native-k mapping for a producer
 * whose only k reduction is time reversal. Operations 0 and 1 are identity
 * and TR respectively; bz_shift follows k_full = sign*k_source - L.
 *
 * Source and full coordinates are borrowed and must come from independently
 * authenticated producer files. Caller supplies printed-source tolerance.
 * Fails closed for missing or ambiguous mappings and leaves the caller's
 * output unchanged. This is not a general space-group k-star builder.
 */
OMXStatus omx_kmap_build_tr_only(const OMXKPoint *source, size_t n_source,
                                const OMXKPoint *full, size_t n_full,
                                double tolerance, OMXKMapEntry *entries,
                                size_t entry_capacity);

#ifdef __cplusplus
}
#endif
#endif
