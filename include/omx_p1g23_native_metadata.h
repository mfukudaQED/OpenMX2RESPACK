/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_NATIVE_METADATA_H
#define OMX_P1G23_NATIVE_METADATA_H

#include "omx_input.h"
#include "omx_types.h"

#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Emit the five source-backed scalar RESPACK text metadata files:
 * dat.lattice, dat.sample-k, dat.eigenvalue, dat.bandcalc, dat.wan-center.
 * Source quantities must already be attested to one original KS/CWF run.
 * Per-irreducible-k eigenvalues are [n_irr][n_band] in native source order.
 * The CWF center array is [n_cwf][3], Cartesian Bohr.
 *
 * This is NOT a source of dat.symmetry, k-map, or a complete dat.* set.
 * The caller owns five distinct, NEW and EMPTY private FILE* streams and
 * must discard all of them after any failure. No implicit publication.
 */
typedef struct {
    const OMXInputSCFOUT *scf;
    const OMXKPointSet *kpoints;
    const double *eigen_ha;
    size_t eigen_capacity;
    size_t n_band;
    const double (*centers_bohr)[3];
    size_t centers_capacity;
    size_t n_cwf;
    double pw_cutoff_ry;
    double fermi_ha;
    double total_energy_ha;
    FILE *lattice;
    FILE *sample_k;
    FILE *eigenvalue;
    FILE *bandcalc;
    FILE *wan_center;
    size_t *completed_irr;
} OMXP1G23NativeMetadata;

OMXStatus omx_p1g23_write_native_metadata(
    const OMXP1G23NativeMetadata *request);

#ifdef __cplusplus
}
#endif
#endif
