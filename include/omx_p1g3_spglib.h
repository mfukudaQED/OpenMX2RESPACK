/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_SPGLIB_H
#define OMX_P1G3_SPGLIB_H

#include "omx_kmap.h"
#include "omx_openmx_dat.h"
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G3 crystallographic symmetry acquisition, scalar/no-SOC.
 *
 * The library path names a trusted existing spglib shared object whose
 * spg_get_symmetry, spg_get_multiplicity, and version C symbols are exported.
 * A caller pins its SHA-256 as part of the scientific provenance.
 * An unavailable library fails closed; no dat.symmetry fallback is implicit.
 *
 * symprec_bohr is an absolute Cartesian tolerance in Bohr. Original OpenMX
 * cell and atom order are preserved; standardized cells are not substituted.
 * max_operations is caller's fail-closed capacity bound, not a species- or
 * material-dependent assumed space-group size.
 */
typedef struct {
    const OMXCrystal *crystal;         /* source-attested cell/atoms/species */
    const char *spglib_shared_object; /* explicit existing C API library */
    double symprec_bohr;
    size_t max_operations;
} OMXSpglibRequest;

typedef struct {
    OMXKSymmetry *operations;        /* reciprocal rotations, TR=0 */
    int32_t (*direct)[3][3];         /* direct fractional rotations */
    size_t *atom_map;               /* [n_operations][n_atom], source->target */
    size_t n_operations,n_atom;
    int version_major,version_minor,version_micro;
} OMXSpglibResult;

/* Neither the result nor input storage is modified on failure. */
OMXStatus omx_spglib_discover(const OMXSpglibRequest *request,
                              OMXSpglibResult *result);

/*
 * Construct the same generic OMXCrystal from already read OpenMX input
 * and matching SCFOUT. Rechecks lattice and atom positions without
 * changing either source. Caller owns atom_frac and atom_species.
 */
OMXStatus omx_spglib_crystal_from_openmx(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    OMXCrystal *crystal,double (**atom_frac)[3],
    size_t **atom_species);

/*
 * Emit a private RESPACK-compatible dat.symmetry using reciprocal integer
 * rotations and an exact rational representation for every translation.
 * Prevalidate all operations and the common denominator before any write.
 * The caller owns a new empty private FILE*; no published file is opened.
 */
OMXStatus omx_spglib_write_respack_symmetry(
    const OMXSpglibResult *source, FILE *empty_private_output,
    int max_denominator, double fractional_tolerance);

void omx_spglib_free(OMXSpglibResult *result);

#ifdef __cplusplus
}
#endif
#endif
