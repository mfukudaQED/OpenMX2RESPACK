/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_COVARIANT_H
#define OMX_COVARIANT_H

#include "omx_input.h"
#include "omx_openmx_dat.h"
#include "omx_p1g3_spglib.h"
#include <complex.h>

/* Owned work arrays, borrowing the unmodified source geometry and block layout.
 * Release only with omx_covariant_free(), never omx_scfout_free(). */
typedef struct {
    OMXInputSCFOUT scf;
    double max_delta_h, max_delta_s;
} OMXCovariantHS;

/* The supplied spatial group must be the same closed group used by the
 * representative mesh and writer. Missing transformed blocks are errors. */
OMXStatus omx_covariant_average(const OMXInputSCFOUT *raw,
    const OMXCrystal *crystal, const OMXBasis *basis,
    const OMXSpglibResult *group, double tolerance, OMXCovariantHS *out);
OMXStatus omx_covariant_filter(OMXSpglibResult *group, const size_t dims[3], double tolerance);
void omx_covariant_free(OMXCovariantHS *work);

/* Resolve only symmetry-connected numerical multiplets, bounded by the
 * projected eigensolver residual; C and E are modified together. */
OMXStatus omx_covariant_multiplets(const OMXInputSCFOUT *,const OMXCrystal *,
    const OMXBasis *,const OMXSpglibResult *,const double k[3],
    const OMXInputComplex *h,const OMXInputComplex *s,OMXInputComplex *c,
    double *energy,size_t max_bytes);
OMXStatus omx_covariant_projector(size_t n,size_t nc,const double *energy,
    OMXBandWindow win,const double *weights,OMXInputComplex *c,
    OMXInputComplex *q,OMXInputComplex *amn,size_t max_bytes);

OMXStatus omx_covariant_copy_group(const OMXSpglibResult *source,OMXSpglibResult *out);
OMXStatus omx_covariant_filter_guides(OMXSpglibResult *,const OMXInputSCFOUT *,
    const OMXCrystal *,const OMXBasis *,const double complex *guide,
    size_t n_cwf,double tolerance,size_t max_bytes);

/* Select a closed subgroup preserving the actual SCF grid and electronic state. */
OMXStatus omx_covariant_filter_electronic(OMXSpglibResult *,
    const OMXInputSCFOUT *,const OMXCrystal *,const OMXBasis *,
    const OMXInputCWF *,const size_t grid[3],double tolerance,size_t budget,int report);

OMXStatus omx_covariant_read_guides(const char *,const OMXCrystal *,const OMXBasis *,
    size_t n_cwf,double complex *guide,size_t capacity);
OMXStatus omx_covariant_origin_group(OMXSpglibResult *,double tolerance);
OMXStatus omx_covariant_check_centers(const OMXInputSCFOUT *,const OMXCrystal *,
    const OMXBasis *,const OMXSpglibResult *,const double complex *guides,
    size_t n_cwf,const size_t mesh[3],const double (*centers)[3],double tolerance,size_t budget);
#endif
