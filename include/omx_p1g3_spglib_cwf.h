/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_SPGLIB_CWF_H
#define OMX_P1G3_SPGLIB_CWF_H

#include "omx_p1g3_spglib_kmap.h"
#include "omx_p1g3_ao_symmetry.h"
#include "omx_p1g3_center_mixing.h"
#include "omx_p1g3_guide_rep.h"
#include "omx_p1g3_angular_blocks.h"
#include "omx_p1g3_real_angular.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Resolve a specific authenticated spglib spatial operation for one full-k
 * target. The stored map determines spatial rotation, TR and BZ shift.
 * The source -> destination site permutation is checked against spglib's
 * atom_map AND independently against real-space positions/species.
 * Pointers are borrowed from symmetry and map, and stay valid only while
 * the callers retain them. Outputs are untouched on failure.
 */
typedef struct {
    const OMXSpglibResult *symmetry;
    const OMXSpglibKMap *mapping;
    const OMXCrystal *crystal;
    size_t full_index;
    double tolerance;
} OMXP1G3SpglibCWFContext;

typedef struct {
    const OMXKSymmetry *operation;
    const int32_t (*direct)[3];
    const size_t *atom_map;
    const OMXKMapEntry *map_entry;
    const double *source_k;
    const double *target_k;
    int antiunitary;
} OMXP1G3SpglibSiteWitness;

OMXStatus omx_p1g3_spglib_cwf_site_witness(
    const OMXP1G3SpglibCWFContext *context,
    OMXP1G3SpglibSiteWitness *witness);

/*
 * Physical OpenMX AO->CWF guide representation. Source-attested OMXBasis
 * orbitals must use native PAO order, radial indices and PAO hashes.
 * Build OpenMX real harmonic D_l, all local AO blocks, site permutation,
 * and exp(-i2pi*k_target.T) exactly ONCE; use target/source S(k) metrics
 * and authentic source/target guide columns to derive a guide-space U.
 * The source CWF-KS gauge is NOT inferred from guide geometry alone.
 * Outputs AO action and guide U remain unchanged together on failure.
 */
typedef struct {
    OMXP1G3SpglibCWFContext context;
    const OMXBasis *basis;
    const OMXInputSCFOUT *scf;
    size_t n_cwf;
    const double complex *guide_source; /* [nAO,nCWF] */
    const double complex *guide_target; /* [nAO,nCWF] */
    const double complex *metric_source; /* [nAO,nAO] */
    const double complex *metric_target; /* [nAO,nAO] */
    double complex *ao_action; /* [nAO,nAO] */
    size_t ao_action_capacity;
    double complex *guide_u; /* [nCWF,nCWF] */
    size_t guide_u_capacity;
} OMXP1G3SpglibGuideRequest;

OMXStatus omx_p1g3_spglib_derive_guide_u(
    const OMXP1G3SpglibGuideRequest *request);
OMXStatus omx_p1g3_spglib_derive_guide_u_observed(
    const OMXP1G3SpglibGuideRequest *request,
    OMXP1G3GuideFailureObserver observer,void *context);

/*
 * Alternative center-based path for an INDEPENDENTLY authenticated
 * orbital_unitary (including any TR action). This deliberately does NOT
 * use AO-action/guide U: doing both would double count center translations.
 * Corresponding src/target CWF centers must originate from producer data.
 */
typedef struct {
    OMXP1G3SpglibCWFContext context;
    size_t n_cwf;
    const double (*source_centers)[3];
    const double (*target_centers)[3];
    const double complex *orbital_unitary; /* [nCWF,nCWF] */
    double complex *center_u; /* [nCWF,nCWF] */
    size_t center_u_capacity;
} OMXP1G3SpglibCenterRequest;

OMXStatus omx_p1g3_spglib_derive_center_u(
    const OMXP1G3SpglibCenterRequest *request);

/* Compare the independent center/orbital witness against an already
 * authenticated physical U in the same gauge. No extra phase is applied
 * to physical_u. Diagnostic adapter only; neither a center receipt nor
 * this comparison alone authorizes publication. Output max is set only
 * on success; the request's center_u buffer is not modified. */
OMXStatus omx_p1g3_spglib_compare_center_u(
    const OMXP1G3SpglibCenterRequest *request,
    const double complex *physical_u,size_t physical_capacity,
    double *max_difference);

/*
 * New P1-G3 genuine original-solved CWF gauge and saved full-k U
 * numerical comparison. No fitting to the target CWF is performed.
 * The caller pins original OpenMX KS, weighted PM, polar CWF, symmetry
 * witness, and saved U independently before invoking this function.
 *
 * Check source/target metric normalization and both
 * A K(phi_source) U_new = phi_target
 * A K(phi_source) U_saved = phi_target
 * as well as U_new == U_saved in the SAME source/target/witness gauge.
 * K conjugates only the scalar source coefficients for time reversal.
 *
 * Output diagnostics remain unchanged on any failure. A failed comparison
 * never changes stored U or authentic source wavefunctions.
 */
typedef struct {
    size_t n_ao,n_cwf;
    const double complex *source_cwf;
    const double complex *target_cwf;
    const double complex *metric_source;
    const double complex *metric_target;
    const double complex *ao_action;
    const double complex *guide_u;
    const double complex *stored_u;
    int antiunitary;
    double tolerance;
} OMXP1G3SpglibCWFCompareRequest;

typedef struct {
    double source_gram_error;
    double target_gram_error;
    double max_u_difference;
    double max_guide_cwf_residual;
    double max_saved_cwf_residual;
} OMXP1G3SpglibCWFCompareDiagnostics;

OMXStatus omx_p1g3_compare_physical_benchmark(
    const OMXP1G3SpglibCWFCompareRequest *r,
    OMXP1G3SpglibCWFCompareDiagnostics *diagnostics);

OMXStatus omx_p1g3_spglib_compare_genuine_cwf_u(
    const OMXP1G3SpglibCWFCompareRequest *request,
    OMXP1G3SpglibCWFCompareDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
