/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_FULLK_H
#define OMX_P1G23_FRESH_FULLK_H
#include "omx_p1g23_fresh_geometry.h"
#include "omx_p1g23_fullk_g.h"
#include "omx_p1g3_spglib_cwf.h"

/* Geometry/G owner for the CLI. Physical U is deliberately absent until
 * independent same-run CWF evidence is supplied. */
typedef struct {
    OMXCrystal crystal;
    double (*atom_frac)[3];
    size_t *atom_species;
    OMXSpglibResult spatial;
    OMXP1G23FreshGeometry geometry;
    OMXP1G23GBundle g;
    double complex *u;
    const double complex **u_by_k;
    double (*centers_bohr)[3];
    int require_center_stabilizer; /* Internal candidate, not yet accepted. */
    OMXSpglibResult crystal_spatial; /* Diagnostic geometry only in identity/TR mode. */
    int identity_plus_time_reversal;
    int covariant; /* Explicit ordinary symmetry-constrained working H/S. */
    const OMXInputSCFOUT *covariant_raw;
    int require_general_berry; /* Explicit v3 independently reviewed receipt. */
} OMXP1G23FreshFullK;

OMXStatus omx_p1g23_fresh_fullk_prepare(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    const OMXInputCWF *cwf,const OMXP1G23Native12SourceSelection *selection,
    const double (*native_k)[3],size_t native_capacity,
    const char *spglib_so,double symprec_bohr,int tr,double cutoff_ry,
    size_t max_operations,size_t max_g_per_k,
    OMXP1G23FreshFullK *out);

/* Build a separate identity-only result without changing discovered symmetry. */
OMXStatus omx_p1g23_identity_spatial(const OMXSpglibResult *discovered,
                                    OMXSpglibResult *out);
OMXStatus omx_p1g23_fresh_fullk_prepare_policy(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    const OMXInputCWF *cwf,const OMXP1G23Native12SourceSelection *selection,
    const double (*native_k)[3],size_t native_capacity,
    const char *spglib_so,double symprec_bohr,int tr,double cutoff_ry,
    size_t max_operations,size_t max_g_per_k,
    const char *symmetry_source,const OMXSpglibResult *selected_spatial,
    OMXP1G23FreshFullK *out);

/* All evidence is from the same independently authenticated producer.
 * Arrays are in the respective source and RESPACK full-k orders.
 * These are memory views, NOT new manifest fields or a file ABI.
 * The physical CWF representation is derived independently of the guide
 * representation; no old U or PW data is read. */
typedef struct {
    const OMXBasis *basis;
    const OMXInputSCFOUT *scf;
    const double complex *guides; /* [nAO,nCWF], ordinary AO mode */
    const double complex *const *source_cwf,*const *target_cwf;
    const double complex *const *source_metric,*const *target_metric;
    size_t n_irr,n_full,guide_capacity,cwf_capacity,metric_capacity;
    const double (*centers_bohr)[3];
    size_t centers_capacity;
    double tolerance;
    /* Optional sequential derived target provider. Returned pointers remain
     * valid through the current k comparison only; no full-k payload cache. */
    OMXStatus (*target_provider)(size_t full_index,const double complex **metric,
                                 const double complex **phi,void *context);
    void *target_context;
} OMXP1G23FreshFullKEvidence;

OMXStatus omx_p1g23_fresh_fullk_bind_physics(
    OMXP1G23FreshFullK *owner,const OMXP1G23FreshFullKEvidence *evidence);
/* Sparse rank-owned full-k U. Only entries whose source irr is in
 * [begin,end) are computed; all other entries are zero. This is not a
 * fully bound full-k owner. The caller must merge unique ownership before
 * passing U to the Writer. No KS matrices are exchanged. */
OMXStatus omx_p1g23_fresh_fullk_check_owned(
    OMXP1G23FreshFullK *owner,const OMXP1G23FreshFullKEvidence *evidence,
    size_t begin,size_t end,double complex *u,size_t u_capacity);
OMXStatus omx_p1g23_fresh_fullk_check_owned_benchmark(
    OMXP1G23FreshFullK *o,const OMXP1G23FreshFullKEvidence *e,
    size_t begin,size_t end,double complex *u,size_t capacity);
void omx_p1g23_fresh_fullk_free(OMXP1G23FreshFullK *out);
#endif
