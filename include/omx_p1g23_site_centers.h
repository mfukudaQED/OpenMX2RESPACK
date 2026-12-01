/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_SITE_CENTERS_H
#define OMX_P1G23_SITE_CENTERS_H
#include "omx_p1g23_fresh_run_manifest.h"
#include "omx_p1g3_spglib.h"

/* Limited guide-site center contract, not a general Wannier expectation
 * value calculator. Independently authenticated applicability is required.
 * The file must pin the same source input/SCFOUT/KS mapping, column order,
 * Cartesian Bohr units and actual guide sites. Reject non-site guides,
 * sites without inversion, mixed parity and nonclosed site populations.
 * Output remains unchanged on failure. */
OMXStatus omx_p1g23_read_site_centers(
    const OMXP1G23FreshRunManifest *manifest,const OMXInputSCFOUT *scf,
    const OMXBasis *basis,const OMXSpglibResult *spatial,
    const OMXInputComplex *guides,size_t guide_capacity,size_t n_cwf,
    double (*centers_bohr)[3],size_t center_capacity);
/* Internal candidate only: a non-inversion site needs the full-k
 * stabilizer proof before a native file can be published. */
OMXStatus omx_p1g23_read_site_centers_candidate(
    const OMXP1G23FreshRunManifest *manifest,const OMXInputSCFOUT *scf,
    const OMXBasis *basis,const OMXSpglibResult *spatial,
    const OMXInputComplex *guides,size_t guide_capacity,size_t n_cwf,
    double (*centers_bohr)[3],size_t center_capacity,int *needs_proof);
/* Independently reviewed finite-mesh Berry centers from the same source.
 * A reviewed manifest binds the center receipt; the job preflight must
 * also authenticate the original MMN and independent review evidence.
 * No guide-site fallback or crystallographic stabilizer is used. */
OMXStatus omx_p1g23_read_berry_centers(
    const OMXP1G23FreshRunManifest *manifest,const OMXInputCWF *cwf,
    double (*centers_bohr)[3],size_t center_capacity);
/* Explicit receipt selection; no fallback after a malformed receipt. */
OMXStatus omx_p1g23_center_receipt_version(const OMXP1G23FreshRunManifest *m,int *version);
OMXStatus omx_p1g23_read_spatial_berry_centers(
    const OMXP1G23FreshRunManifest *m,const OMXInputCWF *cwf,
    double (*out)[3],size_t capacity);
#endif
