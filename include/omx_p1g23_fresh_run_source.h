/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_RUN_SOURCE_H
#define OMX_P1G23_FRESH_RUN_SOURCE_H

#include "omx_p1g23_fresh_run_manifest.h"
#include "omx_config.h"
#include "omx_p1g23_native12_manifest_handoff.h"
#include "omx_p1g2_native_k_meta.h"
#include "omx_openmx_dat.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Select native-k source files of a NEW run without any preexisting PW
 * coefficient shard.  The source.out has five-decimal k values; high
 * precision selected k and Gamma coordinates come from pinned meta.tsv.
 * The unselected entries are NEVER allowed as physical native source views.
 * This is still source/shape preflight, not a KS gauge/physics Gate.
 */
typedef struct {
    OMXP1G23Native12SourceSelection selection;
    double (*native_k_frac)[3];
    size_t gamma_native_index0;
    double *gamma_energy_ha;
    OMXInputComplex *gamma_c; /* v2: cached full Gamma KS. */
    size_t n_band;
    OMXP1G23GammaCache gamma_cache;
} OMXP1G23FreshRunSelection;

OMXStatus omx_p1g23_fresh_run_source_bind(
    const OMXP1G23FreshRunManifest *manifest,
    const OMXConfig *config, const OMXInputOpenMX *input,
    const OMXInputCWF *cwf, OMXP1G23FreshRunSelection *out,
    char *error, size_t error_capacity);

OMXStatus omx_p1g23_fresh_run_source_bind_lapack(
    const OMXP1G23FreshRunManifest *manifest,const OMXConfig *config,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *out,
    char *error,size_t error_capacity);

/* Nonroot preflight: allocate, but do not solve Gamma. The MPI caller
 * must transfer the root's accepted Gamma E/C before any physical use. */
OMXStatus omx_p1g23_fresh_run_source_bind_deferred_gamma(
    const OMXP1G23FreshRunManifest *manifest,const OMXConfig *config,
    const OMXInputOpenMX *input,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,OMXP1G23FreshRunSelection *out,char *error,size_t cap);
/* Solve once after collective preflight; verify the received cache on every rank. */
OMXStatus omx_p1g23_fresh_gamma_solve(const OMXP1G23FreshRunManifest *,
    const OMXConfig *,const OMXInputSCFOUT *,OMXP1G23FreshRunSelection *);
OMXStatus omx_p1g23_fresh_gamma_check(const OMXP1G23FreshRunManifest *,
    const OMXP1G23FreshRunSelection *);
OMXStatus omx_p1g23_production_select(OMXP1G23FreshRunManifest *manifest,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    int tr_only,int covariant,char *err,size_t cap);
void omx_p1g23_fresh_run_source_free(OMXP1G23FreshRunSelection *value);

#ifdef __cplusplus
}
#endif
#endif
