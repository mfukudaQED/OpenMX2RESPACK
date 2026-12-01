/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_RUN_MANIFEST_H
#define OMX_P1G23_FRESH_RUN_MANIFEST_H

#include "omx_types.h"
#include "omx_p1g23_ks_dispatch.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_p1g3_spglib.h"
#include <complex.h>
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Owned file names; development uses pinned lowercase SHA-256.
 * Production reuses the fixed-width field for a run-local session reference,
 * not a content digest or a persistent identity. No PW shard input. */
typedef struct {
    char *path;
    char sha256[65];
} OMXP1G23FreshFileRef;

typedef struct {
    size_t native_k_index0;
    OMXP1G23FreshFileRef meta;
    OMXP1G23FreshFileRef evec;
    OMXP1G23FreshFileRef eigen_ha;
} OMXP1G23FreshKFileSet;

/*
 * TSV v1: a single same-run reference manifest, not a copy of KS/PW/U.
 * Rows are in RESPACK irreducible-k order. n_native comes from the producer
 * .out and MUST be independently compared by the consuming CLI.
 * The manifest is a source integrity index, NOT a proof of KS/CWF gauge.
 */
typedef struct {
    int lapack_direct; /* v2: generated KS, no per-k file references. */
    OMXP1G23FreshFileRef converter;
    OMXP1G23FreshFileRef input, scfout, elf, source_out;
    OMXP1G23FreshFileRef ks_source, run_provenance;
    OMXP1G23FreshFileRef reviewed_manifest; /* Runtime trust anchor; not a TSV row. */
    OMXP1G23FreshFileRef cwf_amn, cwf_eig, cwf_win, cwf_meta;
    OMXP1G23FreshFileRef spglib, centers;
    OMXP1G23FreshFileRef *pao;
    size_t n_pao;
    OMXP1G23FreshKFileSet *selected;
    size_t n_selected, n_native, gamma_native_index0;
    OMXP1G23FreshKFileSet gamma;
    double symprec_bohr;
    int include_time_reversal;
    /* v3 is separate from the legacy v2 flag. */
    OMXP1G23KSBackend backend;
    OMXP1G23FreshFileRef solver_contract;
    /* Internal production context, never parsed from a reviewed manifest.
     * Run ID binds the existing physical cache/transport API; it is not
     * an external authorization or a claim of independently reviewed data. */
    int production;
    int auto_metadata; /* AO-only, explicit OpenMX export record. */
    char run_id[65];
    OMXP1G23FreshFileRef production_mmn;
    double (*production_berry_centers)[3];
#ifdef OMX_PRODUCTION_BUILD
    OMXSpglibResult covariant_group; /* Owned, selected once before native k planning. */
    double complex *covariant_guides; /* Same normalized AO columns for all stages. */
    int covariant_berry; /* New CWF PW links, never original MMN overlaps. */
#endif
} OMXP1G23FreshRunManifest;

static inline const char *omx_p1g23_run_id(const OMXP1G23FreshRunManifest *m)
{
    return m->production ? m->run_id : m->reviewed_manifest.sha256;
}
OMXStatus omx_p1g23_file_ref_identify(const char *path, OMXP1G23FreshFileRef *out);

/* Legacy aggregate initializers with lapack_direct=1 remain v2. */
static inline OMXP1G23KSBackend omx_p1g23_manifest_backend(
    const OMXP1G23FreshRunManifest *m)
{
    if(m->backend==OMX_P1G23_KS_OPENMX_ELPA2_V3)
        return m->lapack_direct?(OMXP1G23KSBackend)-1:m->backend;
    if(m->backend==OMX_P1G23_KS_ZHEGVD_V2)
        return m->lapack_direct?m->backend:(OMXP1G23KSBackend)-1;
    if(m->backend!=OMX_P1G23_KS_FILE_V1)
        return (OMXP1G23KSBackend)-1;
    return m->lapack_direct?OMX_P1G23_KS_ZHEGVD_V2:OMX_P1G23_KS_FILE_V1;
}
static inline int omx_p1g23_manifest_generated(const OMXP1G23FreshRunManifest *m)
{
    OMXP1G23KSBackend b=omx_p1g23_manifest_backend(m);
    return b==OMX_P1G23_KS_ZHEGVD_V2 || b==OMX_P1G23_KS_OPENMX_ELPA2_V3;
}

OMXStatus omx_p1g23_fresh_run_manifest_read(
    const char *path, OMXP1G23FreshRunManifest *out,
    char *error, size_t error_capacity);
/* Pin the exact independently reviewed manifest before and after parsing.
 * SHA is supplied separately by the reviewer; this does not prove provenance. */
OMXStatus omx_p1g23_fresh_run_manifest_read_reviewed(
    const char *path,const char *reviewed_sha,OMXP1G23FreshRunManifest *out,
    char *error,size_t error_capacity);
OMXStatus omx_p1g23_fresh_file_ref_verify(const OMXP1G23FreshFileRef *ref);
/* Revalidate all referenced bytes; run mode requires a provenance reference.
 * This is integrity, not a physical producer authentication. */
OMXStatus omx_p1g23_fresh_run_manifest_recheck(
    const OMXP1G23FreshRunManifest *value,int require_provenance);
void omx_p1g23_fresh_run_manifest_free(OMXP1G23FreshRunManifest *value);

#ifdef __cplusplus
}
#endif
#endif
