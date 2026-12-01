/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_ACCEPT_PUBLISH_H
#define OMX_P1G23_ACCEPT_PUBLISH_H
#include "omx_p1g23_private12.h"
#include "omx_p1g23_fresh_fullk.h"
#include "omx_p1g23_fresh_run_manifest.h"

/* Anonymous metadata-only stream for the actual official Reader. This is
 * internal IPC, never a producer input ABI or full-k coefficient file. */
OMXStatus omx_p1g23_reader_expectations(
    const OMXP1G23FreshFullK *full,const OMXP1G23FreshSourceViewInput *views,
    size_t n_views,const double (*centers)[3],size_t nc,double total_energy,
    FILE **out);

/* Actual Reader must finish with a complete marker AND exit zero.
 * Exact twelve-file byte inventory is rechecked after reading. Revalidate
 * source bytes. Direct production mode exclusively creates COMPLETE;
 * legacy diagnostic mode uses same-parent NOREPLACE rename.
 * On failure the caller owns its incomplete tree; no COMPLETE is created. */
OMXStatus omx_p1g23_accept_publish(
    OMXP1G23Private12 *private,const char *destination,FILE *expected,
    const char *reader_path,const char *reader_sha,
    const OMXP1G23FreshRunManifest *manifest);
/* Identical Reader expectations from rank-attested small metadata. */
OMXStatus omx_p1g23_reader_expectations_metadata(
    const OMXP1G23FreshFullK *full,const OMXInputSCFOUT *scf,size_t nb,
    const double *energy,const size_t *start,const size_t *count,double cutoff,
    size_t ni,const double (*centers)[3],size_t nc,double et,FILE **out);
/* Additionally pin the hybrid config before and after Reader. */
OMXStatus omx_p1g23_accept_publish_config(
    OMXP1G23Private12 *private,const char *destination,FILE *expected,
    const char *reader_path,const char *reader_sha,const OMXP1G23FreshRunManifest *manifest,
    const OMXP1G23FreshFileRef *config_pin);
OMXStatus omx_p1g23_accept_benchmark_config(
    OMXP1G23Private12 *o,const char *destination,FILE *expected,
    const char *reader_path,const char *reader_sha,const OMXP1G23FreshRunManifest *m,
    const OMXP1G23FreshFileRef *config_pin);
#endif
