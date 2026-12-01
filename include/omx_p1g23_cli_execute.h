/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_CLI_EXECUTE_H
#define OMX_P1G23_CLI_EXECUTE_H
#include "omx_p1g23_fresh_run_source.h"
#include "omx_p1g23_derived_execute.h"
#include "omx_p1g23_run_metadata.h"
#include "omx_t2g_experimental.h"

/* For v2 only, allow the exact two diagnostic producer-only settings.
 * Raw original input still authenticates SCFOUT. */
OMXStatus omx_p1g23_read_source_input(const char *path,size_t native_count,
    OMXInputOpenMX *input,OMXT2GExperimental *t2g,char *err,size_t cap);

/* The reviewed SHA must come from an independent evidence review, not
 * from the candidate sidecar. This is a trust boundary, not a claim that
 * reading a receipt establishes the original KS gauge or executed ELF.
 * No reviewed SHA means no production conversion. */
OMXStatus omx_p1g23_require_reviewed_receipt(
    const OMXP1G23FreshRunManifest *manifest,const char *reviewed_sha);
/* Production pin binds the entire reviewed source manifest. */
OMXStatus omx_p1g23_require_reviewed_manifest(
    const OMXP1G23FreshRunManifest *manifest,const char *reviewed_sha);
/* Direct destination requires a reviewed manifest SHA; legacy private
 * diagnostic mode accepts the independent receipt SHA. */
OMXStatus omx_p1g23_cli_execute_private(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *manifest,
    const OMXP1G23FreshRunSelection *selection,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,
    OMXP1G23Private12 *output,char *error,size_t capacity);
OMXStatus omx_p1g23_cli_execute_private_expected(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *manifest,
    const OMXP1G23FreshRunSelection *selection,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,
    OMXP1G23Private12 *output,FILE **expected,char *error,size_t capacity);
/* Reuse the production reviewed-input, PAO, guide, window, KS and CWF
 * checks for one MPI-owned interval. Views outside the interval are empty.
 * The consumer runs synchronously while owners/session/basis remain alive.
 * It may emit rank-private shards only, never publish native12. */
typedef OMXStatus (*OMXP1G23OwnedConsumer)(
    const OMXP1G23FreshSourceViewInput *views,size_t n_views,
    size_t begin,size_t end,const OMXP1G2FreshSCFSession *session,
    OMXP1G23FreshFullK *full,const OMXBasis *basis,
    const double (*centers)[3],size_t nc,double total_energy,void *context);
OMXStatus omx_p1g23_cli_prepare_owned(
    const OMXConfig *cfg,const OMXP1G23FreshRunManifest *manifest,
    const OMXP1G23FreshRunSelection *selection,const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXP1G23FreshFullK *full,const char *reviewed_sha,size_t begin,size_t end,
    OMXP1G23OwnedConsumer consumer,void *context,char *error,size_t capacity);
#endif
