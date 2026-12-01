/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_OWNED_WORKER_H
#define OMX_P1G23_OWNED_WORKER_H
#include "omx_p1g23_cli_execute.h"
#include "omx_p1g23_rank_shard.h"

/* Rank-local result: small metadata, not KS/PW matrices. Arrays use global
 * index order, with zeros outside the owned interval/orbit. T has an
 * n_band*n_cwf stride per irr, only the first count*n_cwf entries used.
 * Caller must attest unique ownership and transport exact bytes to root;
 * these are not a completed or published native12 bundle. */
typedef struct {
    size_t begin,end,n_irr,n_full,n_band,n_cwf;
    double *energy;
    size_t *start,*count;
    double complex *t,*u;
    double (*centers)[3];
    double total_energy_ha;
} OMXP1G23OwnedResult;

typedef struct {
    const OMXP1G23ShardRun *run;
    const OMXP1G23Native12SourceSelection *selection;
    size_t rank;
    OMXP1G23OwnedResult *result;
    int diagnostic_only; /* Permit an owned subinterval; never emit shards. */
    int benchmark; /* Explicit isolated physical-span benchmark. */
} OMXP1G23OwnedWorker;

void omx_p1g23_owned_result_free(OMXP1G23OwnedResult *result);
/* Synchronous consumer for omx_p1g23_cli_prepare_owned. It derives the
 * owned full-k U with the unchanged physical checks, then emits sealed
 * PW shards. Result stays empty on error; discard incomplete run. */
OMXStatus omx_p1g23_owned_worker_consume(
    const OMXP1G23FreshSourceViewInput *views,size_t n_views,
    size_t begin,size_t end,const OMXP1G2FreshSCFSession *session,
    OMXP1G23FreshFullK *full,const OMXBasis *basis,
    const double (*centers)[3],size_t nc,double total_energy,void *context);
#endif
