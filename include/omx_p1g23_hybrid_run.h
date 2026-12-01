/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_HYBRID_RUN_H
#define OMX_P1G23_HYBRID_RUN_H
#include "omx_p1g23_mpi_dispatch.h"
#include "omx_p1g23_hybrid_metadata.h"

/* Collective after reviewed input preflight and root-only Gamma solve.
 * On nonroot the Gamma cache must have been allocated but not solved.
 * All ranks independently rebuild and compare the pinned geometry/G hash.
 * On success only root owns the finished private12 and Reader expectations.
 * Caller must finalize MPI successfully before official Reader/publication.
 * Failed runs never create COMPLETE. Only the common Gamma KS cache is
 * broadcast; no per-rank KS/PW coefficient collection. */
OMXStatus omx_p1g23_hybrid_execute(MPI_Comm comm,
    const OMXConfig *cfg,const OMXP1G23FreshFileRef *config_pin,
    const OMXP1G23FreshRunManifest *manifest,OMXP1G23FreshRunSelection *selection,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXStatus local_preflight,OMXP1G23Private12 *output,FILE **expected,
    char *err,size_t cap);
OMXStatus omx_p1g23_hybrid_benchmark(MPI_Comm comm,
    const OMXConfig *cfg,const OMXP1G23FreshFileRef *config_pin,
    const OMXP1G23FreshRunManifest *m,OMXP1G23FreshRunSelection *s,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXStatus local,OMXP1G23Private12 *output,FILE **expected,char *err,size_t cap);
/* One selected native ID, same physical checks, no PW/shard/Reader output. */
OMXStatus omx_p1g23_hybrid_diagnose(MPI_Comm comm,
    const OMXConfig *cfg,const OMXP1G23FreshFileRef *config_pin,
    const OMXP1G23FreshRunManifest *manifest,OMXP1G23FreshRunSelection *selection,
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,const OMXInputCWF *cwf,
    OMXStatus local_preflight,size_t native_id,char *err,size_t cap);
#endif
