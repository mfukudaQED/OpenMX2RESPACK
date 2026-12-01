/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_OMP_EVIDENCE_H
#define OMX_P1G23_OMP_EVIDENCE_H
/* Opt-in evidence from the actual G-row loop, not an independent probe. */
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "omx_types.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static inline int omx_p1g23_actual_team(void)
{
#ifdef _OPENMP
    return omp_get_num_threads();
#else
    return 1;
#endif
}

static inline OMXStatus omx_p1g23_omp_evidence(int team,size_t rows,
    const char *kernel,atomic_flag *reported)
{
    const char *opt=getenv("OMX_P1G23_RUNTIME_EVIDENCE");
    if(!opt || strcmp(opt,"1"))return OMX_OK;
    const char *t=getenv("SLURM_CPUS_PER_TASK"),*r=getenv("SLURM_PROCID");
    char *end=NULL;
    long want=t?strtol(t,&end,10):0;
    if(!t||!end||*end||want<1||want>INT_MAX||team!=want||!r||!*r||
       strspn(r,"0123456789")!=strlen(r)){
        fprintf(stderr,"P1G23_OMP_TEAM_REJECT kernel=%s rank=%s team=%d expected=%ld\n",
                kernel,r?r:"unknown",team,want);
        return OMX_E_UNSUPPORTED;
    }
    /* Every tile is checked, but print only the first sufficiently large
     * successful tile per kernel/rank. Static scheduling covers all threads. */
    if(rows>=(size_t)team && !atomic_flag_test_and_set(reported))
        fprintf(stderr,"P1G23_OMP_TEAM rank=%s kernel=%s team=%d rows=%zu\n",
                r,kernel,team,rows);
    return OMX_OK;
}
#endif
