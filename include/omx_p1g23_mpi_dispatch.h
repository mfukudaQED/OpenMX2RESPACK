/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_MPI_DISPATCH_H
#define OMX_P1G23_MPI_DISPATCH_H

#include <mpi.h>
#include "omx_types.h"

/* Deterministic contiguous ownership, including empty ranks. */
OMXStatus omx_p1g23_partition(size_t count,int rank,int nranks,
    size_t *begin,size_t *end);

/* Call before constructing workers. Caller finalizes MPI if this function
 * initialized it, including on a rejected thread-level result. */
OMXStatus omx_p1g23_mpi_init(int *argc,char ***argv,int *initialized_here);

/* Worker emits only its interval to exclusive private streams/shards.
 * Empty intervals are passed to worker too. Success must include local
 * close/length/SHA checks. Root callback validates all rank manifests,
 * merges deterministically and checks official Reader before publication.
 * A collective error prevents root callback. No large MPI payloads. */
typedef OMXStatus (*OMXP1G23MPIWorker)(size_t begin,size_t end,int rank,void *context);
typedef OMXStatus (*OMXP1G23MPIRoot)(int nranks,void *context);

/* Collective on an initialized intracommunicator, main thread only.
 * n_irr and reviewed_sha must match on all ranks. MPI runtime errors may
 * abort; Slurm must terminate a broken allocation. No COMPLETE on failure. */
OMXStatus omx_p1g23_mpi_dispatch(MPI_Comm comm,size_t n_irr,
    const char *reviewed_sha,OMXStatus local_preflight,
    OMXP1G23MPIWorker worker,OMXP1G23MPIRoot root_finish,void *context);

#endif
