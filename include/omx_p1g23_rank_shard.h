/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_RANK_SHARD_H
#define OMX_P1G23_RANK_SHARD_H
#include "omx_p1g23_serial_driver.h"

/* The caller owns a new shared private directory (0700, no reuse).
 * All rank files are exclusive; no COMPLETE or scientific publication.
 * The two pins identify both the reviewed source and execution config.
 * Metadata must be identical on all ranks and independently authenticated.
 * A failure invalidates the whole run directory. */
typedef struct {
    const char *directory;
    const char *source_sha256;
    const char *config_sha256;
    size_t nranks;
} OMXP1G23ShardRun;

/* Writes four files plus a manifest last, for precisely the assigned range.
 * On failure the directory remains incomplete and must not be reused. */
OMXStatus omx_p1g23_rank_shard_write(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *request,size_t rank);

/* Root-side ordered merge into new empty WFN/KG/NKM and raw CWF spool.
 * Revalidates manifest, exact interval and source IDs, G list, lengths,
 * SHA, record boundaries and finiteness. No rank KS/PW allgather.
 * Caller discards all four streams after any failure.
 * Offsets are bytes in the merged raw CWF spool, in RESPACK irr order. */
OMXStatus omx_p1g23_rank_shards_merge(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *request,FILE *spool,
    size_t *offsets,size_t offsets_capacity);
/* Run the existing full-k WAN/UMAT/NSNB writer after validated merge. */
OMXStatus omx_p1g23_rank_shards_finish(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *request);
#ifdef OMX_PRODUCTION_BUILD
OMXStatus omx_p1g23_production_shard_write(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *request,size_t rank);
OMXStatus omx_p1g23_production_shards_merge(const OMXP1G23ShardRun *run,
    const OMXP1G23SerialRequest *request);
void omx_p1g23_production_shards_discard(const OMXP1G23ShardRun *run);
#endif
#endif
