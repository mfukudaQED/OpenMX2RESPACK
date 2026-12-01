/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_PRIVATE12_H
#define OMX_P1G23_PRIVATE12_H

#include "omx_p1g23_fresh_native12_run.h"
#include <sys/types.h>

/* Internal CLI scratch owner. No file is published by this API.
 * Start with a zero-initialized owner. All twelve streams are owned here.
 * After finish, the tree remains available for independent checks.
 * Set direct_destination before open for an exclusively created final root;
 * no consumer may use that root until COMPLETE exists.
 * Discard on any failure; never reuse a failed owner. */
typedef struct {
    char *root;
    FILE *streams[12];
    int finished;
    int direct_destination; /* Opt-in production mkdir + COMPLETE. */
    dev_t root_dev;
    ino_t root_ino;
} OMXP1G23Private12;

OMXStatus omx_p1g23_private12_open(const char *destination,
                                  OMXP1G23Private12 *owner);
OMXStatus omx_p1g23_private12_bind(OMXP1G23Private12 *owner,
                                  OMXP1G23FreshNative12Run *run,
                                  OMXP1G23NativeMetadata *metadata);
OMXStatus omx_p1g23_private12_finish(OMXP1G23Private12 *owner,
    const size_t *n_g_irr, size_t n_irr, size_t n_band,
    const size_t *n_g_full, size_t n_full, size_t n_cwf);
/* Production-only structural finalization; call after all ranks succeed. */
OMXStatus omx_p1g23_private12_close_written(OMXP1G23Private12 *owner);
OMXStatus omx_p1g23_private12_complete_written(OMXP1G23Private12 *owner);
void omx_p1g23_private12_discard(OMXP1G23Private12 *owner);

#endif
