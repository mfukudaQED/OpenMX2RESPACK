/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FULLK_BIND_H
#define OMX_P1G23_FULLK_BIND_H

#include "omx_p1g23_fullk_g.h"
#include "omx_p1g23_serial_driver.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Attach already authenticated full-k/symmetry/U/G data to the existing
 * serial G2/G3 request without duplicating or guessing any mapping.
 * The destination and all pointed-to arrays are borrowed. Caller keeps
 * both loaded bundles alive until the serial run has completed.
 *
 * The source KS/CWF vectors, original PM/T and scientific SHA proof
 * remain the caller's responsibility. No computation or output I/O.
 */
OMXStatus omx_p1g23_bind_fullk_serial(
    const OMXP1G23SerialRequest *source_ready,
    const OMXP1G23FullKSource *fullk,
    const OMXP1G23GBundle *g,
    size_t n_openmx_native,
    OMXP1G23SerialRequest *output);

#ifdef __cplusplus
}
#endif
#endif
