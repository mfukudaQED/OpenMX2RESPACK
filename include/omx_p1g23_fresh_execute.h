/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_EXECUTE_H
#define OMX_P1G23_FRESH_EXECUTE_H
#include "omx_p1g23_fresh_fullk.h"
#include "omx_p1g23_private12.h"

/* Final in-memory production handoff. Caller must independently authenticate
 * the same-run producer, physical target CWF evidence, centers and energy.
 * No new file format, no test producer, no publication. On success the
 * private tree is closed and ready for the independent Reader. The caller
 * owns it and must discard it on any subsequent verification failure.
 * fullk is consumed (freed/zeroed) on every return after physics binding. */
OMXStatus omx_p1g23_fresh_execute_private(
    const char *destination,const OMXP1G23Native12SourceSelection *selection,
    const OMXP1G23FreshSourceViewInput *fresh,size_t n_fresh,
    OMXP1G23FreshFullK *fullk,const OMXP1G23FreshFullKEvidence *evidence,
    double total_energy_ha,OMXP1G23Private12 *out);
#endif
