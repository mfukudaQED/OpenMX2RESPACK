/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_DERIVED_EXECUTE_H
#define OMX_P1G23_DERIVED_EXECUTE_H
#include "omx_p1g23_fresh_execute.h"

/* The source and center provenance must already be independently verified.
 * All target CWF/S buffers are generated one k at a time in memory.
 * No full-k files, new diagonalization, or public output. */
OMXStatus omx_p1g23_execute_derived_private(
    const char *destination,const OMXP1G23Native12SourceSelection *selection,
    const OMXP1G23FreshSourceViewInput *fresh,size_t n_fresh,
    OMXP1G23FreshFullK *full,const OMXBasis *basis,
    const double (*centers_bohr)[3],size_t centers_capacity,
    double total_energy_ha,double tolerance,double s_match_tol,
    double relative_residual_tol,OMXP1G23Private12 *out);
#endif
