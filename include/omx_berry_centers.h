/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_BERRY_CENTERS_H
#define OMX_BERRY_CENTERS_H
#include "omx_input.h"
#include <complex.h>

/* Saved AMN polar gauge, row-major [band][cwf]. */
OMXStatus omx_cwf_export_polar(const OMXInputComplex *amn,size_t nb,size_t nc,
    double complex *q);

/* Finite-mesh Berry centers in Cartesian Bohr from the original MMN.
 * Computes physical data, not an independent overlap review. */
OMXStatus omx_berry_centers_mmn(const char *path,const OMXInputCWF *cwf,
    const OMXInputSCFOUT *scf,double (*centers)[3],size_t capacity,
    size_t memory_limit_bytes,char *error,size_t error_cap);

#ifdef OMX_PRODUCTION_BUILD
#include <stdio.h>
/* Recompute diagonal Berry overlaps from the actual new native CWF stream. */
OMXStatus omx_berry_centers_pw(const char *mmn,const OMXInputCWF *,
    const OMXInputSCFOUT *,const OMXKPointSet *,const OMXGList *,FILE *wan,
    double (*centers)[3],size_t capacity,size_t budget,char *error,size_t cap);
#endif
#endif
