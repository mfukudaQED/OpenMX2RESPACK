/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_RUN_METADATA_H
#define OMX_P1G23_RUN_METADATA_H
#include "omx_p1g23_fresh_run_manifest.h"
#include "omx_p1g3_spglib.h"

/* Strict static single-MD OpenMX .out total energy, in Hartree.
 * Caller must independently establish same-run provenance. */
OMXStatus omx_p1g23_read_total_energy(const char *path,double *energy_ha);

/* The run provenance receipt pins the loaded spglib version and declared
 * prelaunch/executed ELF and postrun inventory. This checks consistency only;
 * the independent recorder's authenticity remains a separate prerequisite.
 * No PASS token in the receipt is sufficient to certify execution or gauge. */
typedef struct {
    int major,minor,micro;
    double total_energy_ha;
} OMXP1G23RunMetadata;

OMXStatus omx_p1g23_run_metadata_read(
    const OMXP1G23FreshRunManifest *manifest,OMXP1G23RunMetadata *out);
/* Internal production path after read_reviewed has verified all references.
 * Final manifest recheck remains mandatory before COMPLETE. */
OMXStatus omx_p1g23_run_metadata_read_bound(
    const OMXP1G23FreshRunManifest *manifest,OMXP1G23RunMetadata *out);
OMXStatus omx_p1g23_run_metadata_check_spglib(
    const OMXP1G23RunMetadata *metadata,const OMXSpglibResult *loaded);
#endif
