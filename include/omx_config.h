/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_CONFIG_H
#define OMX_CONFIG_H

#include <stddef.h>
#include "omx_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Owned UTF-8 strings; initialized with omx_config_read_json and released
 * with omx_config_free. No numerical dimension is assumed from the config. */
typedef struct {
    char *openmx_input, *scfout, *pao_directory;
    char *cwf_amn, *cwf_eig, *cwf_win, *cwf_metadata;
} OMXConfigInput;

typedef struct {
    char *mode, *k_list_source, *symmetry_source;
} OMXConfigKPoints;

typedef struct {
    char *ks_band_selection, *g_order;
    double pw_cutoff_ha;
} OMXConfigWfn;

typedef struct {
    char *mpi_work_domain, *omp_work_domain;
    size_t tile_rows, memory_limit_mib_per_rank;
} OMXConfigParallel;

typedef struct {
    char *directory;
    int overwrite, verify_native_reader;
} OMXConfigOutput;

typedef struct {
    int schema_version;
    char *phase;
    OMXConfigInput input;
    OMXConfigKPoints kpoints;
    OMXConfigWfn wavefunctions;
    OMXConfigParallel parallel;
    OMXConfigOutput output;
} OMXConfig;

OMXStatus omx_config_read_json(const char *path, OMXConfig *out,
                               char *error, size_t cap);
void omx_config_free(OMXConfig *config);

/* User-facing input. All paths identify physical inputs, not reviewed
 * receipts. The legacy developer configuration remains unchanged. */
typedef struct {
    OMXConfigInput files;
    char *openmx_output, *openmx_stdout;
    char *source_index, *cwf_mmn, *ao_linear_guides;
} OMXProductionInput;

typedef struct {
    char *mode;
    char *spglib_library;
    double symprec_bohr;
    int time_reversal;
} OMXProductionSymmetry;

typedef struct {
    char *ks_solver, *center_definition;
    double pw_cutoff_ry;
} OMXProductionWfn;

typedef struct {
    OMXProductionInput input;
    OMXProductionSymmetry symmetry;
    OMXProductionWfn wavefunctions;
    OMXConfigParallel parallel;
    OMXConfigOutput output;
} OMXProductionConfig;

OMXStatus omx_production_config_read_json(const char *path,
    OMXProductionConfig *out, char *error, size_t cap);
void omx_production_config_free(OMXProductionConfig *config);

#ifdef __cplusplus
}
#endif
#endif
