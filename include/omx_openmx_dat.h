/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_OPENMX_DAT_H
#define OMX_OPENMX_DAT_H

#include <stddef.h>
#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    int angular_l;
    size_t n_radial;
} OMXInputBasisShell;

typedef struct {
    char *label;
    char *pao_stem;
    OMXInputBasisShell *shells;
    size_t n_shells;
    size_t n_ao;
    unsigned char *cwf_ao_radial_mask; /* Flattened per-shell radial 0/1 flags */
    size_t n_cwf_guides_per_atom;
} OMXInputSpecies;

typedef struct {
    size_t species_index;
    double fractional[3];
} OMXInputAtom;

typedef struct {
    size_t n_species, n_atom, n_ao;
    OMXInputSpecies *species;
    OMXInputAtom *atoms;
    size_t *ao_offsets;
    double direct_bohr[3][3];
    size_t kgrid[3];
    int cwf_calc;
    int cwf_guide_from_ao; /* Existing AO-only cross-source contract */
    int cwf_guide_mode;    /* Native OpenMX identifiers: HO=1, AO=2, MO=3 */
    int cwf_energy_decomposition; /* Native CWF energy-decomposition option */
    int cwf_window_kind;   /* 0=unspecified, 1=Poly, 2=Fermi */
    size_t cwf_window_value_count;
    double cwf_window_values_ev[4]; /* Original OpenMX input energies */
    int has_cwf_guiding_aos;
    size_t n_declared_guide;
    int has_cwf_mo_groups;
    int has_cwf_mo_selection;
    size_t n_mo_groups;
    size_t *mo_group_per_atom;    /* One-based original group ID, by atom */
    size_t *mo_selection_per_group; /* Selected MO count, by group */
} OMXInputOpenMX;

/* Optional, caller-owned plugin for experimental source keywords. */
typedef OMXStatus (*OMXInputExtensionHandler)(
    const char *key, const char *value, void *context,
    char *error, size_t error_capacity);

typedef struct {
    const char *namespace_prefix;
    const char *control_key;
    OMXInputExtensionHandler on_setting;
    void *context;
} OMXInputExtension;

/* The base reader rejects unregistered experimental CWF keywords.
 * Extension descriptors and contexts are borrowed, never owned. */
OMXStatus omx_openmx_input_read_ex(
    const char *path, OMXInputOpenMX *out,
    const OMXInputExtension *extension,
    char *error, size_t error_capacity);

/* Standard-only API: no experiment handler registered. */
OMXStatus omx_openmx_input_read(const char *path, OMXInputOpenMX *out,
                               char *error, size_t cap);
void omx_openmx_input_free(OMXInputOpenMX *out);

/* Validate source CWF input blocks against species, basis, atoms and
 * official OpenMX iteration order. This is metadata, not KS/CWF gauge proof. */
OMXStatus omx_cwf_guide_blocks_read(const char *path, OMXInputOpenMX *out,
                                    char *error, size_t cap);

OMXStatus omx_verify_scfout_input(const OMXInputOpenMX *input,
                                  const OMXInputSCFOUT *scf,
                                  char *error, size_t cap);

/* Read PAO files by OpenMX input species stem from an explicit PAO directory.
 * Reject any path separator in the stem, and validate radial shell capacity. */
OMXStatus omx_verify_pao_directory(const OMXInputOpenMX *input,
                                   const char *pao_dir,
                                   char *error, size_t cap);

#ifdef __cplusplus
}
#endif
#endif
