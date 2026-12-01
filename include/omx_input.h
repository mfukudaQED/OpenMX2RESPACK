/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_INPUT_H
#define OMX_INPUT_H

#include <stddef.h>
#include <stdint.h>
#include "omx_types.h"

/* OpenMX 4.0 source/openmx_common.h: BohrR (Angstrom per Bohr).
 * Match the producer's geometry conversions, including CWF2W90.c. */
#define OMX_OPENMX_BOHR_RADIUS_ANGSTROM 0.529177249

#ifdef __cplusplus
extern "C" {
#endif

/* Owned, dynamically sized SCFOUT v3 / spin-unpolarized real H/S data.
 * Matrix blocks are stored row-major in h/s, with offsets in elements.
 * Every successful read must be released using omx_scfout_free(). */
typedef struct {
    size_t atom;
    size_t neighbor;
    size_t translation;
    size_t rows, cols, offset;
} OMXInputHSBlock;

typedef struct {
    int32_t version, spin, order_max, solver;
    double chemical_potential_ha; /* SCFOUT d_vec[0] ChemP, source Ha */
    size_t n_atom, n_cell, n_ao, n_block, n_coeff;
    size_t n_embedded_input_lines; /* Validated native 256-byte records */
    size_t n_embedded_input_bytes; /* Bytes before NUL, padding excluded */
    size_t *ao_per_atom;
    size_t *ao_offsets;
    int32_t (*translations)[3];
    double (*positions_bohr)[3];
    double direct_bohr[3][3];
    double reciprocal_inv_bohr[3][3];
    OMXInputHSBlock *blocks;
    double *h, *s;
} OMXInputSCFOUT;

typedef struct {
    int angular_l;
    size_t n_grid, n_radial;
    double *log_radius;       /* OpenMX Spe_PAO_XV, file column 1 */
    double *radius_bohr;      /* OpenMX Spe_PAO_RV, file column 2 */
    double *values;           /* OpenMX Spe_PAO_RWF[L][Mul][grid] */
} OMXInputPAOSection;

typedef struct {
    size_t n_sections;
    size_t grid_num_output;   /* OpenMX Spe_Num_Mesh_PAO */
    size_t pao_mul;           /* OpenMX Spe_PAO_Mul */
    int pao_lmax;             /* OpenMX Spe_PAO_LMAX */
    double atom_species_source; /* Read_PAO AtomSpecies; fractional possible */
    double radial_cutoff_bohr; /* Read_PAO radial.cutoff.pao (default 5) */
    int has_atom_species, has_radial_cutoff;
    int has_valence_charge_density;
    size_t n_valence_density_rows; /* Validated count, no orbital data */
    OMXInputPAOSection *sections;
} OMXInputPAO;

typedef struct {
    double real, imag;
} OMXInputComplex;

typedef struct {
    size_t n_band, n_k, n_cwf;
    OMXInputComplex *amn; /* Row-major [k][band][cwf] */
    double *eigen_ev;      /* Row-major [k][band], mu-relative eV */
    double (*k_frac)[3];   /* OpenMX .win ordered full-k list */
    size_t mp_grid[3];     /* Explicit .win mp_grid, not inferred from k count */
    int has_mp_grid;       /* Do not assume an implicit mesh */
    int has_win_cell, has_win_atoms;
    double win_cell_bohr[3][3]; /* OpenMX unit_cell_cart Ang -> Bohr */
    size_t n_win_atoms;
    char **win_atom_species;    /* Source-ordered OpenMX species labels */
    double (*win_atom_frac)[3]; /* Source-ordered atoms_frac */
} OMXInputCWF;

/* File inputs are trusted only after successful validation. On failure the
 * output is zero-initialized and owns no memory. error includes context. */
OMXStatus omx_scfout_read_v3(const char *path, OMXInputSCFOUT *out,
                            char *error, size_t cap);
/* Verify original embedded OpenMX input bytes (up to NUL in each
 * official 256-byte record) against a separate, read-only .dat file.
 * This is source-text identity, NOT proof of a physical KS/CWF gauge.
 * The reader returns fully validated SCFOUT model on success. */
OMXStatus omx_scfout_read_v3_verify_source(
    const char *path, const char *source_dat, OMXInputSCFOUT *out,
    char *error, size_t cap);
void omx_scfout_free(OMXInputSCFOUT *out);

OMXStatus omx_pao_read(const char *path, OMXInputPAO *out,
                       char *error, size_t cap);
void omx_pao_free(OMXInputPAO *out);

/* AMN header owns n_band, n_k, n_cwf; EIG and WIN must agree exactly. */
OMXStatus omx_cwf_read(const char *amn_path, const char *eig_path,
                       const char *win_path, OMXInputCWF *out,
                       char *error, size_t cap);
void omx_cwf_free(OMXInputCWF *out);

#ifdef __cplusplus
}
#endif
#endif
