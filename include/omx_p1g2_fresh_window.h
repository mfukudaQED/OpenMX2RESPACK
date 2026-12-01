/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_FRESH_WINDOW_H
#define OMX_P1G2_FRESH_WINDOW_H

#include "omx_openmx_dat.h"
#include "omx_p1g2_fresh_ks_cwf_bridge.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * OpenMX 4.0.1 native CWF window (scalar, non-SOC):
 *   Poly: Γ selects global first/last bands (EΓ-μ > out0, < out1),
 *         weights at EACH k use 1 - 6y² + 8y³ - 3y⁴.
 *   Fermi: ALL source KS bands; two independently smeared edges
 *         plus the explicit lower bound.
 *
 * All native inputs in eV are converted using official eV2Hartree
 * = 27.2113845. Energies and the fresh-source μ are in Hartree.
 * The source's Γ eigenvalues must belong to the SAME fresh SCF/KS
 * provenance as per-k eigenvalues; no old PM/window data is an input.
 *
 * Fermi kBT values and floor MUST be authenticated from the input
 * (or official defaults 0.3eV/0.3eV/1e-10 when absent).
 * The existing OMXInputOpenMX source reader validates but does not
 * persist these optional Fermi scalar parameters. The separate strict
 * read-only extractor below reads them from the SAME fresh .dat input.
 * The caller must authenticate that input's source SHA and use the same
 * parsed input throughout.
 */
typedef struct {
    const OMXInputOpenMX *input;
    const double *gamma_energies_ha;
    size_t n_gamma_energies;
    double chemical_potential_ha;
    double fermi_kbt0_ev, fermi_kbt1_ev, fermi_bound;
} OMXP1G2FreshWindowSource;

/*
 * Strict Fermi smearing scalar extraction from the fresh input .dat.
 * Defaults exactly match OpenMX 4.0.1 Input_std.c: 0.3, 0.3 eV, 1e-10.
 * The optional canonical keyword is
 *   CWF.disentangling.smearing.kBT  <kBT0> <kBT1>
 * plus CWF.disentangling.smearing.bound <bound>.
 * Independent kBT0/kBT1 keywords are not this physical scalar code path
 * and therefore reject instead of guessing a false source.
 *
 * Neither source input nor outputs are modified on error.
 */
typedef struct {
    double kbt0_ev,kbt1_ev,bound;
    int has_explicit_kbt,has_explicit_bound;
} OMXP1G2FreshFermiControls;

OMXStatus omx_p1g2_fresh_fermi_controls_read(
    const char *fresh_dat_path,
    const OMXInputOpenMX *validated_input,
    OMXP1G2FreshFermiControls *controls);

/* Every output is written only on complete success. */
OMXStatus omx_p1g2_fresh_window_select(
    const OMXP1G2FreshWindowSource *source,
    size_t n_cwf, OMXBandWindow *window);

OMXStatus omx_p1g2_fresh_window_weights(
    const OMXP1G2FreshWindowSource *source,
    const OMXBandWindow *window,
    const double *per_k_energies_ha, size_t energy_capacity,
    double *weights, size_t weight_capacity);

/*
 * Calculate native window weights and perform the existing unmodified
 * C^† S G -> polar-Q -> CWF bridge in one source-gauge transaction.
 * Core->window and every result capacity must already agree with the
 * source-selected global Γ window (no automatic fallback).
 * On failure: ALL published weights, core outputs and diagnostics remain
 * unchanged. One successful call corresponds to ONE fresh source k point.
 */
OMXStatus omx_p1g2_fresh_windowed_cwf(
    const OMXP1G2FreshWindowSource *source,
    const OMXP1G2FreshKSCWFRequest *core,
    double *published_weights, size_t published_weight_capacity,
    OMXP1G2FreshKSCWFDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
