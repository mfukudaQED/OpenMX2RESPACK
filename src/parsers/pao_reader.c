/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_input.h"
#include "omx_text_util.h"

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/*
 * OpenMX 4.0.1 source-of-truth:
 *   source/SetPara_DFT.c : Read_PAO()
 *
 * Header:
 *   grid.num.output -> Spe_Num_Mesh_PAO
 *   PAO.Lmax         -> Spe_PAO_LMAX
 *   PAO.Mul          -> Spe_PAO_Mul
 *   AtomSpecies      -> Spe_WhatAtom and dv_EH0 (source metadata)
 *   radial.cutoff.pao -> Spe_Atom_Cut1 (source cutoff metadata)
 *   <valence.charge.density -> Spe_Atomic_Den (+ temporary XV/RV)
 * In <pseudo.atomic.orbitals.L=L, each numerical record has
 * (Spe_PAO_XV[i], Spe_PAO_RV[i], Spe_PAO_RWF[L][0..Mul-1][i]).
 * This reader stores the original values without interpolation, Fourier
 * conversion, reweighting or automatic radial normalization.
 */
static OMXStatus fail(char *error, size_t cap, OMXStatus code, const char *why)
{
    if (error && cap)
        (void)snprintf(error, cap, "PAO/Read_PAO: %s", why);
    return code;
}

void omx_pao_free(OMXInputPAO *p)
{
    size_t i;
    if (!p) return;
    for (i = 0; i < p->n_sections; ++i) {
        free(p->sections[i].log_radius);
        free(p->sections[i].radius_bohr);
        free(p->sections[i].values);
    }
    free(p->sections);
    memset(p, 0, sizeof(*p));
}

static int l_tag(const char *line, int opening, int *l)
{
    const char *prefix = opening ? "<pseudo.atomic.orbitals.L=" :
                                   "pseudo.atomic.orbitals.L=";
    const char *p;
    char *end;
    long value;
    if (strncmp(line, prefix, strlen(prefix)) != 0) return 0;
    p = line + strlen(prefix);
    errno = 0;
    value = strtol(p, &end, 10);
    if (p == end || errno != 0 || value < 0 || value > INT_MAX)
        return -1;
    if (!opening) {
        if (*end != '>') return -1;
        ++end;
    } else if (*end == '>') {
        ++end;
    }
    if (!omx_text_end(end)) return -1;
    *l = (int)value;
    return 1;
}

/* 0: no matching key, 1: exact nonnegative integer, -1: malformed value. */
static int header_integer(const char *line, const char *key, size_t *value)
{
    const char *p;
    size_t n = strlen(key);
    if (strncmp(line, key, n) != 0) return 0;
    p = line + n;
    if (*p && !isspace((unsigned char)*p) && *p != '=') return 0;
    while (isspace((unsigned char)*p) || *p == '=') ++p;
    if (omx_text_index(&p, value) != 1 || !omx_text_end(p))
        return -1;
    return 1;
}

/* Parse Read_PAO input_double scalars without accepting nonfinite values,
 * duplicate fields or excess tokens; absent keys preserve native defaults. */
static int header_double(const char *line, const char *key, double *value)
{
    const char *cursor;
    size_t n = strlen(key);
    if (strncmp(line, key, n) != 0) return 0;
    cursor = line + n;
    if (*cursor && !isspace((unsigned char)*cursor) && *cursor != '=') return 0;
    while (isspace((unsigned char)*cursor) || *cursor == '=') ++cursor;
    if (omx_text_double(&cursor, value) != 1 || !omx_text_end(cursor))
        return -1;
    return 1;
}

static OMXStatus append_row(OMXInputPAO *p, OMXInputPAOSection *section,
                            const double *row, char *error, size_t cap)
{
    size_t n = section->n_grid, total;
    double *next;
    if (n >= p->grid_num_output ||
        p->pao_mul > (SIZE_MAX / sizeof(double)) / (n + 1))
        return fail(error, cap, OMX_E_RANGE, "excess radial rows/overflow");
    if (row[1] <= 0.0 ||
        (n > 0 && (row[0] <= section->log_radius[n-1] ||
                   row[1] <= section->radius_bohr[n-1])))
        return fail(error, cap, OMX_E_RANGE, "nonmonotonic XV/RV grid");
    if (p->n_sections > 1) {
        const OMXInputPAOSection *first = &p->sections[0];
        if (first != section && (n >= first->n_grid ||
            row[0] != first->log_radius[n] ||
            row[1] != first->radius_bohr[n]))
            return fail(error, cap, OMX_E_RANGE,
                        "inconsistent shared XV/RV grid across L");
    }
    next = (double *)realloc(section->log_radius, (n + 1) * sizeof(double));
    if (!next) return fail(error, cap, OMX_E_MEMORY, "XV allocation failed");
    section->log_radius = next;
    next = (double *)realloc(section->radius_bohr, (n + 1) * sizeof(double));
    if (!next) return fail(error, cap, OMX_E_MEMORY, "RV allocation failed");
    section->radius_bohr = next;
    total = (n + 1) * p->pao_mul;
    next = (double *)realloc(section->values, total * sizeof(double));
    if (!next) return fail(error, cap, OMX_E_MEMORY, "RWF allocation failed");
    section->values = next;
    section->log_radius[n] = row[0];
    section->radius_bohr[n] = row[1];
    memcpy(&section->values[n * p->pao_mul], row + 2,
           p->pao_mul * sizeof(double));
    section->n_grid = n + 1;
    return OMX_OK;
}

OMXStatus omx_pao_read(const char *path, OMXInputPAO *out,
                       char *error, size_t cap)
{
    FILE *f = NULL;
    char *line = NULL;
    size_t line_cap = 0, file_bytes = 0;
    size_t headers = 0;
    int in_density = 0;
    OMXInputPAO tmp = {0};
    OMXInputPAOSection *active = NULL;
    OMXStatus status = OMX_E_RANGE;
    int result;
    long file_size;
    if (error && cap) error[0] = 0;
    if (path == NULL || out == NULL)
        return fail(error, cap, OMX_E_NULL, "null argument");
    memset(out, 0, sizeof(*out));
    tmp.radial_cutoff_bohr = 5.0; /* Read_PAO input_double default */
    f = fopen(path, "r");
    if (!f) return fail(error, cap, OMX_E_RANGE, "cannot open file");
    if (fseek(f, 0, SEEK_END) != 0 ||
        (file_size = ftell(f)) < 0 || fseek(f, 0, SEEK_SET) != 0) {
        status = fail(error, cap, OMX_E_RANGE, "file size preflight failed");
        goto done;
    }
    file_bytes = (size_t)file_size;
    while ((result = omx_text_line(f, &line, &line_cap)) == 1) {
        char *text = omx_text_trim(line);
        int l, tag;
        size_t scalar;
        if (*text == '\0' || *text == '#' || *text == '!') continue;
        if (in_density) {
            if (strcmp(text, "valence.charge.density>") == 0) {
                in_density = 0;
                continue;
            }
            {
                const char *cursor = text;
                double values[3];
                size_t j;
                for (j = 0; j < 3; ++j)
                    if (omx_text_double(&cursor, &values[j]) != 1) break;
                if (j != 3 || !omx_text_end(cursor) ||
                    values[1] <= 0.0 ||
                    tmp.n_valence_density_rows == SIZE_MAX) {
                    status = fail(error, cap, OMX_E_RANGE,
                                  "invalid PAO valence charge density row");
                    goto done;
                }
                ++tmp.n_valence_density_rows;
                continue;
            }
        }
        if (!active) {
            double numeric;
            int scalar_tag;
            if (strcmp(text, "<valence.charge.density") == 0) {
                if (tmp.has_valence_charge_density) {
                    status = fail(error, cap, OMX_E_DUPLICATE,
                                  "duplicate PAO valence density section");
                    goto done;
                }
                tmp.has_valence_charge_density = 1;
                in_density = 1;
                continue;
            }
            if (strcmp(text, "valence.charge.density>") == 0) {
                status = fail(error, cap, OMX_E_RANGE,
                              "unmatched PAO valence density terminator");
                goto done;
            }
            scalar_tag = header_double(text, "AtomSpecies", &numeric);
            if (scalar_tag) {
                if (scalar_tag < 0 || tmp.has_atom_species ||
                    numeric <= 0.0 || numeric > (double)INT_MAX) {
                    status = fail(error, cap, OMX_E_RANGE,
                                  "invalid or duplicate PAO AtomSpecies");
                    goto done;
                }
                tmp.atom_species_source = numeric;
                tmp.has_atom_species = 1;
                continue;
            }
            scalar_tag = header_double(text, "radial.cutoff.pao", &numeric);
            if (scalar_tag) {
                if (scalar_tag < 0 || tmp.has_radial_cutoff ||
                    numeric <= 0.0) {
                    status = fail(error, cap, OMX_E_RANGE,
                                  "invalid or duplicate PAO cutoff");
                    goto done;
                }
                tmp.radial_cutoff_bohr = numeric;
                tmp.has_radial_cutoff = 1;
                continue;
            }
            const char *keys[3] = {
                "grid.num.output", "PAO.Lmax", "PAO.Mul"
            };
            size_t i;
            int matched = 0;
            for (i = 0; i < 3; ++i) {
                tag = header_integer(text, keys[i], &scalar);
                if (tag == 0) continue;
                matched = 1;
                if (tag < 0 || (headers & ((size_t)1 << i)) ||
                    scalar > file_bytes ||
                    (i != 1 && scalar == 0) ||
                    (i == 1 && scalar > (size_t)INT_MAX)) {
                    status = fail(error, cap, OMX_E_RANGE,
                                  "invalid/duplicate PAO header");
                    goto done;
                }
                headers |= (size_t)1 << i;
                if (i == 0) tmp.grid_num_output = scalar;
                else if (i == 1) tmp.pao_lmax = (int)scalar;
                else tmp.pao_mul = scalar;
                break;
            }
            if (matched) continue;
        }
        tag = l_tag(text, 1, &l);
        if (tag != 0) {
            OMXInputPAOSection *next;
            size_t i;
            if (tag < 0 || active != NULL || headers != 7 ||
                (size_t)l > (size_t)tmp.pao_lmax ||
                tmp.n_sections >= (size_t)tmp.pao_lmax + 1) {
                status = fail(error, cap, OMX_E_RANGE,
                              "invalid L header or unsupported PAO dimensions");
                goto done;
            }
            for (i = 0; i < tmp.n_sections; ++i)
                if (tmp.sections[i].angular_l == l) {
                    status = fail(error, cap, OMX_E_DUPLICATE,
                                  "duplicate angular L section");
                    goto done;
                }
            if (tmp.n_sections == SIZE_MAX ||
                tmp.n_sections + 1 > SIZE_MAX / sizeof(*next)) {
                status = fail(error, cap, OMX_E_OVERFLOW, "section overflow");
                goto done;
            }
            next = (OMXInputPAOSection *)realloc(
                tmp.sections, (tmp.n_sections + 1) * sizeof(*next));
            if (!next) {
                status = fail(error, cap, OMX_E_MEMORY, "section allocation");
                goto done;
            }
            tmp.sections = next;
            active = &tmp.sections[tmp.n_sections++];
            memset(active, 0, sizeof(*active));
            active->angular_l = l;
            active->n_radial = tmp.pao_mul;
            continue;
        }
        tag = l_tag(text, 0, &l);
        if (tag != 0) {
            if (tag < 0 || active == NULL ||
                l != active->angular_l ||
                active->n_grid != tmp.grid_num_output) {
                status = fail(error, cap, OMX_E_RANGE,
                              "invalid L terminator or grid count");
                goto done;
            }
            active = NULL;
            continue;
        }
        if (active == NULL) continue;
        if (*text == '<') {
            status = fail(error, cap, OMX_E_RANGE,
                          "unexpected tag inside radial section");
            goto done;
        }
        {
            const char *cursor = text;
            double *row;
            size_t ncol = tmp.pao_mul + 2, j;
            /* At least one source character is required for each value.
             * Never estimate formatted-text length from sizeof(double). */
            if (ncol > SIZE_MAX / sizeof(double) ||
                ncol > strlen(text)) {
                status = fail(error, cap, OMX_E_RANGE,
                              "radial row preflight failed");
                goto done;
            }
            row = (double *)malloc(ncol * sizeof(*row));
            if (!row) {
                status = fail(error, cap, OMX_E_MEMORY, "row allocation");
                goto done;
            }
            for (j = 0; j < ncol; ++j) {
                if (omx_text_double(&cursor, &row[j]) != 1) break;
            }
            if (j != ncol || !omx_text_end(cursor)) {
                free(row);
                status = fail(error, cap, OMX_E_RANGE,
                              "wrong PAO numeric column count");
                goto done;
            }
            status = append_row(&tmp, active, row, error, cap);
            free(row);
            if (status != OMX_OK) goto done;
        }
    }
    if (result < 0 || active != NULL || in_density || headers != 7 ||
        (tmp.has_valence_charge_density &&
         tmp.n_valence_density_rows != tmp.grid_num_output) ||
        tmp.n_sections != (size_t)tmp.pao_lmax + 1 ||
        tmp.grid_num_output < 2) {
        status = fail(error, cap, OMX_E_RANGE,
                      "missing headers, L blocks, or truncated PAO");
        goto done;
    }
    {
        size_t l, i;
        for (l = 0; l <= (size_t)tmp.pao_lmax; ++l) {
            int found = 0;
            for (i = 0; i < tmp.n_sections; ++i)
                if ((size_t)tmp.sections[i].angular_l == l) found = 1;
            if (!found) {
                status = fail(error, cap, OMX_E_RANGE,
                              "missing PAO angular momentum block");
                goto done;
            }
        }
    }
    *out = tmp;
    memset(&tmp, 0, sizeof(tmp));
    status = OMX_OK;
done:
    free(line);
    omx_pao_free(&tmp);
    if (fclose(f) != 0 && status == OMX_OK) {
        omx_pao_free(out);
        status = fail(error, cap, OMX_E_RANGE, "close failed");
    }
    return status;
}
