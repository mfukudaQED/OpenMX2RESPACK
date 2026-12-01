/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_input.h"
#include "omx_text_util.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static OMXStatus fail(char *error, size_t cap, OMXStatus code,
                      const char *where, const char *why)
{
    if (error && cap)
        (void)snprintf(error, cap, "CWF %s: %s", where, why);
    return code;
}

void omx_cwf_free(OMXInputCWF *c)
{
    if (!c) return;
    free(c->amn);
    free(c->eigen_ev);
    free(c->k_frac);
    if (c->win_atom_species) {
        size_t i;
        for (i = 0; i < c->n_win_atoms; ++i)
            free(c->win_atom_species[i]);
    }
    free(c->win_atom_species);
    free(c->win_atom_frac);
    memset(c, 0, sizeof(*c));
}

static int line_indices(const char *line, size_t *indices, size_t n,
                        double *values, size_t nvalue)
{
    size_t j;
    const char *p = line;
    for (j = 0; j < n; ++j)
        if (omx_text_index(&p, &indices[j]) != 1) return -1;
    for (j = 0; j < nvalue; ++j)
        if (omx_text_double(&p, &values[j]) != 1) return -1;
    return omx_text_end(p) ? 0 : -1;
}

static OMXStatus read_amn(const char *path, OMXInputCWF *c,
                          char *error, size_t cap)
{
    FILE *f = NULL;
    char *line = NULL;
    unsigned char *seen = NULL;
    size_t bufcap = 0, n = 0, nbytes, n_seen = 0;
    OMXStatus status = OMX_E_RANGE;
    int read_status;
    f = fopen(path, "r");
    if (!f) return fail(error, cap, OMX_E_RANGE, "AMN", "cannot open");
    read_status = omx_text_line(f, &line, &bufcap);
    if (read_status != 1) goto done;
    read_status = omx_text_line(f, &line, &bufcap);
    if (read_status != 1) goto done;
    {
        size_t dim[3];
        if (line_indices(line, dim, 3, NULL, 0) != 0 ||
            dim[0] == 0 || dim[1] == 0 || dim[2] == 0 ||
            dim[2] > dim[0]) goto done;
        c->n_band = dim[0];
        c->n_k = dim[1];
        c->n_cwf = dim[2];
    }
    if (omx_checked_multiply(c->n_band, c->n_k, &n) != OMX_OK ||
        omx_checked_multiply(n, c->n_cwf, &n) != OMX_OK ||
        omx_checked_multiply(n, sizeof(*c->amn), &nbytes) != OMX_OK)
        goto done;
    {
        long start = ftell(f), end;
        if (start < 0 || fseek(f, 0, SEEK_END) != 0 ||
            (end = ftell(f)) < start ||
            fseek(f, start, SEEK_SET) != 0 ||
            n > (size_t)(end - start)) {
            status = fail(error, cap, OMX_E_RANGE, "AMN",
                          "dimensions inconsistent with file size");
            goto done;
        }
    }
    c->amn = (OMXInputComplex *)calloc(n, sizeof(*c->amn));
    seen = (unsigned char *)calloc(n, 1);
    if (!c->amn || !seen) {
        status = fail(error, cap, OMX_E_MEMORY, "AMN", "allocation failed");
        goto done;
    }
    while ((read_status = omx_text_line(f, &line, &bufcap)) == 1) {
        size_t idx[3], offset;
        double val[2];
        char *s = omx_text_trim(line);
        if (!*s || *s == '#' || *s == '!') continue;
        if (line_indices(s, idx, 3, val, 2) != 0 ||
            idx[0] == 0 || idx[0] > c->n_band ||
            idx[1] == 0 || idx[1] > c->n_cwf ||
            idx[2] == 0 || idx[2] > c->n_k) goto done;
        offset = ((idx[2] - 1) * c->n_band + (idx[0] - 1))
                    * c->n_cwf + (idx[1] - 1);
        if (seen[offset]) {
            status = fail(error, cap, OMX_E_DUPLICATE, "AMN",
                          "duplicate (band,cwf,k) index");
            goto done;
        }
        seen[offset] = 1;
        c->amn[offset].real = val[0];
        c->amn[offset].imag = val[1];
        ++n_seen;
    }
    if (read_status < 0 || n_seen != n) goto done;
    status = OMX_OK;
done:
    if (status != OMX_OK && error && cap && error[0] == 0)
        (void)snprintf(error, cap,
                       "CWF AMN: invalid header, row, or missing indices");
    free(seen);
    free(line);
    if (fclose(f) != 0 && status == OMX_OK)
        status = fail(error, cap, OMX_E_RANGE, "AMN", "close failed");
    return status;
}

static OMXStatus read_eig(const char *path, OMXInputCWF *c,
                          char *error, size_t cap)
{
    FILE *f = fopen(path, "r");
    char *line = NULL;
    unsigned char *seen = NULL;
    size_t bufcap = 0, n, n_seen = 0;
    OMXStatus status = OMX_E_RANGE;
    int read_status;
    if (!f) return fail(error, cap, OMX_E_RANGE, "EIG", "cannot open");
    if (omx_checked_multiply(c->n_k, c->n_band, &n) != OMX_OK)
        goto done;
    {
        long start = ftell(f), end;
        if (start < 0 || fseek(f, 0, SEEK_END) != 0 ||
            (end = ftell(f)) < start ||
            fseek(f, start, SEEK_SET) != 0 ||
            n > (size_t)(end - start)) {
            status = fail(error, cap, OMX_E_RANGE, "EIG",
                          "dimensions inconsistent with file size");
            goto done;
        }
    }
    c->eigen_ev = (double *)calloc(n, sizeof(double));
    seen = (unsigned char *)calloc(n, 1);
    if (!c->eigen_ev || !seen) {
        status = fail(error, cap, OMX_E_MEMORY, "EIG", "allocation failed");
        goto done;
    }
    while ((read_status = omx_text_line(f, &line, &bufcap)) == 1) {
        size_t idx[2], offset;
        double val[1];
        char *s = omx_text_trim(line);
        if (!*s || *s == '#' || *s == '!') continue;
        if (line_indices(s, idx, 2, val, 1) != 0 ||
            idx[0] == 0 || idx[0] > c->n_band ||
            idx[1] == 0 || idx[1] > c->n_k) goto done;
        offset = (idx[1] - 1) * c->n_band + (idx[0] - 1);
        if (seen[offset]) {
            status = fail(error, cap, OMX_E_DUPLICATE, "EIG",
                          "duplicate (band,k) index");
            goto done;
        }
        seen[offset] = 1;
        c->eigen_ev[offset] = val[0];
        ++n_seen;
    }
    if (read_status < 0 || n_seen != n) goto done;
    status = OMX_OK;
done:
    if (status != OMX_OK && error && cap && error[0] == 0)
        (void)snprintf(error, cap,
                       "CWF EIG: invalid row or missing band/k indices");
    free(seen);
    free(line);
    if (fclose(f) != 0 && status == OMX_OK)
        status = fail(error, cap, OMX_E_RANGE, "EIG", "close failed");
    return status;
}

static int key_size(const char *text, const char *key, size_t *number)
{
    const char *p = text;
    size_t len = strlen(key);
    if (strncmp(p, key, len)) return 0;
    p += len;
    if (*p != 0 && !isspace((unsigned char)*p) && *p != '=') return 0;
    while (isspace((unsigned char)*p) || *p == '=') ++p;
    if (omx_text_index(&p, number) != 1 || !omx_text_end(p))
        return -1;
    return 1;
}

/* Parse OpenMX's explicit mp_grid triple; return 0 for other keys,
 * 1 for valid values and -1 for a malformed mp_grid declaration. */
static int key_mp_grid(const char *text, size_t mesh[3])
{
    const char *key = "mp_grid";
    const char *p = text;
    size_t j;
    if (strncmp(p, key, strlen(key)) != 0) return 0;
    p += strlen(key);
    if (*p && !isspace((unsigned char)*p) && *p != '=') return 0;
    while (isspace((unsigned char)*p) || *p == '=') ++p;
    for (j = 0; j < 3; ++j)
        if (omx_text_index(&p, &mesh[j]) != 1 || mesh[j] == 0)
            return -1;
    return omx_text_end(p) ? 1 : -1;
}

/* Stock OpenMX 4.0.1 CWF2W90.c writes fractional atom rows as
 * "species x y z", preserving the original full-atom order. */
static int win_atom_row(OMXInputCWF *c, const char *line)
{
    const char *p = line, *first;
    char *label;
    char **names;
    double (*coords)[3];
    double fractional[3];
    size_t n, i, count = c->n_win_atoms;
    while (isspace((unsigned char)*p)) ++p;
    first = p;
    while (*p && !isspace((unsigned char)*p) &&
           *p != '#' && *p != '!') ++p;
    n = (size_t)(p - first);
    if (!n || n > 255 || count == SIZE_MAX ||
        count + 1 > SIZE_MAX / sizeof(*names) ||
        count + 1 > SIZE_MAX / sizeof(*coords))
        return 0;
    for (i = 0; i < 3; ++i)
        if (omx_text_double(&p, &fractional[i]) != 1) return 0;
    if (!omx_text_end(p)) return 0;
    names = (char **)realloc(c->win_atom_species,
                            (count + 1) * sizeof(*names));
    if (!names) return 0;
    c->win_atom_species = names;
    coords = (double (*)[3])realloc(c->win_atom_frac,
                                   (count + 1) * sizeof(*coords));
    if (!coords) return 0;
    c->win_atom_frac = coords;
    label = (char *)malloc(n + 1);
    if (!label) return 0;
    memcpy(label, first, n);
    label[n] = 0;
    c->win_atom_species[count] = label;
    for (i = 0; i < 3; ++i)
        c->win_atom_frac[count][i] = fractional[i];
    c->n_win_atoms++;
    return 1;
}

static OMXStatus read_win(const char *path, OMXInputCWF *c,
                          char *error, size_t cap)
{
    FILE *f = fopen(path, "r");
    char *line = NULL;
    size_t bufcap = 0, count = 0, nband = 0, nwann = 0;
    OMXStatus status = OMX_E_RANGE;
    int read_status, in_k = 0, found_start = 0, found_end = 0;
    int found_band = 0, found_wann = 0;
    int geo_state = 0; /* 1=unit_cell_cart, 2=atoms_frac */
    int seen_cell_begin = 0, seen_atom_begin = 0;
    size_t cell_line = 0;
    if (!f) return fail(error, cap, OMX_E_RANGE, "WIN", "cannot open");
    {
        long bytes;
        if (fseek(f, 0, SEEK_END) != 0 ||
            (bytes = ftell(f)) < 0 || fseek(f, 0, SEEK_SET) != 0 ||
            c->n_k > (size_t)bytes) {
            status = fail(error, cap, OMX_E_RANGE, "WIN",
                          "k dimensions inconsistent with source file size");
            goto done;
        }
    }
    if (c->n_k > SIZE_MAX / sizeof(*c->k_frac)) goto done;
    c->k_frac = (double (*)[3])calloc(c->n_k, sizeof(*c->k_frac));
    if (!c->k_frac) {
        status = fail(error, cap, OMX_E_MEMORY, "WIN", "allocation failed");
        goto done;
    }
    while ((read_status = omx_text_line(f, &line, &bufcap)) == 1) {
        char *s = omx_text_trim(line);
        int matched;
        if (!*s || *s == '!' || *s == '#') continue;
        if (geo_state == 1) {
            if (!strcmp(s, "end unit_cell_cart")) {
                if (cell_line != 4) goto done;
                c->has_win_cell = 1;
                geo_state = 0;
                continue;
            }
            if (cell_line == 0) {
                if (strcmp(s, "Ang")) goto done;
            } else if (cell_line <= 3) {
                const char *p = s;
                size_t j;
                for (j = 0; j < 3; ++j) {
                    double value;
                    if (omx_text_double(&p, &value) != 1) goto done;
                    c->win_cell_bohr[cell_line - 1][j] =
                        value / OMX_OPENMX_BOHR_RADIUS_ANGSTROM;
                    if (!isfinite(c->win_cell_bohr[cell_line - 1][j]))
                        goto done;
                }
                if (!omx_text_end(p)) goto done;
            } else goto done;
            ++cell_line;
            continue;
        }
        if (geo_state == 2) {
            if (!strcmp(s, "end atoms_frac")) {
                if (!c->n_win_atoms) goto done;
                c->has_win_atoms = 1;
                geo_state = 0;
                continue;
            }
            if (!win_atom_row(c, s)) goto done;
            continue;
        }
        if (!in_k && !strcmp(s, "begin unit_cell_cart")) {
            if (seen_cell_begin) goto done;
            seen_cell_begin = 1;
            geo_state = 1;
            cell_line = 0;
            continue;
        }
        if (!in_k && !strcmp(s, "begin atoms_frac")) {
            if (seen_atom_begin) goto done;
            seen_atom_begin = 1;
            geo_state = 2;
            continue;
        }
        if (!in_k) {
            /* These native section terminators must only appear after a
             * matching opener.  Earlier readers silently ignored stray
             * end markers as unknown Wannier90 options. */
            if (!strcmp(s, "end_kpoints") ||
                !strcmp(s, "end kpoints") ||
                !strcmp(s, "end unit_cell_cart") ||
                !strcmp(s, "end atoms_frac"))
                goto done;
            if (!strcmp(s, "begin_kpoints") || !strcmp(s, "begin kpoints")) {
                if (found_start) goto done;
                found_start = 1;
                in_k = 1;
                continue;
            }
            matched = key_mp_grid(s, c->mp_grid);
            if (matched != 0) {
                size_t xy, xyz;
                if (matched < 0 || c->has_mp_grid ||
                    omx_checked_multiply(c->mp_grid[0], c->mp_grid[1], &xy)
                       != OMX_OK ||
                    omx_checked_multiply(xy, c->mp_grid[2], &xyz)
                       != OMX_OK ||
                    xyz != c->n_k) {
                    status = fail(error, cap, OMX_E_RANGE, "WIN",
                                  "invalid, duplicate or incompatible mp_grid");
                    goto done;
                }
                c->has_mp_grid = 1;
                continue;
            }
            matched = key_size(s, "num_bands", &nband);
            if (matched != 0) {
                if (matched < 0 || found_band) goto done;
                found_band = 1;
                continue;
            }
            matched = key_size(s, "num_wann", &nwann);
            if (matched != 0) {
                if (matched < 0 || found_wann) goto done;
                found_wann = 1;
                continue;
            }
            continue;
        }
        if (!strcmp(s, "end_kpoints") || !strcmp(s, "end kpoints")) {
            in_k = 0;
            found_end = 1;
            continue;
        }
        if (count >= c->n_k) goto done;
        {
            const char *p = s;
            size_t j;
            for (j = 0; j < 3; ++j)
                if (omx_text_double(&p, &c->k_frac[count][j]) != 1)
                    goto done;
            if (!omx_text_end(p)) goto done;
        }
        ++count;
    }
    if (read_status < 0 || in_k || geo_state != 0 ||
        seen_cell_begin != c->has_win_cell ||
        seen_atom_begin != c->has_win_atoms ||
        seen_cell_begin != seen_atom_begin ||
        !found_start || !found_end ||
        count != c->n_k || !found_band || !found_wann ||
        nband != c->n_band || nwann != c->n_cwf)
        goto done;
    {
        size_t i, j, axis;
        for (i = 0; i < count; ++i) {
            for (axis = 0; axis < 3; ++axis)
                if (fabs(c->k_frac[i][axis]) > 1.0) goto done;
            for (j = 0; j < i; ++j) {
                int identical = 1;
                for (axis = 0; axis < 3; ++axis) {
                    double diff = c->k_frac[i][axis] -
                                  c->k_frac[j][axis];
                    if (fabs(diff - nearbyint(diff)) > 1e-10) {
                        identical = 0;
                        break;
                    }
                }
                if (identical) {
                    status = fail(error, cap, OMX_E_DUPLICATE, "WIN",
                                  "duplicate k-point coordinate");
                    goto done;
                }
            }
        }
    }
    status = OMX_OK;
done:
    if (status != OMX_OK && error && cap && error[0] == 0)
        (void)snprintf(error, cap,
                       "CWF WIN: invalid dimension, k list, or termination");
    free(line);
    if (fclose(f) != 0 && status == OMX_OK)
        status = fail(error, cap, OMX_E_RANGE, "WIN", "close failed");
    return status;
}

OMXStatus omx_cwf_read(const char *amn_path, const char *eig_path,
                       const char *win_path, OMXInputCWF *out,
                       char *error, size_t cap)
{
    OMXInputCWF tmp = {0};
    OMXStatus st;
    if (error && cap) error[0] = 0;
    if (!amn_path || !eig_path || !win_path || !out)
        return fail(error, cap, OMX_E_NULL, "paths", "null argument");
    memset(out, 0, sizeof(*out));
    st = read_amn(amn_path, &tmp, error, cap);
    if (st == OMX_OK) st = read_eig(eig_path, &tmp, error, cap);
    if (st == OMX_OK) st = read_win(win_path, &tmp, error, cap);
    if (st == OMX_OK) {
        *out = tmp;
        memset(&tmp, 0, sizeof(tmp));
    }
    omx_cwf_free(&tmp);
    return st;
}
