/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_input.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    FILE *f;
    char *error;
    size_t error_cap;
    size_t total_bytes;
    size_t bytes_read;
} BinaryReader;

static OMXStatus fail(BinaryReader *r, OMXStatus status, const char *message)
{
    if (r->error && r->error_cap)
        (void)snprintf(r->error, r->error_cap, "SCFOUT: %s", message);
    return status;
}

static OMXStatus bytes(BinaryReader *r, void *dst, size_t n)
{
    if (n > r->total_bytes - r->bytes_read ||
        fread(dst, 1, n, r->f) != n)
        return fail(r, OMX_E_RANGE, "truncated binary field");
    r->bytes_read += n;
    return OMX_OK;
}

static OMXStatus i32(BinaryReader *r, int32_t *out)
{
    unsigned char data[4];
    uint32_t v;
    OMXStatus st = bytes(r, data, sizeof(data));
    if (st != OMX_OK) return st;
    v = (uint32_t)data[0] | (uint32_t)data[1] << 8 |
        (uint32_t)data[2] << 16 | (uint32_t)data[3] << 24;
    memcpy(out, &v, sizeof(v));
    return OMX_OK;
}

static OMXStatus f64(BinaryReader *r, double *out)
{
    unsigned char data[8];
    uint64_t v = 0;
    size_t i;
    OMXStatus st = bytes(r, data, sizeof(data));
    if (st != OMX_OK) return st;
    for (i = 0; i < 8; ++i) v |= (uint64_t)data[i] << (8u * i);
    memcpy(out, &v, sizeof(v));
    return isfinite(*out) ? OMX_OK :
           fail(r, OMX_E_NONFINITE, "nonfinite binary float");
}

static OMXStatus skip(BinaryReader *r, size_t n)
{
    unsigned char scratch[4096];
    while (n) {
        size_t part = n < sizeof(scratch) ? n : sizeof(scratch);
        OMXStatus st = bytes(r, scratch, part);
        if (st != OMX_OK) return st;
        n -= part;
    }
    return OMX_OK;
}

static OMXStatus alloc(BinaryReader *r, void **out, size_t n, size_t size)
{
    size_t total;
    OMXStatus st = omx_checked_multiply(n, size, &total);
    if (st != OMX_OK) return fail(r, st, "allocation-size overflow");
    /* An input-derived allocation may not exceed the file being parsed. */
    if (total > r->total_bytes)
        return fail(r, OMX_E_RANGE, "allocation exceeds source file size");
    *out = calloc(n ? n : 1, size);
    return *out ? OMX_OK : fail(r, OMX_E_MEMORY, "allocation failed");
}

void omx_scfout_free(OMXInputSCFOUT *m)
{
    if (!m) return;
    free(m->ao_per_atom);
    free(m->ao_offsets);
    free(m->translations);
    free(m->positions_bohr);
    free(m->blocks);
    free(m->h);
    free(m->s);
    memset(m, 0, sizeof(*m));
}

static OMXStatus reciprocal(const double a[3][3], double b[3][3])
{
    const double twopi = 2.0 * acos(-1.0);
    double determinant;
    size_t i, j, k;
    double cof[3][3];
    /* Rows of cof are the cross products of the other two direct vectors. */
    for (i = 0; i < 3; ++i) {
        const size_t y = (i + 1) % 3, z = (i + 2) % 3;
        cof[i][0] = a[y][1] * a[z][2] - a[y][2] * a[z][1];
        cof[i][1] = a[y][2] * a[z][0] - a[y][0] * a[z][2];
        cof[i][2] = a[y][0] * a[z][1] - a[y][1] * a[z][0];
    }
    determinant = a[0][0] * cof[0][0] + a[0][1] * cof[0][1]
                + a[0][2] * cof[0][2];
    if (!isfinite(determinant) || fabs(determinant) < 1e-12)
        return OMX_E_GEOMETRY;
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            b[i][j] = twopi * cof[i][j] / determinant;
            if (!isfinite(b[i][j])) return OMX_E_GEOMETRY;
        }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            double dot = 0;
            for (k = 0; k < 3; ++k) dot += a[i][k] * b[j][k];
            if (!isfinite(dot) ||
                fabs(dot - (i == j ? twopi : 0.0)) > 1e-8)
                return OMX_E_GEOMETRY;
        }
    return OMX_OK;
}

static OMXStatus scfout_read_internal(const char *path,
                                       const char *source_dat,
                                       OMXInputSCFOUT *out,
                                       char *error, size_t error_cap)
{
    int32_t header[6], order, solver, embedded;
    int32_t *neighbors = NULL, *cells = NULL, *fnan = NULL;
    double (*cell_vectors)[3] = NULL;
    size_t *link_offsets = NULL, nlinks = 0, coeff = 0;
    BinaryReader r = {NULL, error, error_cap, 0, 0};
    OMXInputSCFOUT tmp = {0};
    OMXStatus st = OMX_E_RANGE;
    size_t a, c, i, j;
    double value;
    long filesize;
    FILE *source_file = NULL;
    if (error && error_cap) error[0] = 0;
    if (path == NULL || out == NULL)
        return fail(&r, OMX_E_NULL, "null input argument");
    memset(out, 0, sizeof(*out));
    r.f = fopen(path, "rb");
    if (r.f == NULL) return fail(&r, OMX_E_RANGE, "cannot open source file");
    if (fseek(r.f, 0, SEEK_END) != 0 || (filesize = ftell(r.f)) < 0 ||
        fseek(r.f, 0, SEEK_SET) != 0) {
        st = fail(&r, OMX_E_RANGE, "file-size inspection failed");
        goto done;
    }
    r.total_bytes = (size_t)filesize;
#define TRY(call) do { st = (call); if (st != OMX_OK) goto done; } while (0)
    for (i = 0; i < 6; ++i) TRY(i32(&r, &header[i]));
    if (header[0] <= 0 || header[1] != 12 || header[5] < 0) {
        st = fail(&r, OMX_E_UNSUPPORTED,
                  "expected SCFOUT version 3 with spin=0");
        goto done;
    }
    tmp.version = 3;
    tmp.spin = 0;
    tmp.n_atom = (size_t)header[0];
    tmp.n_cell = (size_t)header[5];
    TRY(i32(&r, &order));
    if (order < 0) {
        st = fail(&r, OMX_E_RANGE, "negative order_max");
        goto done;
    }
    tmp.order_max = order;
    /* Native atv[0..TCpyCell][4] has an unspecified first double
     * (OpenMX may write a raw pointer value there).  Only xyz are
     * physical; preserve them for the redundant cell-vector gate. */
    TRY(alloc(&r, (void **)&cell_vectors, tmp.n_cell + 1,
              sizeof(*cell_vectors)));
    for (c = 0; c <= tmp.n_cell; ++c) {
        TRY(skip(&r, sizeof(double)));
        for (j = 0; j < 3; ++j)
            TRY(f64(&r, &cell_vectors[c][j]));
    }
    TRY(alloc(&r, (void **)&tmp.translations, tmp.n_cell + 1,
              sizeof(*tmp.translations)));
    for (c = 0; c <= tmp.n_cell; ++c) {
        int32_t ignored;
        TRY(i32(&r, &ignored));
        for (j = 0; j < 3; ++j)
            TRY(i32(&r, &tmp.translations[c][j]));
    }
    TRY(alloc(&r, (void **)&tmp.ao_per_atom, tmp.n_atom,
              sizeof(*tmp.ao_per_atom)));
    TRY(alloc(&r, (void **)&tmp.ao_offsets, tmp.n_atom + 1,
              sizeof(*tmp.ao_offsets)));
    TRY(alloc(&r, (void **)&fnan, tmp.n_atom, sizeof(*fnan)));
    TRY(alloc(&r, (void **)&link_offsets, tmp.n_atom + 1,
              sizeof(*link_offsets)));
    for (a = 0; a < tmp.n_atom; ++a) {
        int32_t n;
        TRY(i32(&r, &n));
        if (n <= 0 || tmp.ao_offsets[a] > SIZE_MAX - (size_t)n) {
            st = fail(&r, OMX_E_RANGE, "invalid AO count");
            goto done;
        }
        tmp.ao_per_atom[a] = (size_t)n;
        tmp.ao_offsets[a + 1] = tmp.ao_offsets[a] + (size_t)n;
    }
    tmp.n_ao = tmp.ao_offsets[tmp.n_atom];
    for (a = 0; a < tmp.n_atom; ++a) {
        TRY(i32(&r, &fnan[a]));
        if (fnan[a] < 0 || nlinks >= SIZE_MAX - (size_t)fnan[a] - 1) {
            st = fail(&r, OMX_E_RANGE, "invalid neighbor count");
            goto done;
        }
        nlinks += (size_t)fnan[a] + 1;
        link_offsets[a + 1] = nlinks;
    }
    TRY(alloc(&r, (void **)&neighbors, nlinks, sizeof(*neighbors)));
    TRY(alloc(&r, (void **)&cells, nlinks, sizeof(*cells)));
    for (i = 0; i < nlinks; ++i) TRY(i32(&r, &neighbors[i]));
    for (i = 0; i < nlinks; ++i) TRY(i32(&r, &cells[i]));
    /* OpenMX natn[ct_AN][0] is the central atom and ncn=0. */
    for (a = 0; a < tmp.n_atom; ++a)
        if (neighbors[link_offsets[a]] != (int32_t)(a + 1) ||
            cells[link_offsets[a]] != 0) {
            st = fail(&r, OMX_E_RANGE,
                      "SCFOUT first neighbor must be the on-site cell");
            goto done;
        }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 4; ++j) {
            TRY(f64(&r, &value));
            if (j) tmp.direct_bohr[i][j - 1] = value;
        }
    st = reciprocal((const double (*)[3])tmp.direct_bohr,
                    tmp.reciprocal_inv_bohr);
    if (st != OMX_OK) {
        st = fail(&r, st, "invalid lattice geometry");
        goto done;
    }
    /* atv[Rn][xyz] must equal the integer translation in atv_ijk[Rn]
     * applied to the same three direct vectors. */
    for (c = 0; c <= tmp.n_cell; ++c)
        for (j = 0; j < 3; ++j) {
            double expected = 0.0;
            for (i = 0; i < 3; ++i)
                expected += (double)tmp.translations[c][i] *
                            tmp.direct_bohr[i][j];
            if (!isfinite(expected) ||
                fabs(cell_vectors[c][j] - expected) >
                    2e-8 * (1.0 + fabs(expected))) {
                st = fail(&r, OMX_E_GEOMETRY,
                          "SCFOUT atv and atv_ijk translation mismatch");
                goto done;
            }
        }
    /* Official read_scfout.c stores rtv[1..3][0..3], with the first
     * double of each row being an unused/unspecified slot.  Validate
     * the three reciprocal components against tv rather than trusting
     * a second, potentially mismatched lattice from the same binary. */
    for (i = 0; i < 3; ++i) {
        TRY(skip(&r, sizeof(double)));
        for (j = 0; j < 3; ++j) {
            double actual, expected = tmp.reciprocal_inv_bohr[i][j];
            TRY(f64(&r, &actual));
            if (fabs(actual - expected) > 2e-8 * (1.0 + fabs(expected))) {
                st = fail(&r, OMX_E_GEOMETRY,
                          "SCFOUT stored reciprocal vectors disagree with direct lattice");
                goto done;
            }
        }
    }
    TRY(alloc(&r, (void **)&tmp.positions_bohr, tmp.n_atom,
              sizeof(*tmp.positions_bohr)));
    for (a = 0; a < tmp.n_atom; ++a)
        for (j = 0; j < 4; ++j) {
            TRY(f64(&r, &value));
            if (j) tmp.positions_bohr[a][j - 1] = value;
        }
    TRY(alloc(&r, (void **)&tmp.blocks, nlinks, sizeof(*tmp.blocks)));
    tmp.n_block = nlinks;
    for (a = 0; a < tmp.n_atom; ++a)
        for (i = link_offsets[a]; i < link_offsets[a+1]; ++i) {
            size_t target, count;
            OMXInputHSBlock *block = &tmp.blocks[i];
            if (neighbors[i] <= 0 || (size_t)neighbors[i] > tmp.n_atom ||
                cells[i] < 0 || (size_t)cells[i] > tmp.n_cell) {
                st = fail(&r, OMX_E_RANGE, "neighbor/cell index out of bounds");
                goto done;
            }
            target = (size_t)neighbors[i] - 1;
            TRY(omx_checked_multiply(tmp.ao_per_atom[a],
                                     tmp.ao_per_atom[target], &count));
            if (coeff > SIZE_MAX - count) {
                st = fail(&r, OMX_E_OVERFLOW, "H/S coefficient size overflow");
                goto done;
            }
            block->atom = a;
            block->neighbor = target;
            block->translation = (size_t)cells[i];
            block->rows = tmp.ao_per_atom[a];
            block->cols = tmp.ao_per_atom[target];
            block->offset = coeff;
            coeff += count;
        }
    if (coeff == 0) {
        st = fail(&r, OMX_E_RANGE, "no Hamiltonian blocks");
        goto done;
    }
    tmp.n_coeff = coeff;
    TRY(alloc(&r, (void **)&tmp.h, coeff, sizeof(*tmp.h)));
    TRY(alloc(&r, (void **)&tmp.s, coeff, sizeof(*tmp.s)));
    for (i = 0; i < coeff; ++i) TRY(f64(&r, &tmp.h[i]));
    for (i = 0; i < coeff; ++i) TRY(f64(&r, &tmp.s[i]));
    {
        size_t tail_count, tail_bytes, tail_factor;
        TRY(omx_checked_multiply((size_t)order, 3, &tail_factor));
        if (tail_factor > SIZE_MAX - 6) {
            st = fail(&r, OMX_E_OVERFLOW, "SCFOUT tail size overflow");
            goto done;
        }
        tail_factor += 6;
        TRY(omx_checked_multiply(coeff, tail_factor, &tail_count));
        TRY(omx_checked_multiply(tail_count, 8, &tail_bytes));
        if (tail_bytes > r.total_bytes - r.bytes_read) {
            st = fail(&r, OMX_E_RANGE, "truncated SCFOUT operator matrix tail");
            goto done;
        }
        /* Official read_scfout.c stores OLPpo (3*order_max), OLPmo (3),
         * DM (1) and iDM (2) real-double blocks for spin=0.  Read every
         * value to reject NaN/Inf; physical interpretation is downstream. */
        for (i = 0; i < tail_count; ++i)
            TRY(f64(&r, &value));
    }
    TRY(i32(&r, &solver));
    tmp.solver = solver;
    for (i = 0; i < 10; ++i) {
        TRY(f64(&r, &value));
        if (i == 0) tmp.chemical_potential_ha = value;
    }
    TRY(i32(&r, &embedded));
    if (embedded < 0 || (source_dat && embedded == 0)) {
        st = fail(&r, OMX_E_RANGE, "invalid or absent embedded input");
        goto done;
    }
    if (source_dat) {
        source_file = fopen(source_dat, "rb");
        if (!source_file) {
            st = fail(&r, OMX_E_RANGE, "cannot open source .dat for byte comparison");
            goto done;
        }
    }
    {
        size_t tail, line_index;
        unsigned char record[256];
        TRY(omx_checked_multiply((size_t)embedded, sizeof(record), &tail));
        if (tail > r.total_bytes - r.bytes_read) {
            st = fail(&r, OMX_E_RANGE,
                      "truncated embedded OpenMX input records");
            goto done;
        }
        /* Official read_scfout.c reads MAX_LINE_SIZE=256 bytes/line and
         * prints each record using %s. Require a terminating NUL in each
         * record; do not require any padding bytes after that NUL to be
         * printable or initialized. */
        for (line_index = 0; line_index < (size_t)embedded; ++line_index) {
            const unsigned char *end;
            size_t n;
            unsigned char source_chunk[sizeof(record)];
            TRY(bytes(&r, record, sizeof(record)));
            end = (const unsigned char *)memchr(record, 0, sizeof(record));
            if (!end) {
                st = fail(&r, OMX_E_RANGE,
                          "nonterminated embedded OpenMX input line");
                goto done;
            }
            n = (size_t)(end - record);
            if (n > SIZE_MAX - tmp.n_embedded_input_bytes) {
                st = fail(&r, OMX_E_OVERFLOW, "embedded source text byte overflow");
                goto done;
            }
            tmp.n_embedded_input_bytes += n;
            /* Compare every source byte, including whitespace, comments,
             * newlines and unknown settings; ignore only unspecified native
             * padding following the first NUL in each 256-byte record. */
            if (source_file &&
                (fread(source_chunk, 1, n, source_file) != n ||
                 memcmp(record, source_chunk, n) != 0)) {
                st = fail(&r, OMX_E_RANGE,
                          "SCFOUT embedded input differs from source .dat bytes");
                goto done;
            }
        }
        if (source_file &&
            (fgetc(source_file) != EOF || ferror(source_file))) {
            st = fail(&r, OMX_E_RANGE,
                      "source .dat contains bytes beyond embedded input");
            goto done;
        }
        tmp.n_embedded_input_lines = (size_t)embedded;
    }
    if (r.bytes_read != r.total_bytes) {
        st = fail(&r, OMX_E_RANGE, "unexpected trailing bytes");
        goto done;
    }
    *out = tmp;
    memset(&tmp, 0, sizeof(tmp));
    st = OMX_OK;
#undef TRY
done:
    free(neighbors);
    free(cell_vectors);
    free(cells);
    free(fnan);
    free(link_offsets);
    omx_scfout_free(&tmp);
    if (source_file && fclose(source_file) != 0 && st == OMX_OK) {
        omx_scfout_free(out);
        st = fail(&r, OMX_E_RANGE, "source .dat close error");
    }
    if (fclose(r.f) != 0 && st == OMX_OK) {
        omx_scfout_free(out);
        st = fail(&r, OMX_E_RANGE, "file close error");
    }
    return st;
}


OMXStatus omx_scfout_read_v3(const char *path, OMXInputSCFOUT *out,
                            char *error, size_t error_cap)
{
    return scfout_read_internal(path, NULL, out, error, error_cap);
}

OMXStatus omx_scfout_read_v3_verify_source(
    const char *path, const char *source_dat, OMXInputSCFOUT *out,
    char *error, size_t error_cap)
{
    BinaryReader r = {NULL, error, error_cap, 0, 0};
    if (!source_dat) {
        if (out) memset(out, 0, sizeof(*out));
        if (error && error_cap) error[0] = 0;
        return fail(&r, OMX_E_NULL, "null .dat source path");
    }
    return scfout_read_internal(path, source_dat, out, error, error_cap);
}
