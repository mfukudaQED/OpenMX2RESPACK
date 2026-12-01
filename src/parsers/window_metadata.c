/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_window.h"

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    size_t k_index;
    OMXBandWindow window;
} WindowEntry;

typedef struct {
    const char *base, *p, *end;
    char *error;
    size_t cap;
} Reader;

static OMXStatus fail(Reader *r, OMXStatus code, const char *key,
                      const char *message)
{
    if (r->error && r->cap)
        (void)snprintf(r->error, r->cap,
                       "CWF metadata: %s: %s at byte %zu",
                       key, message, (size_t)(r->p - r->base));
    return code;
}

static void ws(Reader *r)
{
    while (r->p < r->end &&
           (*r->p == ' ' || *r->p == '\r' ||
            *r->p == '\n' || *r->p == '\t')) ++r->p;
}

static int take(Reader *r, char ch)
{
    ws(r);
    if (r->p >= r->end || *r->p != ch) return 0;
    ++r->p;
    return 1;
}

static OMXStatus key(Reader *r, char name[64])
{
    size_t n = 0;
    if (!take(r, '"')) return fail(r, OMX_E_RANGE, "key", "expected quote");
    while (r->p < r->end && *r->p != '"') {
        unsigned char ch = (unsigned char)*r->p++;
        if (!(isalnum(ch) || ch == '_') || n >= 63)
            return fail(r, OMX_E_UNSUPPORTED, "key",
                        "unknown/escaped metadata key");
        name[n++] = (char)ch;
    }
    if (!take(r, '"') || n == 0)
        return fail(r, OMX_E_RANGE, "key", "unterminated name");
    name[n] = 0;
    if (!take(r, ':')) return fail(r, OMX_E_RANGE, name, "missing colon");
    return OMX_OK;
}

static OMXStatus uint_value(Reader *r, const char *name, size_t *v)
{
    size_t n = 0;
    ws(r);
    if (r->p >= r->end || !isdigit((unsigned char)*r->p))
        return fail(r, OMX_E_RANGE, name, "expected unsigned integer");
    if (*r->p == '0' && r->p + 1 < r->end &&
        isdigit((unsigned char)r->p[1]))
        return fail(r, OMX_E_RANGE, name, "leading zero");
    while (r->p < r->end && isdigit((unsigned char)*r->p)) {
        size_t digit = (size_t)(*r->p++ - '0');
        if (n > (SIZE_MAX - digit) / 10)
            return fail(r, OMX_E_OVERFLOW, name, "integer overflow");
        n = n * 10 + digit;
    }
    if (r->p < r->end && *r->p != ',' && *r->p != ']' &&
        *r->p != '}' && !isspace((unsigned char)*r->p))
        return fail(r, OMX_E_RANGE, name, "noninteger value");
    *v = n;
    return OMX_OK;
}

static OMXStatus window_entry(Reader *r, WindowEntry *entry)
{
    unsigned bits = 0;
    if (!take(r, '{')) return fail(r, OMX_E_RANGE,
                                  "window", "expected object");
    for (;;) {
        char name[64];
        OMXStatus st = key(r, name);
        unsigned bit;
        size_t *dest;
        if (st != OMX_OK) return st;
        if (!strcmp(name, "k_index")) { bit = 1; dest = &entry->k_index; }
        else if (!strcmp(name, "band_start")) {
            bit = 2; dest = &entry->window.band_start;
        } else if (!strcmp(name, "n_window_band")) {
            bit = 4; dest = &entry->window.n_window_band;
        } else return fail(r, OMX_E_UNSUPPORTED, name, "unknown window field");
        if (bits & bit) return fail(r, OMX_E_DUPLICATE, name, "duplicate key");
        bits |= bit;
        st = uint_value(r, name, dest);
        if (st != OMX_OK) return st;
        if (take(r, '}')) break;
        if (!take(r, ',')) return fail(r, OMX_E_RANGE,
                                      "window", "missing comma or end");
    }
    if (bits != 7) return fail(r, OMX_E_RANGE,
                               "window", "missing required field");
    return OMX_OK;
}

static OMXStatus windows(Reader *r, WindowEntry **entries, size_t *count)
{
    size_t cap = 0;
    if (!take(r, '[')) return fail(r, OMX_E_RANGE,
                                  "windows", "expected array");
    if (take(r, ']')) return fail(r, OMX_E_RANGE, "windows", "empty array");
    for (;;) {
        WindowEntry row = {0};
        WindowEntry *new_rows;
        OMXStatus st = window_entry(r, &row);
        if (st != OMX_OK) return st;
        if (*count == cap) {
            size_t next = cap ? cap * 2 : 8;
            if (next < cap || next > SIZE_MAX / sizeof(row))
                return fail(r, OMX_E_OVERFLOW,
                            "windows", "array size overflow");
            new_rows = (WindowEntry *)realloc(
                *entries, next * sizeof(row));
            if (!new_rows) return fail(r, OMX_E_MEMORY,
                                       "windows", "allocation");
            *entries = new_rows;
            cap = next;
        }
        (*entries)[(*count)++] = row;
        if (take(r, ']')) return OMX_OK;
        if (!take(r, ',')) return fail(r, OMX_E_RANGE,
                                      "windows", "missing comma/end");
    }
}

void omx_window_metadata_free(OMXWindowMetadata *meta)
{
    if (!meta) return;
    free(meta->windows);
    memset(meta, 0, sizeof(*meta));
}

OMXStatus omx_window_metadata_read_json(const char *path,
                                        OMXWindowMetadata *out,
                                        char *error, size_t cap)
{
    static const char *fields[] = {
        "schema_version", "n_source_ks_band", "amn_band_start",
        "n_amn_band", "n_cwf", "n_k", "windows"
    };
    OMXWindowMetadata tmp = {0};
    WindowEntry *rows = NULL;
    unsigned bits = 0;
    size_t nrow = 0, i, len;
    size_t version = 0;
    unsigned char *seen = NULL;
    char *buffer = NULL;
    FILE *f = NULL;
    long flen;
    Reader r = {0};
    OMXStatus st = OMX_E_RANGE;
    if (error && cap) error[0] = 0;
    if (!path || !out) return OMX_E_NULL;
    memset(out, 0, sizeof(*out));
    f = fopen(path, "rb");
    if (!f) {
        if (error && cap) (void)snprintf(error, cap,
                                         "CWF metadata: cannot open file");
        return OMX_E_RANGE;
    }
    if (fseek(f, 0, SEEK_END) != 0 ||
        (flen = ftell(f)) < 0 || flen > 33554432 ||
        fseek(f, 0, SEEK_SET) != 0) {
        st = OMX_E_RANGE;
        goto done;
    }
    len = (size_t)flen;
    buffer = (char *)malloc(len + 1);
    if (!buffer) { st = OMX_E_MEMORY; goto done; }
    if (fread(buffer, 1, len, f) != len || memchr(buffer, 0, len)) {
        st = OMX_E_RANGE;
        goto done;
    }
    buffer[len] = 0;
    r.base = r.p = buffer;
    r.end = buffer + len;
    r.error = error;
    r.cap = cap;
    if (!take(&r, '{')) {
        st = fail(&r, OMX_E_RANGE, "root", "expected object");
        goto done;
    }
    for (;;) {
        char name[64];
        size_t j;
        st = key(&r, name);
        if (st != OMX_OK) goto done;
        for (j = 0; j < 7; ++j)
            if (!strcmp(name, fields[j])) break;
        if (j == 7) {
            st = fail(&r, OMX_E_UNSUPPORTED, name, "unknown field");
            goto done;
        }
        if (bits & (1u << j)) {
            st = fail(&r, OMX_E_DUPLICATE, name, "duplicate field");
            goto done;
        }
        bits |= 1u << j;
        if (j == 6) st = windows(&r, &rows, &nrow);
        else {
            size_t *dest;
            switch (j) {
            case 0: dest = &version; break;
            case 1: dest = &tmp.n_source_ks_band; break;
            case 2: dest = &tmp.amn_band_start; break;
            case 3: dest = &tmp.n_amn_band; break;
            case 4: dest = &tmp.n_cwf; break;
            default: dest = &tmp.n_k; break;
            }
            st = uint_value(&r, name, dest);
        }
        if (st != OMX_OK) goto done;
        if (take(&r, '}')) break;
        if (!take(&r, ',')) {
            st = fail(&r, OMX_E_RANGE, "root", "missing comma/end");
            goto done;
        }
    }
    ws(&r);
    if (r.p != r.end || bits != 127 || version != 1 ||
        tmp.n_source_ks_band == 0 || tmp.n_amn_band == 0 ||
        tmp.n_cwf == 0 || tmp.n_cwf > tmp.n_amn_band ||
        tmp.n_k == 0 || nrow != tmp.n_k ||
        tmp.amn_band_start > tmp.n_source_ks_band ||
        tmp.n_amn_band > tmp.n_source_ks_band - tmp.amn_band_start) {
        st = fail(&r, OMX_E_RANGE, "root",
                  "invalid version/dimensions/incomplete metadata");
        goto done;
    }
    if (tmp.n_k > SIZE_MAX / sizeof(*tmp.windows)) {
        st = fail(&r, OMX_E_OVERFLOW, "windows", "size overflow");
        goto done;
    }
    tmp.windows = (OMXBandWindow *)calloc(tmp.n_k, sizeof(*tmp.windows));
    seen = (unsigned char *)calloc(tmp.n_k, 1);
    if (!tmp.windows || !seen) {
        st = fail(&r, OMX_E_MEMORY, "windows", "allocation");
        goto done;
    }
    for (i = 0; i < nrow; ++i) {
        size_t k = rows[i].k_index;
        OMXBandWindow w = rows[i].window;
        if (k >= tmp.n_k || w.band_start < tmp.amn_band_start ||
            w.band_start > tmp.n_source_ks_band ||
            w.n_window_band < tmp.n_cwf ||
            w.n_window_band >
              tmp.amn_band_start + tmp.n_amn_band - w.band_start) {
            st = fail(&r, OMX_E_RANGE, "windows",
                      "k index or per-k KS window out of range");
            goto done;
        }
        if (seen[k]) {
            st = fail(&r, OMX_E_DUPLICATE, "windows", "duplicate k index");
            goto done;
        }
        seen[k] = 1;
        tmp.windows[k] = w;
    }
    *out = tmp;
    memset(&tmp, 0, sizeof(tmp));
    st = OMX_OK;
done:
    free(seen);
    free(rows);
    free(buffer);
    omx_window_metadata_free(&tmp);
    if (fclose(f) != 0 && st == OMX_OK) {
        omx_window_metadata_free(out);
        st = OMX_E_RANGE;
    }
    if (st != OMX_OK && error && cap && error[0] == 0)
        (void)snprintf(error, cap, "CWF metadata: unreadable/invalid source");
    return st;
}

OMXStatus omx_window_metadata_validate(const OMXWindowMetadata *meta,
                                       const OMXInputCWF *cwf,
                                       const OMXInputSCFOUT *scf,
                                       char *error, size_t cap)
{
    size_t k;
    if (!meta || !cwf || !scf) return OMX_E_NULL;
    if (!meta->windows ||
        meta->n_k != cwf->n_k || meta->n_amn_band != cwf->n_band ||
        meta->n_cwf != cwf->n_cwf || meta->n_source_ks_band > scf->n_ao) {
        if (error && cap)
            (void)snprintf(error, cap,
                           "CWF metadata: source/AMN/EIG/WIN/SCFOUT dimensions disagree");
        return OMX_E_RANGE;
    }
    for (k = 0; k < meta->n_k; ++k) {
        const OMXBandWindow *w = &meta->windows[k];
        if (w->band_start < meta->amn_band_start ||
            w->band_start > meta->n_source_ks_band ||
            w->n_window_band < meta->n_cwf ||
            w->n_window_band >
              meta->amn_band_start + meta->n_amn_band - w->band_start) {
            if (error && cap)
                (void)snprintf(error, cap,
                               "CWF metadata: inconsistent per-k window");
            return OMX_E_RANGE;
        }
    }
    return OMX_OK;
}
