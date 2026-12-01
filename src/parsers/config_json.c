/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_config.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct JsonField JsonField;
typedef enum { J_STRING, J_FIXED, J_INT_TWO, J_POS_INT, J_POS_DOUBLE,
               J_FALSE, J_TRUE, J_NULL_OR_INT, J_OBJECT } JsonKind;
struct JsonField {
    const char *name;
    JsonKind kind;
    size_t offset;
    const char *fixed;
    const JsonField *children;
    size_t n_children;
    int required;
};
typedef struct {
    const char *p, *end;
    char *error;
    size_t error_cap;
    size_t offset;
} JsonCursor;

static OMXStatus fail(JsonCursor *c, OMXStatus code, const char *field,
                      const char *why)
{
    if (c->error && c->error_cap)
        (void)snprintf(c->error, c->error_cap,
                       "JSON config: %s: %s (offset %zu)",
                       field, why, (size_t)(c->p - (c->end - c->offset)));
    return code;
}
static void skip_ws(JsonCursor *c)
{
    while (c->p < c->end &&
           (*c->p == ' ' || *c->p == '\t' ||
            *c->p == '\n' || *c->p == '\r')) ++c->p;
}
static int consume(JsonCursor *c, char expected)
{
    skip_ws(c);
    if (c->p >= c->end || *c->p != expected) return 0;
    ++c->p;
    return 1;
}
static int utf8_valid(const unsigned char *s, size_t n)
{
    size_t i = 0;
    while (i < n) {
        uint32_t cp;
        size_t m, j;
        unsigned char ch = s[i];
        if (ch < 0x80) { ++i; continue; }
        if (ch >= 0xc2 && ch <= 0xdf) { cp = ch & 0x1f; m = 2; }
        else if (ch >= 0xe0 && ch <= 0xef) { cp = ch & 0x0f; m = 3; }
        else if (ch >= 0xf0 && ch <= 0xf4) { cp = ch & 0x07; m = 4; }
        else return 0;
        if (i + m > n) return 0;
        for (j = 1; j < m; ++j) {
            if ((s[i+j] & 0xc0) != 0x80) return 0;
            cp = (cp << 6) | (s[i+j] & 0x3f);
        }
        if ((m == 2 && cp < 0x80) || (m == 3 && cp < 0x800) ||
            (m == 4 && cp < 0x10000) || cp > 0x10ffff ||
            (cp >= 0xd800 && cp <= 0xdfff)) return 0;
        i += m;
    }
    return 1;
}
static int hex4(JsonCursor *c, uint32_t *out)
{
    size_t i;
    uint32_t v = 0;
    if ((size_t)(c->end - c->p) < 4) return 0;
    for (i = 0; i < 4; ++i) {
        int h;
        unsigned char ch = (unsigned char)*c->p++;
        if (ch >= '0' && ch <= '9') h = ch - '0';
        else if (ch >= 'a' && ch <= 'f') h = ch - 'a' + 10;
        else if (ch >= 'A' && ch <= 'F') h = ch - 'A' + 10;
        else return 0;
        v = (v << 4) | (uint32_t)h;
    }
    *out = v;
    return 1;
}
static int put_cp(char *out, size_t *n, uint32_t cp)
{
    if (cp == 0 || cp > 0x10ffff ||
        (cp >= 0xd800 && cp <= 0xdfff)) return 0;
    if (cp < 0x80) out[(*n)++] = (char)cp;
    else if (cp < 0x800) {
        out[(*n)++] = (char)(0xc0 | (cp >> 6));
        out[(*n)++] = (char)(0x80 | (cp & 0x3f));
    } else if (cp < 0x10000) {
        out[(*n)++] = (char)(0xe0 | (cp >> 12));
        out[(*n)++] = (char)(0x80 | ((cp >> 6) & 0x3f));
        out[(*n)++] = (char)(0x80 | (cp & 0x3f));
    } else {
        out[(*n)++] = (char)(0xf0 | (cp >> 18));
        out[(*n)++] = (char)(0x80 | ((cp >> 12) & 0x3f));
        out[(*n)++] = (char)(0x80 | ((cp >> 6) & 0x3f));
        out[(*n)++] = (char)(0x80 | (cp & 0x3f));
    }
    return 1;
}
static OMXStatus string(JsonCursor *c, char **output, const char *key)
{
    size_t n = 0, limit;
    char *out;
    if (!consume(c, '"'))
        return fail(c, OMX_E_RANGE, key, "expected JSON string");
    limit = (size_t)(c->end - c->p);
    if (limit == SIZE_MAX)
        return fail(c, OMX_E_OVERFLOW, key, "string size overflow");
    out = (char *)malloc(limit + 1);
    if (!out) return fail(c, OMX_E_MEMORY, key, "string allocation");
    while (c->p < c->end && *c->p != '"') {
        unsigned char ch = (unsigned char)*c->p++;
        if (ch < 0x20) goto invalid;
        if (ch == '\\') {
            uint32_t cp, next;
            if (c->p >= c->end) goto invalid;
            ch = (unsigned char)*c->p++;
            switch (ch) {
            case '"': out[n++] = '"'; break;
            case '\\': out[n++] = '\\'; break;
            case '/': out[n++] = '/'; break;
            case 'b': out[n++] = '\b'; break;
            case 'f': out[n++] = '\f'; break;
            case 'n': out[n++] = '\n'; break;
            case 'r': out[n++] = '\r'; break;
            case 't': out[n++] = '\t'; break;
            case 'u':
                if (!hex4(c, &cp)) goto invalid;
                if (cp >= 0xd800 && cp <= 0xdbff) {
                    if ((size_t)(c->end - c->p) < 2 ||
                        c->p[0] != '\\' || c->p[1] != 'u') goto invalid;
                    c->p += 2;
                    if (!hex4(c, &next) ||
                        next < 0xdc00 || next > 0xdfff) goto invalid;
                    cp = 0x10000 + ((cp - 0xd800) << 10) + next - 0xdc00;
                }
                if (!put_cp(out, &n, cp)) goto invalid;
                break;
            default: goto invalid;
            }
        } else out[n++] = (char)ch;
    }
    if (c->p >= c->end || !utf8_valid((const unsigned char *)out, n))
        goto invalid;
    ++c->p;
    out[n] = 0;
    *output = out;
    return OMX_OK;
invalid:
    free(out);
    return fail(c, OMX_E_RANGE, key, "invalid UTF-8 or JSON escape");
}
static int keyword(JsonCursor *c, const char *s)
{
    size_t n = strlen(s);
    skip_ws(c);
    if ((size_t)(c->end - c->p) < n || memcmp(c->p, s, n))
        return 0;
    c->p += n;
    return 1;
}
static int number_token(JsonCursor *c, const char **start, size_t *n)
{
    const char *p;
    skip_ws(c);
    p = c->p;
    if (p < c->end && *p == '-') ++p;
    if (p >= c->end) return 0;
    if (*p == '0') ++p;
    else {
        if (*p < '1' || *p > '9') return 0;
        do { ++p; } while (p < c->end && isdigit((unsigned char)*p));
    }
    if (p < c->end && *p == '.') {
        ++p;
        if (p >= c->end || !isdigit((unsigned char)*p)) return 0;
        do { ++p; } while (p < c->end && isdigit((unsigned char)*p));
    }
    if (p < c->end && (*p == 'e' || *p == 'E')) {
        ++p;
        if (p < c->end && (*p == '+' || *p == '-')) ++p;
        if (p >= c->end || !isdigit((unsigned char)*p)) return 0;
        do { ++p; } while (p < c->end && isdigit((unsigned char)*p));
    }
    if (p < c->end && !strchr(" \t\r\n,}", *p)) return 0;
    *start = c->p;
    *n = (size_t)(p - c->p);
    c->p = p;
    return 1;
}
static OMXStatus object(JsonCursor *c, const JsonField *fields, size_t count,
                        void *dest, const char *section)
{
    uint64_t seen = 0;
    size_t j;
    if (count > 63) return fail(c, OMX_E_OVERFLOW, section, "schema too wide");
    if (!consume(c, '{')) return fail(c, OMX_E_RANGE, section, "expected object");
    skip_ws(c);
    if (!consume(c, '}')) {
        for (;;) {
            char *name = NULL;
            int found = 0;
            OMXStatus st = string(c, &name, section);
            if (st != OMX_OK) return st;
            for (j = 0; j < count; ++j) {
                if (!strcmp(name, fields[j].name)) {
                    found = 1;
                    break;
                }
            }
            if (!found) {
                st = fail(c, OMX_E_UNSUPPORTED, name, "unknown key");
                free(name);
                return st;
            }
            free(name);
            if (seen & ((uint64_t)1 << j))
                return fail(c, OMX_E_DUPLICATE, fields[j].name, "duplicate key");
            seen |= (uint64_t)1 << j;
            if (!consume(c, ':'))
                return fail(c, OMX_E_RANGE, fields[j].name, "missing ':'");
            {
                const JsonField *f = &fields[j];
                unsigned char *ptr = (unsigned char *)dest + f->offset;
                const char *num;
                size_t n;
                switch (f->kind) {
                case J_OBJECT:
                    st = object(c, f->children, f->n_children,
                                ptr, f->name);
                    break;
                case J_STRING:
                case J_FIXED: {
                    char *s = NULL;
                    st = string(c, &s, f->name);
                    if (st == OMX_OK && (!s[0] ||
                        (f->kind == J_FIXED && strcmp(s, f->fixed) != 0))) {
                        st = fail(c, OMX_E_UNSUPPORTED, f->name,
                                  "empty/unsupported string value");
                    }
                    if (st == OMX_OK) *(char **)ptr = s;
                    else free(s);
                    break;
                }
                case J_TRUE:
                    st = keyword(c, "true") ? OMX_OK :
                         fail(c, OMX_E_RANGE, f->name, "must be true");
                    if (st == OMX_OK) *(int *)ptr = 1;
                    break;
                case J_FALSE:
                    st = keyword(c, "false") ? OMX_OK :
                         fail(c, OMX_E_RANGE, f->name, "must be false");
                    if (st == OMX_OK) *(int *)ptr = 0;
                    break;
                case J_NULL_OR_INT:
                case J_POS_INT:
                case J_INT_TWO: {
                    if (f->kind == J_NULL_OR_INT && keyword(c, "null")) {
                        *(size_t *)ptr = 0;
                        st = OMX_OK;
                        break;
                    }
                    size_t value = 0, q;
                    if (!number_token(c, &num, &n)) {
                        st = fail(c, OMX_E_RANGE, f->name, "invalid integer");
                        break;
                    }
                    for (q = 0; q < n; ++q) {
                        unsigned char digit = (unsigned char)num[q];
                        if (!isdigit(digit) || value > (SIZE_MAX - (digit - '0')) / 10)
                            break;
                        value = value * 10 + (digit - '0');
                    }
                    if (q != n || value == 0 ||
                        (f->kind == J_INT_TWO && value != 2)) {
                        st = fail(c, OMX_E_RANGE, f->name, "invalid positive integer");
                        break;
                    }
                    if (f->kind == J_INT_TWO) *(int *)ptr = 2;
                    else *(size_t *)ptr = value;
                    st = OMX_OK;
                    break;
                }
                case J_POS_DOUBLE: {
                    char *end;
                    double value;
                    if (!number_token(c, &num, &n)) {
                        st = fail(c, OMX_E_RANGE, f->name, "invalid number");
                        break;
                    }
                    errno = 0;
                    value = strtod(num, &end);
                    if (end != num + n || !isfinite(value) ||
                        value <= 0 || errno == ERANGE) {
                        st = fail(c, OMX_E_RANGE, f->name,
                                  "must be finite positive float");
                        break;
                    }
                    *(double *)ptr = value;
                    st = OMX_OK;
                    break;
                }
                }
                if (st != OMX_OK) return st;
            }
            skip_ws(c);
            if (consume(c, '}')) break;
            if (!consume(c, ','))
                return fail(c, OMX_E_RANGE, section, "missing ',' or '}'");
        }
    }
    for (j = 0; j < count; ++j)
        if (fields[j].required && !(seen & ((uint64_t)1 << j)))
            return fail(c, OMX_E_RANGE, fields[j].name, "missing required key");
    return OMX_OK;
}

#define FLD(T, member, kind) {#member, kind, offsetof(T, member), NULL, NULL, 0, 1}
#define FIX(T, member, lit) {#member, J_FIXED, offsetof(T, member), lit, NULL, 0, 1}
#define CHILD(T, member, children) {#member, J_OBJECT, offsetof(T, member), NULL, children, sizeof(children)/sizeof(children[0]), 1}

static const JsonField input_fields[] = {
    FLD(OMXConfigInput, openmx_input, J_STRING),
    FLD(OMXConfigInput, scfout, J_STRING),
    FLD(OMXConfigInput, pao_directory, J_STRING),
    FLD(OMXConfigInput, cwf_amn, J_STRING),
    FLD(OMXConfigInput, cwf_eig, J_STRING),
    FLD(OMXConfigInput, cwf_win, J_STRING),
    FLD(OMXConfigInput, cwf_metadata, J_STRING)
};
static const JsonField k_fields[] = {
    FIX(OMXConfigKPoints, mode, "official_irreducible_and_full_mapping"),
    FLD(OMXConfigKPoints, k_list_source, J_STRING),
    FLD(OMXConfigKPoints, symmetry_source, J_STRING)
};
static const JsonField wfn_fields[] = {
    FIX(OMXConfigWfn, ks_band_selection, "all_required_by_respack"),
    FLD(OMXConfigWfn, pw_cutoff_ha, J_POS_DOUBLE),
    FIX(OMXConfigWfn, g_order, "canonical_official_respack")
};
static const JsonField parallel_fields[] = {
    FIX(OMXConfigParallel, mpi_work_domain, "irreducible_k"),
    FIX(OMXConfigParallel, omp_work_domain, "g_tiles"),
    FLD(OMXConfigParallel, tile_rows, J_POS_INT),
    {"memory_limit_mib_per_rank", J_NULL_OR_INT,
     offsetof(OMXConfigParallel, memory_limit_mib_per_rank),
     NULL, NULL, 0, 0}
};
static const JsonField output_fields[] = {
    FLD(OMXConfigOutput, directory, J_STRING),
    FLD(OMXConfigOutput, overwrite, J_FALSE),
    FLD(OMXConfigOutput, verify_native_reader, J_TRUE)
};
static const JsonField config_fields[] = {
    FLD(OMXConfig, schema_version, J_INT_TWO),
    FIX(OMXConfig, phase, "phase1_openmx_respack"),
    CHILD(OMXConfig, input, input_fields),
    CHILD(OMXConfig, kpoints, k_fields),
    CHILD(OMXConfig, wavefunctions, wfn_fields),
    CHILD(OMXConfig, parallel, parallel_fields),
    CHILD(OMXConfig, output, output_fields)
};

void omx_config_free(OMXConfig *c)
{
    if (!c) return;
    free(c->phase);
    free(c->input.openmx_input);
    free(c->input.scfout);
    free(c->input.pao_directory);
    free(c->input.cwf_amn);
    free(c->input.cwf_eig);
    free(c->input.cwf_win);
    free(c->input.cwf_metadata);
    free(c->kpoints.mode);
    free(c->kpoints.k_list_source);
    free(c->kpoints.symmetry_source);
    free(c->wavefunctions.ks_band_selection);
    free(c->wavefunctions.g_order);
    free(c->parallel.mpi_work_domain);
    free(c->parallel.omp_work_domain);
    free(c->output.directory);
    memset(c, 0, sizeof(*c));
}

static OMXStatus read_config_object(const char *path, void *out,
    const JsonField *fields, size_t n_fields, char *error, size_t cap)
{
    FILE *f;
    char *data;
    long len;
    JsonCursor cursor;
    OMXStatus st;
    if (error && cap) error[0] = 0;
    if (!path || !out) return OMX_E_NULL;
    f = fopen(path, "rb");
    if (!f) {
        if (error && cap) (void)snprintf(error, cap, "JSON config: cannot open");
        return OMX_E_RANGE;
    }
    if (fseek(f, 0, SEEK_END) != 0 ||
        (len = ftell(f)) < 0 || len > 1048576 ||
        fseek(f, 0, SEEK_SET) != 0) {
        (void)fclose(f);
        if (error && cap) (void)snprintf(error, cap,
                                         "JSON config: invalid/oversize file");
        return OMX_E_RANGE;
    }
    data = (char *)malloc((size_t)len + 1);
    if (!data) {
        (void)fclose(f);
        return OMX_E_MEMORY;
    }
    {
        size_t count = fread(data, 1, (size_t)len, f);
        int close_status = fclose(f);
        if (count != (size_t)len || close_status != 0) {
            free(data);
            if (error && cap)
                (void)snprintf(error, cap, "JSON config: I/O error");
            return OMX_E_RANGE;
        }
    }
    data[len] = 0;
    if (!utf8_valid((const unsigned char *)data, (size_t)len) ||
        memchr(data, 0, (size_t)len) != NULL) {
        free(data);
        if (error && cap) (void)snprintf(error, cap,
                                         "JSON config: invalid UTF-8/NUL");
        return OMX_E_RANGE;
    }
    cursor.p = data;
    cursor.end = data + len;
    cursor.error = error;
    cursor.error_cap = cap;
    cursor.offset = (size_t)len;
    st = object(&cursor, fields, n_fields, out, "root");
    skip_ws(&cursor);
    if (st == OMX_OK && cursor.p != cursor.end)
        st = fail(&cursor, OMX_E_RANGE, "root", "trailing characters");
    free(data);
    return st;
}

OMXStatus omx_config_read_json(const char *path, OMXConfig *out,
                               char *error, size_t cap)
{
    OMXConfig tmp = {0};
    OMXStatus st;
    if (!out) return OMX_E_NULL;
    memset(out, 0, sizeof(*out));
    st = read_config_object(path, &tmp, config_fields,
        sizeof(config_fields)/sizeof(config_fields[0]), error, cap);
    if (st == OMX_OK) {
        *out = tmp;
        memset(&tmp, 0, sizeof(tmp));
    }
    omx_config_free(&tmp);
    return st;
}

/* The public configuration deliberately has no verification options. */
#define PF(member, kind) {#member, kind, offsetof(OMXProductionInput, files.member), NULL, NULL, 0, 1}
#define OPT(T, member, kind) {#member, kind, offsetof(T, member), NULL, NULL, 0, 0}
static const JsonField production_input_fields[] = {
    PF(openmx_input,J_STRING), PF(scfout,J_STRING),
    PF(pao_directory,J_STRING), PF(cwf_amn,J_STRING),
    PF(cwf_eig,J_STRING), PF(cwf_win,J_STRING),
    {"cwf_metadata", J_STRING, offsetof(OMXProductionInput,files.cwf_metadata), NULL,NULL,0,0},
    FLD(OMXProductionInput, openmx_output, J_STRING),
    OPT(OMXProductionInput, source_index, J_STRING),
    OPT(OMXProductionInput, openmx_stdout, J_STRING),
    OPT(OMXProductionInput, cwf_mmn, J_STRING),
    OPT(OMXProductionInput, ao_linear_guides, J_STRING)
};
static const JsonField production_symmetry_fields[] = {
    FLD(OMXProductionSymmetry, spglib_library, J_STRING),
    OPT(OMXProductionSymmetry, mode, J_STRING),
    OPT(OMXProductionSymmetry, symprec_bohr, J_POS_DOUBLE),
    OPT(OMXProductionSymmetry, time_reversal, J_TRUE)
};
static const JsonField production_wfn_fields[] = {
    FLD(OMXProductionWfn, ks_solver, J_STRING),
    FLD(OMXProductionWfn, center_definition, J_STRING),
    FLD(OMXProductionWfn, pw_cutoff_ry, J_POS_DOUBLE)
};
static const JsonField production_parallel_fields[] = {
    OPT(OMXConfigParallel, tile_rows, J_POS_INT),
    OPT(OMXConfigParallel, memory_limit_mib_per_rank, J_POS_INT)
};
static const JsonField production_output_fields[] = {
    FLD(OMXConfigOutput, directory, J_STRING)
};
static const JsonField production_fields[] = {
    CHILD(OMXProductionConfig, input, production_input_fields),
    CHILD(OMXProductionConfig, symmetry, production_symmetry_fields),
    CHILD(OMXProductionConfig, wavefunctions, production_wfn_fields),
    CHILD(OMXProductionConfig, parallel, production_parallel_fields),
    CHILD(OMXProductionConfig, output, production_output_fields)
};
#undef PF
#undef OPT

void omx_production_config_free(OMXProductionConfig *c)
{
    OMXConfig common = {0};
    if (!c) return;
    common.input = c->input.files;
    common.parallel = c->parallel;
    common.output = c->output;
    omx_config_free(&common);
    free(c->input.openmx_output);
    free(c->input.openmx_stdout);
    free(c->input.source_index);
    free(c->input.cwf_mmn);
    free(c->input.ao_linear_guides);
    free(c->symmetry.mode);
    free(c->symmetry.spglib_library);
    free(c->wavefunctions.ks_solver);
    free(c->wavefunctions.center_definition);
    memset(c, 0, sizeof(*c));
}

OMXStatus omx_production_config_read_json(const char *path,
    OMXProductionConfig *out, char *error, size_t cap)
{
    OMXProductionConfig tmp = {0};
    OMXStatus st;
    if (!out) return OMX_E_NULL;
    memset(out, 0, sizeof(*out));
    tmp.symmetry.symprec_bohr = 1.0e-5;
    tmp.symmetry.time_reversal = 1;
    tmp.parallel.tile_rows = 17;
    tmp.parallel.memory_limit_mib_per_rank = 512;
    st = read_config_object(path, &tmp, production_fields,
        sizeof(production_fields)/sizeof(production_fields[0]), error, cap);
    if(st==OMX_OK && !tmp.symmetry.mode){
        tmp.symmetry.mode=malloc(sizeof("auto"));
        if(!tmp.symmetry.mode)st=OMX_E_MEMORY;
        else memcpy(tmp.symmetry.mode,"auto",sizeof("auto"));
    }
    if(st==OMX_OK && strcmp(tmp.symmetry.mode,"auto") &&
       strcmp(tmp.symmetry.mode,"time_reversal_only") && strcmp(tmp.symmetry.mode,"covariant")){
        if(error && cap)snprintf(error,cap,"symmetry.mode must be auto, time_reversal_only or covariant");
        st=OMX_E_UNSUPPORTED;
    }
    if(st==OMX_OK && strcmp(tmp.wavefunctions.ks_solver,"lapack") &&
       strcmp(tmp.wavefunctions.ks_solver,"elpa2")){
        if(error && cap)snprintf(error,cap,"ks_solver must be lapack or elpa2");
        st=OMX_E_UNSUPPORTED;
    }
    if(st==OMX_OK){
        int berry=!strcmp(tmp.wavefunctions.center_definition,"berry_mmn_polar");
        if((!berry && strcmp(tmp.wavefunctions.center_definition,"guide_site_reference")) ||
           berry!=!!tmp.input.cwf_mmn ||
           (!strcmp(tmp.symmetry.mode,"time_reversal_only") && !berry) ||
           (tmp.input.ao_linear_guides && (!berry ||
             strcmp(tmp.symmetry.mode,"covariant") || tmp.input.source_index ||
             tmp.input.files.cwf_metadata))){
            if(error && cap)snprintf(error,cap,
                "select site or Berry centers; ao_linear_guides requires covariant Berry with automatic metadata");
            st=OMX_E_UNSUPPORTED;
        }
    }
    if (st == OMX_OK) {
        *out = tmp;
        memset(&tmp, 0, sizeof(tmp));
    }
    omx_production_config_free(&tmp);
    return st;
}
