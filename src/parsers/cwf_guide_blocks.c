/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_openmx_dat.h"

#include <ctype.h>
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Only source-input metadata is parsed here. No orbital or gauge is rebuilt. */
typedef struct {
    char **tokens;
    size_t n, capacity;
    int seen;
} GuideTokens;

static OMXStatus guide_fail(char *error, size_t cap, OMXStatus status,
                            const char *message)
{
    if (error && cap)
        (void)snprintf(error, cap, "OpenMX CWF source guide: %s", message);
    return status;
}

static void release_tokens(GuideTokens *block)
{
    size_t i;
    if (!block) return;
    for (i = 0; i < block->n; ++i) free(block->tokens[i]);
    free(block->tokens);
    memset(block, 0, sizeof(*block));
}

static int token_push(GuideTokens *block, const char *p, size_t n)
{
    char *word;
    if (!n || n == SIZE_MAX) return 0;
    if (block->n == block->capacity) {
        size_t new_cap = block->capacity ? 2 * block->capacity : 32;
        char **next;
        if (new_cap < block->capacity ||
            new_cap > SIZE_MAX / sizeof(*next)) return 0;
        next = (char **)realloc(block->tokens, new_cap * sizeof(*next));
        if (!next) return 0;
        block->capacity = new_cap;
        block->tokens = next;
    }
    word = (char *)malloc(n + 1);
    if (!word) return 0;
    memcpy(word, p, n);
    word[n] = 0;
    block->tokens[block->n++] = word;
    return 1;
}

static int append_line(GuideTokens *block, const char *line)
{
    const char *p = line;
    while (*p) {
        const char *first;
        while (isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '#' || *p == '!') return 1;
        first = p;
        while (*p && !isspace((unsigned char)*p) &&
               *p != '#' && *p != '!') ++p;
        if (!token_push(block, first, (size_t)(p - first))) return 0;
    }
    return 1;
}

/* Read a C11 line without imposing a material-specific line length. */
static int read_line(FILE *f, char **buffer, size_t *capacity)
{
    size_t n = 0;
    int ch;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == 0) return -1;
        if (n + 1 >= *capacity) {
            size_t nc = *capacity ? 2 * *capacity : 128;
            char *next;
            if (nc <= *capacity) return -1;
            next = (char *)realloc(*buffer, nc);
            if (!next) return -1;
            *buffer = next;
            *capacity = nc;
        }
        (*buffer)[n++] = (char)ch;
        if (ch == '\n') break;
    }
    if (ferror(f)) return -1;
    if (!n) return 0;
    (*buffer)[n] = 0;
    return 1;
}

static char *trim(char *p)
{
    char *end;
    while (isspace((unsigned char)*p)) ++p;
    end = p + strlen(p);
    while (end != p && isspace((unsigned char)end[-1])) --end;
    *end = 0;
    return p;
}

static int source_uint(const char *token, size_t *out)
{
    unsigned long long value;
    char *end;
    if (!token || !isdigit((unsigned char)*token)) return 0;
    errno = 0;
    value = strtoull(token, &end, 10);
    if (errno || *end || value > SIZE_MAX) return 0;
    *out = (size_t)value;
    return 1;
}

static int match_species(const OMXInputOpenMX *m, const char *name,
                         size_t *index)
{
    size_t i;
    for (i = 0; i < m->n_species; ++i) {
        if (!strcmp(m->species[i].label, name)) {
            *index = i;
            return 1;
        }
    }
    return 0;
}

static OMXStatus parse_aos(const GuideTokens *block, OMXInputOpenMX *m,
                           char *error, size_t cap)
{
    static const char shells[] = "spdfghik";
    unsigned char *seen;
    size_t p = 0, i, k;
    OMXStatus status = OMX_E_RANGE;
    if (!block->seen) return OMX_OK;
    seen = (unsigned char *)calloc(m->n_species, sizeof(*seen));
    if (!seen) return guide_fail(error, cap, OMX_E_MEMORY, "AO seen alloc");
    for (i = 0; i < m->n_species; ++i) {
        size_t sp;
        OMXInputSpecies *species;
        size_t total_radial = 0, cursor = 0;
        if (p >= block->n ||
            !match_species(m, block->tokens[p++], &sp) ||
            seen[sp]) goto done;
        seen[sp] = 1;
        species = &m->species[sp];
        for (k = 0; k < species->n_shells; ++k) {
            if (species->shells[k].n_radial > SIZE_MAX - total_radial)
                goto done;
            total_radial += species->shells[k].n_radial;
        }
        species->cwf_ao_radial_mask =
            (unsigned char *)calloc(total_radial, 1);
        if (!species->cwf_ao_radial_mask) {
            status = OMX_E_MEMORY;
            goto done;
        }
        for (k = 0; k < species->n_shells; ++k) {
            const OMXInputBasisShell *s = &species->shells[k];
            size_t r;
            if (s->angular_l < 0 || s->angular_l >= 8) goto done;
            for (r = 0; r < s->n_radial; ++r) {
                char label[48];
                size_t flag;
                int n = snprintf(label, sizeof(label), "%zu%c",
                                 r + 1, shells[s->angular_l]);
                if (n <= 0 || (size_t)n >= sizeof(label) ||
                    p + 1 >= block->n ||
                    strcmp(block->tokens[p], label) ||
                    !source_uint(block->tokens[p + 1], &flag) ||
                    flag > 1) goto done;
                species->cwf_ao_radial_mask[cursor++] = (unsigned char)flag;
                if (flag) {
                    size_t degeneracy = 2 * (size_t)s->angular_l + 1;
                    if (species->n_cwf_guides_per_atom >
                        SIZE_MAX - degeneracy) goto done;
                    species->n_cwf_guides_per_atom += degeneracy;
                }
                p += 2;
            }
        }
    }
    if (p != block->n) goto done;
    for (i = 0; i < m->n_atom; ++i) {
        size_t per_atom = m->species[m->atoms[i].species_index]
                                        .n_cwf_guides_per_atom;
        if (per_atom > SIZE_MAX - m->n_declared_guide) goto done;
        m->n_declared_guide += per_atom;
    }
    m->has_cwf_guiding_aos = 1;
    /* Empty-selection policy belongs to the generic source-reader
     * completion gate or an explicitly enabled extension adapter. */
    status = OMX_OK;
done:
    free(seen);
    if (status != OMX_OK)
        return guide_fail(error, cap, status,
                          "invalid AO species, shell-order label, or 0/1 selection");
    return status;
}

static OMXStatus parse_mo(const GuideTokens *groups,
                           const GuideTokens *selection,
                           OMXInputOpenMX *m, char *error, size_t cap)
{
    unsigned char *group_seen = NULL;
    size_t i, total = 0, max_group = 0;
    if (!groups->seen && !selection->seen) {
        if (m->cwf_guide_mode == 3)
            return guide_fail(error, cap, OMX_E_RANGE,
                              "MO requires grouping and selection metadata");
        return OMX_OK;
    }
    if (m->cwf_guide_mode != 3) {
        /* Official OpenMX ignores MO-specific blocks for other modes. */
        return OMX_OK;
    }
    if (!groups->seen || !selection->seen ||
        m->n_atom > SIZE_MAX / 2 ||
        groups->n != 2 * m->n_atom)
        goto bad;
    m->mo_group_per_atom =
        (size_t *)calloc(m->n_atom, sizeof(*m->mo_group_per_atom));
    group_seen = (unsigned char *)calloc(m->n_atom + 1, 1);
    if (!m->mo_group_per_atom || !group_seen)
        goto memory;
    for (i = 0; i < m->n_atom; ++i) {
        size_t atom, group;
        if (!source_uint(groups->tokens[2*i], &atom) ||
            atom != i + 1 ||
            !source_uint(groups->tokens[2*i + 1], &group) ||
            group == 0 || group > m->n_atom) goto bad;
        m->mo_group_per_atom[i] = group;
        group_seen[group] = 1;
        if (max_group < group) max_group = group;
    }
    for (i = 1; i <= max_group; ++i)
        if (!group_seen[i]) goto bad;
    m->n_mo_groups = max_group;
    if (max_group > SIZE_MAX / 2 ||
        selection->n != 2 * max_group) goto bad;
    m->mo_selection_per_group =
        (size_t *)calloc(max_group, sizeof(*m->mo_selection_per_group));
    if (!m->mo_selection_per_group) goto memory;
    for (i = 0; i < max_group; ++i) {
        size_t group, n;
        if (!source_uint(selection->tokens[2*i], &group) ||
            group != i + 1 ||
            !source_uint(selection->tokens[2*i + 1], &n) ||
            n > m->n_ao || total > SIZE_MAX - n) goto bad;
        m->mo_selection_per_group[i] = n;
        total += n;
    }
    if (!total || total > m->n_ao) goto bad;
    m->n_declared_guide = total;
    m->has_cwf_mo_groups = 1;
    m->has_cwf_mo_selection = 1;
    free(group_seen);
    return OMX_OK;
memory:
    free(group_seen);
    return guide_fail(error, cap, OMX_E_MEMORY, "MO metadata allocation");
bad:
    free(group_seen);
    return guide_fail(error, cap, OMX_E_RANGE,
                      "invalid/missing MO atom grouping or group selections");
}

static int marker(const char *line, const char *tag)
{
    size_t n = strlen(tag);
    const char *p;
    if (strncmp(line, tag, n)) return 0;
    p = line + n;
    while (isspace((unsigned char)*p)) ++p;
    return !*p || *p == '#' || *p == '!';
}

OMXStatus omx_cwf_guide_blocks_read(const char *path, OMXInputOpenMX *out,
                                    char *error, size_t cap)
{
    static const char *openers[3] = {
        "<CWF.Guiding.AOs", "<CWF.MO.Grouped.Atoms", "<CWF.MO.Selection"
    };
    static const char *closers[3] = {
        "CWF.Guiding.AOs>", "CWF.MO.Grouped.Atoms>", "CWF.MO.Selection>"
    };
    GuideTokens blocks[3] = {{0}, {0}, {0}};
    FILE *f = NULL;
    char *line = NULL;
    size_t capacity = 0, i;
    int active = -1, rc;
    OMXStatus status = OMX_E_RANGE;
    if (!path || !out)
        return guide_fail(error, cap, OMX_E_NULL, "null source path or model");
    f = fopen(path, "r");
    if (!f)
        return guide_fail(error, cap, OMX_E_RANGE, "cannot open source");
    while ((rc = read_line(f, &line, &capacity)) == 1) {
        char *s = trim(line);
        if (active >= 0) {
            if (marker(s, closers[active])) {
                active = -1;
                continue;
            }
            if (!append_line(&blocks[active], s)) {
                status = OMX_E_MEMORY;
                goto done;
            }
            continue;
        }
        if (!*s || *s == '#' || *s == '!') continue;
        for (i = 0; i < 3; ++i) {
            if (marker(s, closers[i])) goto done;
            if (marker(s, openers[i])) {
                if (blocks[i].seen) goto done;
                blocks[i].seen = 1;
                active = (int)i;
                break;
            }
        }
    }
    if (rc < 0 || active >= 0) goto done;
    status = parse_aos(&blocks[0], out, error, cap);
    if (status == OMX_OK)
        status = parse_mo(&blocks[1], &blocks[2], out, error, cap);
done:
    if (status != OMX_OK && error && cap && !error[0])
        (void)snprintf(error, cap,
                       "OpenMX CWF source guide: invalid/truncated guide block");
    free(line);
    for (i = 0; i < 3; ++i) release_tokens(&blocks[i]);
    if (fclose(f) != 0 && status == OMX_OK)
        status = guide_fail(error, cap, OMX_E_RANGE, "source close failed");
    return status;
}
