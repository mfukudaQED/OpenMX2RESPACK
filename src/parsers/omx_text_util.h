/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_TEXT_UTIL_H
#define OMX_TEXT_UTIL_H

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Read one unlimited-length C11 text line, growing a caller-owned buffer.
 * Return 1 for line, 0 for EOF, -1 for I/O, overflow or memory error. */
static int omx_text_line(FILE *f, char **buf, size_t *capacity)
{
    size_t n = 0;
    int ch;
    if (f == NULL || buf == NULL || capacity == NULL) return -1;
    while ((ch = fgetc(f)) != EOF) {
        if (ch == 0) return -1;
        if (n + 1 >= *capacity) {
            size_t next;
            char *p;
            if (*capacity > SIZE_MAX / 2) return -1;
            next = *capacity ? *capacity * 2 : 128;
            p = (char *)realloc(*buf, next);
            if (p == NULL) return -1;
            *buf = p;
            *capacity = next;
        }
        (*buf)[n++] = (char)ch;
        if (ch == '\n') break;
    }
    if (ferror(f)) return -1;
    if (ch == EOF && n == 0) return 0;
    if (n + 1 >= *capacity) {
        char *p = (char *)realloc(*buf, n + 1);
        if (p == NULL) return -1;
        *buf = p;
        *capacity = n + 1;
    }
    (*buf)[n] = '\0';
    return 1;
}

static char *omx_text_trim(char *line)
{
    char *end;
    while (isspace((unsigned char)*line)) ++line;
    end = line + strlen(line);
    while (end > line && isspace((unsigned char)end[-1])) --end;
    *end = '\0';
    return line;
}

static int omx_text_double(const char **input, double *value)
{
    char *end;
    const char *p = *input;
    while (isspace((unsigned char)*p)) ++p;
    if (!*p || *p == '#' || *p == '!') return 0;
    errno = 0;
    *value = strtod(p, &end);
    if (end == p || !isfinite(*value) ||
        (errno == ERANGE && *value != 0.0)) return -1;
    *input = end;
    return 1;
}

static inline int omx_text_index(const char **input, size_t *value)
{
    unsigned long long v;
    char *end;
    const char *p = *input;
    while (isspace((unsigned char)*p)) ++p;
    if (!isdigit((unsigned char)*p)) return 0;
    errno = 0;
    v = strtoull(p, &end, 10);
    if (end == p || errno == ERANGE || v > SIZE_MAX) return -1;
    *value = (size_t)v;
    *input = end;
    return 1;
}

static int omx_text_end(const char *p)
{
    while (isspace((unsigned char)*p)) ++p;
    return *p == '\0' || *p == '#' || *p == '!';
}

#endif
