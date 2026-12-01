/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g2_native_k_index.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

enum { LINE_CAP = 2048 };

static OMXStatus report_error(OMXStatus code, char *error, size_t cap,
                              const char *reason)
{
    if (error && cap)
        (void)snprintf(error, cap, "%s", reason);
    return code;
}

static const char *skip_ws(const char *s)
{
    while (*s && isspace((unsigned char)*s)) ++s;
    return s;
}

static int source_kloop_id(const char *s, size_t *id)
{
    size_t n = 0;
    s += 6; /* caller already recognized the literal "kloop=". */
    if (*s < '0' || *s > '9') return 0;
    while (*s >= '0' && *s <= '9') {
        size_t digit = (size_t)(*s++ - '0');
        if (n > (SIZE_MAX - digit)/10) return 0;
        n = 10*n + digit;
    }
    if (*skip_ws(s) != '\0') return 0;
    *id = n;
    return 1;
}

static int printed_fractional_k(const char *line, double xyz[3])
{
    char tail;
    const char *s = skip_ws(line);
    int n = sscanf(s, "k1= %lf k2= %lf k3= %lf %c",
                   &xyz[0], &xyz[1], &xyz[2], &tail);
    size_t i;
    if (n != 3 || strncmp(s, "k1=", 3) != 0) return 0;
    for (i=0; i<3; ++i)
        if (!isfinite(xyz[i]) || fabs(xyz[i]) > 1.00001) return 0;
    return 1;
}

static OMXStatus scan_native_source(
    const char *source_out_path, size_t requested_k0,
    size_t expected_count, double *all_coords,
    size_t *n_irr, double k_frac_printed[3],
    char *error, size_t error_capacity)
{
    FILE *file;
    struct stat st;
    char line[LINE_CAP];
    size_t count = 0;
    int want_kfrac = 0, found = 0, ok = 1;
    double selected[3] = {0.0, 0.0, 0.0};

    if (error && error_capacity) error[0] = '\0';
    if (!source_out_path || !n_irr || !k_frac_printed)
        return report_error(OMX_E_NULL, error, error_capacity,
                            "missing source .out path or destination");
    if (lstat(source_out_path, &st) != 0 || !S_ISREG(st.st_mode))
        return report_error(OMX_E_RANGE, error, error_capacity,
                            "OpenMX source .out missing or symlinked");
    file = fopen(source_out_path, "rb");
    if (!file)
        return report_error(OMX_E_RANGE, error, error_capacity,
                            "cannot open native source .out");
    while (fgets(line, sizeof(line), file)) {
        const char *s;
        size_t length = strlen(line), id;
        double xyz[3];
        if (length == 0 || line[length-1] != '\n') {
            if (feof(file) && length > 0 && length < sizeof(line)-1) {
                /* An incomplete producer record is not an accepted .out. */
            }
            ok = 0;
            break;
        }
        line[--length] = '\0';
        s = skip_ws(line);
        if (want_kfrac) {
            if (!printed_fractional_k(s, xyz)) {
                ok = 0; break;
            }
            if (all_coords) {
                if (count-1 >= expected_count) {
                    ok = 0; break;
                }
                memcpy(&all_coords[3*(count-1)], xyz, sizeof(xyz));
            }
            if (count-1 == requested_k0) {
                memcpy(selected, xyz, sizeof(selected));
                found = 1;
            }
            want_kfrac = 0;
            continue;
        }
        if (strncmp(s, "kloop=", 6) != 0) continue;
        if (!source_kloop_id(s, &id) || count == SIZE_MAX || id != count) {
            ok = 0; break;
        }
        ++count;
        want_kfrac = 1;
    }
    if (ferror(file)) ok = 0;
    if (fclose(file) != 0) ok = 0;
    if (!ok || want_kfrac || count == 0 || requested_k0 >= count ||
        !found || (all_coords && count != expected_count))
        return report_error(OMX_E_RANGE, error, error_capacity,
                            "native kloop source count/sequence/coordinates invalid");
    *n_irr = count;
    memcpy(k_frac_printed, selected, sizeof(selected));
    return OMX_OK;
}

OMXStatus omx_p1g2_native_k_index_from_source_out(
    const char *source_out_path, size_t requested_k0,
    size_t *n_irr, double k_frac_printed[3],
    char *error, size_t error_capacity)
{
    return scan_native_source(source_out_path,requested_k0,0,NULL,
                              n_irr,k_frac_printed,error,error_capacity);
}

OMXStatus omx_p1g2_native_k_coords_from_source_out(
    const char *source_out_path, size_t expected_n_irr,
    double *k_frac_flat, size_t coord_capacity,
    char *error, size_t error_capacity)
{
    double *scratch;
    double selected[3];
    size_t count=0;
    OMXStatus status;
    if (error && error_capacity) error[0]='\0';
    if (!source_out_path || !k_frac_flat)
        return report_error(OMX_E_NULL,error,error_capacity,
                            "null batch coordinate input");
    if (!expected_n_irr || expected_n_irr>SIZE_MAX/(3*sizeof(double)) ||
        coord_capacity<3*expected_n_irr)
        return report_error(OMX_E_RANGE,error,error_capacity,
                            "invalid source coordinate count or capacity");
    scratch=malloc(3*expected_n_irr*sizeof(double));
    if (!scratch)
        return report_error(OMX_E_MEMORY,error,error_capacity,
                            "source coordinate allocation failed");
    status=scan_native_source(source_out_path,0,expected_n_irr,scratch,
                              &count,selected,error,error_capacity);
    if (status==OMX_OK)
        memcpy(k_frac_flat,scratch,3*expected_n_irr*sizeof(double));
    free(scratch);
    return status;
}
