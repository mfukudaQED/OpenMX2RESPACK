/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_native.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static void put_u32(unsigned char out[4], uint32_t v)
{
    size_t i;
    for (i = 0; i < 4; ++i) out[i] = (unsigned char)(v >> (8u * i));
}

static uint32_t get_u32(const unsigned char in[4])
{
    size_t i;
    uint32_t v = 0;
    for (i = 0; i < 4; ++i) v |= (uint32_t)in[i] << (8u * i);
    return v;
}

static void put_f64(unsigned char out[8], double x)
{
    uint64_t bits;
    size_t i;
    memcpy(&bits, &x, sizeof(bits));
    for (i = 0; i < 8; ++i)
        out[i] = (unsigned char)(bits >> (8u * i));
}

static OMXStatus write_bytes(FILE *stream, const unsigned char *p, size_t n)
{
    return fwrite(p, 1, n, stream) == n ? OMX_OK : OMX_E_RANGE;
}

OMXStatus omx_native_write_i32_record(FILE *stream, int32_t value)
{
    unsigned char record[12];
    if (stream == NULL) return OMX_E_NULL;
    put_u32(record, 4u);
    put_u32(record + 4, (uint32_t)value);
    put_u32(record + 8, 4u);
    return write_bytes(stream, record, sizeof(record));
}

OMXStatus omx_native_write_complex128_record(FILE *stream,
                                             const double complex *coeff,
                                             size_t count)
{
    unsigned char marker[4], number[16];
    size_t i;
    OMXStatus st;
    if (stream == NULL || coeff == NULL) return OMX_E_NULL;
    if (count == 0) return OMX_E_RANGE;
    if (count > (size_t)INT32_MAX / 16u) return OMX_E_OVERFLOW;
    /* Fail before the initial marker for all invalid numerical payloads. */
    for (i = 0; i < count; ++i) {
        if (!isfinite(creal(coeff[i])) || !isfinite(cimag(coeff[i])))
            return OMX_E_NONFINITE;
    }
    put_u32(marker, (uint32_t)(count * 16u));
    st = write_bytes(stream, marker, sizeof(marker));
    if (st != OMX_OK) return st;
    for (i = 0; i < count; ++i) {
        put_f64(number, creal(coeff[i]));
        put_f64(number + 8, cimag(coeff[i]));
        st = write_bytes(stream, number, sizeof(number));
        if (st != OMX_OK) return st;
    }
    return write_bytes(stream, marker, sizeof(marker));
}

OMXStatus omx_native_read_record(FILE *stream, unsigned char *payload,
                                 size_t capacity, size_t *length_out)
{
    unsigned char head[4], tail[4], *temporary;
    uint32_t n;
    if (stream == NULL || payload == NULL || length_out == NULL)
        return OMX_E_NULL;
    if (fread(head, 1, 4, stream) != 4) return OMX_E_RANGE;
    n = get_u32(head);
    if (n == 0 || n > INT32_MAX) return OMX_E_RANGE;
    if ((size_t)n > capacity) return OMX_E_CAPACITY;
    temporary = (unsigned char *)malloc(n);
    if (temporary == NULL) return OMX_E_MEMORY;
    if (fread(temporary, 1, n, stream) != n ||
        fread(tail, 1, 4, stream) != 4 ||
        get_u32(tail) != n) {
        free(temporary);
        return OMX_E_RANGE;
    }
    memcpy(payload, temporary, n);
    *length_out = n;
    free(temporary);
    return OMX_OK;
}
