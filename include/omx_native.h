/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_NATIVE_H
#define OMX_NATIVE_H

#include <complex.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include "omx_error.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Low-level RESPACK-compatible sequential unformatted record primitives.
 * Payload format uses little-endian IEEE754 float64 and integer32; marker
 * bytes use little-endian signed int32 with 0 < payload_size <= INT32_MAX.
 * The caller owns the FILE* and MUST write to a new, isolated temporary
 * file, discard it after any I/O failure, and publish only after readback
 * plus official RESPACK reader validation.
 *
 * These routines are NOT a complete dat.* writer and do not infer native
 * k/G order, full-k TR/space-group phases, or input provenance.
 */
OMXStatus omx_native_write_i32_record(FILE *stream, int32_t value);
OMXStatus omx_native_write_complex128_record(FILE *stream,
                                             const double complex *coeff,
                                             size_t count);

/*
 * Raw payload bytes are already explicitly little-endian.
 * On malformed record or insufficient capacity, payload and length_out
 * remain unchanged; the file position may advance.
 */
OMXStatus omx_native_read_record(FILE *stream, unsigned char *payload,
                                 size_t capacity, size_t *length_out);

#ifdef __cplusplus
}
#endif
#endif
