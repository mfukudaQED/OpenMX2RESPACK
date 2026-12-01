/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_FAILURE_DIAG_H
#define OMX_FAILURE_DIAG_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Opt-in logging only. Never modify a numerical return value or output. */
static inline int omx_failure_diag_enabled(void)
{
#ifdef OMX_PRODUCTION_BUILD
    return 0;
#else
    const char *s=getenv("OMX_P1G23_FAILURE_DIAGNOSTICS");
    return s && strcmp(s,"1")==0;
#endif
}
#define OMX_FAILURE_DIAG(...) do { \
    if(omx_failure_diag_enabled()) { \
        fprintf(stderr,__VA_ARGS__); fflush(stderr); \
    } \
} while(0)
#endif
