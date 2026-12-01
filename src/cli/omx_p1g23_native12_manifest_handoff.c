/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_native12_manifest_handoff.h"
#include "omx_p1g23_selected_sources.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

void omx_p1g23_native12_selection_free(
    OMXP1G23Native12SourceSelection *selection)
{
    if (!selection) return;
    free(selection->native_by_respack_irr);
    *selection = (OMXP1G23Native12SourceSelection){0};
}

/* Count bounded source rows without parsing a second manifest format. */
#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_selection.inc"
#endif
