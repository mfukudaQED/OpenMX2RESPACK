/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_t2g_experimental.h"

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static OMXStatus t2g_fail(char *error, size_t cap, OMXStatus status,
                          const char *reason)
{
    if (error && cap)
        (void)snprintf(error, cap, "Experimental V-t2g: %s", reason);
    return status;
}

static int t2g_int(const char *source, int *value)
{
    char *end;
    long n;
    if (!source || !*source) return 0;
    errno = 0;
    n = strtol(source, &end, 10);
    if (errno || end == source || n < INT_MIN || n > INT_MAX) return 0;
    while (isspace((unsigned char)*end)) ++end;
    if (*end) return 0;
    *value = (int)n;
    return 1;
}

static int t2g_double(const char *source, double *value)
{
    char *end;
    double d;
    if (!source || !*source) return 0;
    errno = 0;
    d = strtod(source, &end);
    if (errno || end == source || !isfinite(d)) return 0;
    while (isspace((unsigned char)*end)) ++end;
    if (*end) return 0;
    *value = d;
    return 1;
}

void omx_t2g_experimental_init(OMXT2GExperimental *config)
{
    if (!config) return;
    memset(config, 0, sizeof(*config));
    config->radial_first = 0;
    config->radial_second = -1;
    config->weight_first = 1.0;
    config->weight_second = 0.0;
}

static OMXStatus t2g_on_setting(const char *key, const char *value,
                                void *context, char *error, size_t cap)
{
    static const char *keys[] = {
        "CWF.T2G.Radial.First", "CWF.T2G.Radial.Second",
        "CWF.T2G.Weight.First", "CWF.T2G.Weight.Second"
    };
    OMXT2GExperimental *config = (OMXT2GExperimental *)context;
    size_t i;
    if (!config || !key || !value)
        return t2g_fail(error, cap, OMX_E_NULL, "null extension setting");
    if (!strcmp(key, "CWF.Guiding.T2G")) {
        if (config->seen_control)
            return t2g_fail(error, cap, OMX_E_DUPLICATE,
                            "duplicate T2G control key");
        if (strcmp(value, "on") && strcmp(value, "off"))
            return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                            "unsupported T2G control setting");
        config->seen_control = 1;
        config->enabled = !strcmp(value, "on");
        return OMX_OK;
    }
    for (i = 0; i < 4; ++i)
        if (!strcmp(key, keys[i])) break;
    if (i == 4)
        return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                        "unknown experimental T2G keyword");
    if (config->seen_fields & (1U << i))
        return t2g_fail(error, cap, OMX_E_DUPLICATE,
                        "duplicate T2G radial/weight setting");
    config->seen_fields |= 1U << i;
    if (i < 2) {
        int n;
        if (!t2g_int(value, &n))
            return t2g_fail(error, cap, OMX_E_RANGE,
                            "invalid radial shell index");
        if (i == 0) config->radial_first = n;
        else config->radial_second = n;
    } else {
        double d;
        if (!t2g_double(value, &d))
            return t2g_fail(error, cap, OMX_E_RANGE,
                            "invalid/nonfinite T2G radial weight");
        if (i == 2) config->weight_first = d;
        else config->weight_second = d;
    }
    return OMX_OK;
}

OMXInputExtension omx_t2g_experimental_extension(OMXT2GExperimental *config)
{
    OMXInputExtension ext = {
        "CWF.T2G.", "CWF.Guiding.T2G", t2g_on_setting, config
    };
    return ext;
}

OMXStatus omx_t2g_experimental_validate(const OMXT2GExperimental *config,
                                        const OMXInputOpenMX *input,
                                        char *error, size_t cap)
{
    size_t sp, v_index = SIZE_MAX, atom_count = 0;
    if (!config || !input)
        return t2g_fail(error, cap, OMX_E_NULL, "null validation arguments");
    if (!config->enabled) {
        if (config->seen_fields)
            return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                            "T2G radial parameters require explicit opt-in");
        if (input->has_cwf_guiding_aos && input->cwf_guide_mode != 3 &&
            input->n_declared_guide == 0)
            return t2g_fail(error, cap, OMX_E_RANGE,
                            "ordinary AO/HO selection cannot be empty");
        return OMX_OK;
    }
    if (!input->cwf_calc || input->cwf_guide_mode != 2 ||
        input->cwf_energy_decomposition)
        return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                        "T2G requires AO guiding, CWF on and decomposition off");
    for (sp = 0; sp < input->n_species; ++sp)
        if (!strcmp(input->species[sp].label, "V")) v_index = sp;
    if (v_index == SIZE_MAX)
        return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                        "T2G staged patch requires a V species");
    for (sp = 0; sp < input->n_atom; ++sp)
        if (input->atoms[sp].species_index == v_index) ++atom_count;
    {
        const OMXInputSpecies *v = &input->species[v_index];
        size_t radial[3] = {0, 0, 0}, k;
        for (k = 0; k < v->n_shells; ++k)
            if (v->shells[k].angular_l >= 0 &&
                v->shells[k].angular_l <= 2)
                radial[v->shells[k].angular_l] =
                    v->shells[k].n_radial;
        if (atom_count != 1 || v->n_ao != 18 ||
            radial[0] != 2 || radial[1] != 2 || radial[2] != 2)
            return t2g_fail(error, cap, OMX_E_UNSUPPORTED,
                            "T2G staged patch requires one V s2p2d2 atom");
    }
    if (config->radial_first < 0 || config->radial_first >= 2 ||
        config->radial_second < -1 || config->radial_second >= 2 ||
        config->radial_second == config->radial_first ||
        !isfinite(config->weight_first) || !isfinite(config->weight_second) ||
        (config->radial_second == -1 && config->weight_second != 0.0) ||
        !isfinite(hypot(config->weight_first, config->weight_second)) ||
        hypot(config->weight_first, config->weight_second) <= 0.0)
        return t2g_fail(error, cap, OMX_E_RANGE,
                        "invalid T2G radial choice or weights");
    return OMX_OK;
}
