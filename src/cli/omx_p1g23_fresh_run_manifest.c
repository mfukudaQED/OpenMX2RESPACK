/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_fresh_run_manifest.h"

#include <errno.h>
#include <math.h>
#ifndef OMX_PRODUCTION_BUILD
#include <openssl/evp.h>
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#ifndef OMX_PRODUCTION_BUILD
static int hash_file(const char *path, char actual[65])
{
    FILE *file = NULL;
    EVP_MD_CTX *ctx = NULL;
    struct stat before, opened, after;
    unsigned char buffer[65536], digest[EVP_MAX_MD_SIZE];
    unsigned int len = 0;
    size_t n, i;
    int ok = 0;
    if (!path || path[0] != '/' || !actual ||
        lstat(path, &before) != 0 || !S_ISREG(before.st_mode))
        return 0;
    file = fopen(path, "rb");
    if (!file) return 0;
    if (fstat(fileno(file), &opened) != 0 ||
        !S_ISREG(opened.st_mode) || opened.st_ino != before.st_ino ||
        opened.st_dev != before.st_dev) goto done;
    ctx = EVP_MD_CTX_new();
    if (!ctx || !EVP_DigestInit_ex(ctx, EVP_sha256(), NULL))
        goto done;
    while ((n = fread(buffer, 1, sizeof(buffer), file)) != 0)
        if (!EVP_DigestUpdate(ctx, buffer, n)) goto done;
    if (ferror(file) || !EVP_DigestFinal_ex(ctx, digest, &len) ||
        len != 32 || fstat(fileno(file), &after) != 0 ||
        after.st_size != opened.st_size ||
        after.st_mtime != opened.st_mtime ||
        after.st_ino != opened.st_ino) goto done;
    for (i = 0; i < 32; ++i)
        (void)snprintf(actual + i*2, 65 - i*2,
                       "%02x", digest[i]);
    ok = 1;
done:
    EVP_MD_CTX_free(ctx);
    if (fclose(file) != 0) ok = 0;
    return ok;
}


/* Compute the legacy physical data identity once, without an external pin. */
OMXStatus omx_p1g23_file_ref_identify(const char *path, OMXP1G23FreshFileRef *out)
{
    if(!out || out->path || !path)return OMX_E_NULL;
    if(!hash_file(path,out->sha256))return OMX_E_RANGE;
    out->path=strdup(path);
    if(!out->path)return OMX_E_MEMORY;
    return OMX_OK;
}

#endif

static void free_ref(OMXP1G23FreshFileRef *ref)
{
    free(ref->path);
    memset(ref, 0, sizeof(*ref));
}

static void free_set(OMXP1G23FreshKFileSet *set)
{
    free_ref(&set->meta);
    free_ref(&set->evec);
    free_ref(&set->eigen_ha);
}

void omx_p1g23_fresh_run_manifest_free(OMXP1G23FreshRunManifest *m)
{
    size_t i;
    if (!m) return;
    free_ref(&m->converter);
    free_ref(&m->solver_contract);
    free_ref(&m->input);
    free_ref(&m->scfout);
    free_ref(&m->elf);
    free_ref(&m->source_out);
    free_ref(&m->ks_source);
    free_ref(&m->run_provenance);
    free_ref(&m->reviewed_manifest);
    free_ref(&m->cwf_amn);
    free_ref(&m->cwf_eig);
    free_ref(&m->cwf_win);
    free_ref(&m->cwf_meta);
    free_ref(&m->spglib);
    free_ref(&m->centers);
    free_ref(&m->production_mmn);
    free(m->production_berry_centers);
#ifdef OMX_PRODUCTION_BUILD
    omx_spglib_free(&m->covariant_group);
    free(m->covariant_guides);
#endif
    for (i = 0; i < m->n_pao; ++i) free_ref(&m->pao[i]);
    free(m->pao);
    for (i = 0; i < m->n_selected; ++i) free_set(&m->selected[i]);
    free(m->selected);
    free_set(&m->gamma);
    memset(m, 0, sizeof(*m));
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_manifest.inc"
#endif
