/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_NATIVE_K_META_H
#define OMX_P1G2_NATIVE_K_META_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Versioned OpenMX v6 per-native-k source metadata.
 *
 * This is structural metadata only: source-native irreducible k-ID is NOT
 * a full-k or time-reversal index. n_native_k must come from separately
 * validated source input/output, never from the filename or the mesh size.
 * Caller must bind actual source ELF, restart, evec, eigen and guide hashes
 * before using any result as scientifically verified source data.
 */
typedef struct {
    size_t source_k_index0, n_native_k, n_ao, n_cwf;
    size_t original_solved_first1, original_solved_last1;
    size_t original_hard_first1, original_hard_last1;
    size_t original_svd_first1, original_svd_last1;
    size_t shadow_solved_first1, shadow_solved_last1;
    size_t shadow_evec_bytes;
    double k_frac[3];
    int spin;
    /* True means source file explicitly leaves provenance unverified. */
    int external_manifest_required;
    int physical_ud_unverified;
    int original_parity_unverified;
    int native_fullk_tr_unverified;
} OMXP1G2NativeKMeta;

/*
 * Given verified native-k count and index, read
 *   shadow_root/k%08zu/meta.tsv
 * strictly, without writes, accepting symlinked metadata files or
 * inferring any full-k mapping.
 * Reject unknown/missing/duplicate keys, invalid records, unsupported
 * scalar profile, inconsistent domain/size, nonfinite k or wrong k-ID.
 * On any error *out is left unchanged.
 */
OMXStatus omx_p1g2_native_k_meta_read(
    const char *shadow_root, size_t requested_native_k_index0,
    size_t verified_n_native_k, OMXP1G2NativeKMeta *out,
    char *error, size_t error_capacity);

#ifdef __cplusplus
}
#endif

#endif
