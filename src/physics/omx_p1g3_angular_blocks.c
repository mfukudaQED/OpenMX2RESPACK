/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_angular_blocks.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int finite_z(double complex z)
{
    return isfinite(creal(z)) && isfinite(cimag(z));
}

static int same_shell(const OMXOrbital *a, const OMXOrbital *b)
{
    return a->l==b->l && a->radial_index==b->radial_index &&
        strcmp(a->pao_sha256,b->pao_sha256)==0;
}

static OMXStatus find_rep(
    const OMXP1G3AngularRepresentation *representations,
    size_t n_rep, int angular_l,
    const OMXP1G3AngularRepresentation **winner)
{
    size_t j, matches=0;
    *winner=NULL;
    for (j=0;j<n_rep;++j) {
        if (representations[j].l==angular_l) {
            *winner=&representations[j];
            ++matches;
        }
    }
    return matches==1 ? OMX_OK :
        (matches>1 ? OMX_E_DUPLICATE : OMX_E_RANGE);
}

OMXStatus omx_p1g3_build_local_angular_blocks(
    const OMXCrystal *crystal, const OMXBasis *basis,
    const OMXP1G3AngularRepresentation *representations,
    size_t n_representations,
    double complex *const *local_blocks,
    const size_t *local_capacities,
    size_t local_count,
    double tolerance)
{
    OMXStatus status;
    double complex **scratch=NULL;
    size_t atom, i, j, m, row, col, inner;
    if (!crystal || !basis || !representations ||
        !local_blocks || !local_capacities)
        return OMX_E_NULL;
    if (!isfinite(tolerance) || tolerance<=0 || tolerance>1e-6 ||
        n_representations==0)
        return OMX_E_RANGE;
    status=omx_validate_basis(crystal,basis);
    if (status!=OMX_OK) return status;
    if (local_count<crystal->n_atom)
        return OMX_E_CAPACITY;
    /* Ensure all referenced D_l matrices and all shell records are valid. */
    for (atom=0;atom<crystal->n_atom;++atom) {
        size_t start=basis->atom_ao_offsets[atom];
        size_t finish=basis->atom_ao_offsets[atom+1];
        size_t nlocal=finish-start;
        if (!local_blocks[atom]) return OMX_E_NULL;
        if (nlocal>SIZE_MAX/nlocal)
            return OMX_E_OVERFLOW;
        if (local_capacities[atom]<nlocal*nlocal)
            return OMX_E_CAPACITY;
        for (i=start;i<finish;++i) {
            const OMXOrbital *orb=&basis->orbitals[i];
            const OMXP1G3AngularRepresentation *representation;
            size_t n_ang=2u*(size_t)orb->l+1u;
            size_t n_shell=0;
            status=find_rep(representations,n_representations,orb->l,
                            &representation);
            if (status!=OMX_OK) return status;
            if (n_ang>SIZE_MAX/n_ang)
                return OMX_E_OVERFLOW;
            if (!representation->source_to_target_m ||
                representation->capacity<n_ang*n_ang)
                return OMX_E_CAPACITY;
            for (j=start;j<finish;++j) {
                if (same_shell(orb,&basis->orbitals[j])) {
                    size_t q;
                    ++n_shell;
                    for (q=start;q<j;++q)
                        if (same_shell(orb,&basis->orbitals[q]) &&
                            basis->orbitals[q].m==basis->orbitals[j].m)
                            return OMX_E_DUPLICATE;
                }
            }
            if (n_shell!=n_ang)
                return OMX_E_GEOMETRY;
            for (m=0;m<n_ang*n_ang;++m)
                if (!finite_z(representation->source_to_target_m[m]))
                    return OMX_E_NONFINITE;
            /* Each externally supplied angular representation is unitary. */
            for (row=0;row<n_ang;++row) {
                for (col=0;col<n_ang;++col) {
                    double complex overlap=0.0;
                    for (inner=0;inner<n_ang;++inner)
                        overlap+=conj(representation->source_to_target_m[
                                        inner*n_ang+row]) *
                                    representation->source_to_target_m[
                                        inner*n_ang+col];
                    if (!finite_z(overlap)) return OMX_E_NONFINITE;
                    if (cabs(overlap-(row==col ? 1.0:0.0))>tolerance)
                        return OMX_E_GEOMETRY;
                }
            }
        }
    }
    scratch=(double complex **)calloc(crystal->n_atom,sizeof(*scratch));
    if (!scratch)
        return OMX_E_MEMORY;
    for (atom=0;atom<crystal->n_atom;++atom) {
        size_t start=basis->atom_ao_offsets[atom];
        size_t finish=basis->atom_ao_offsets[atom+1];
        size_t nlocal=finish-start;
        scratch[atom]=(double complex *)calloc(
            nlocal*nlocal,sizeof(double complex));
        if (!scratch[atom]) {
            status=OMX_E_MEMORY;
            goto done;
        }
        for (i=start;i<finish;++i) {
            const OMXOrbital *src=&basis->orbitals[i];
            const OMXP1G3AngularRepresentation *representation;
            size_t n_ang=2u*(size_t)src->l+1u;
            status=find_rep(representations,n_representations,src->l,
                            &representation);
            if (status!=OMX_OK) goto done;
            for (j=start;j<finish;++j) {
                const OMXOrbital *dst=&basis->orbitals[j];
                if (same_shell(src,dst)) {
                    scratch[atom][(i-start)*nlocal+(j-start)]=
                        representation->source_to_target_m[
                            ((size_t)(src->m+src->l))*n_ang+
                            (size_t)(dst->m+dst->l)];
                }
            }
        }
    }
    for (atom=0;atom<crystal->n_atom;++atom) {
        size_t n=basis->atom_ao_offsets[atom+1]-
                 basis->atom_ao_offsets[atom];
        memcpy(local_blocks[atom],scratch[atom],
               n*n*sizeof(double complex));
    }
    status=OMX_OK;
done:
    if (scratch) {
        for (atom=0;atom<crystal->n_atom;++atom)
            free(scratch[atom]);
    }
    free(scratch);
    return status;
}
