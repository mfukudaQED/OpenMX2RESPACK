/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_ao_symmetry.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int finite_complex(double complex value)
{
    return isfinite(creal(value)) && isfinite(cimag(value));
}

OMXStatus omx_p1g3_build_site_ao_action(
    const OMXP1G3AOActionRequest *r)
{
    OMXStatus status;
    size_t atom, dest, j, source_ao, target_ao;
    size_t n_atoms, n_ao, total;
    double complex *scratch = NULL;
    unsigned char *used = NULL;
    const long double two_pi =
        6.283185307179586476925286766559005768L;
    if (!r || !r->crystal || !r->operation || !r->direct_rotation ||
        !r->atom_ao_offsets || !r->local_orbital_blocks ||
        !r->local_block_capacities ||
        !r->target_k_frac || !r->ao_action)
        return OMX_E_NULL;
    if (!isfinite(r->tolerance) || r->tolerance<=0 ||
        r->tolerance>1e-6)
        return OMX_E_RANGE;
    n_atoms=r->crystal->n_atom;
    n_ao=r->n_ao;
    if (!n_atoms || !n_ao || n_atoms==SIZE_MAX ||
        r->offset_capacity < n_atoms+1 ||
        r->local_block_count < n_atoms ||
        r->block_capacity_count < n_atoms)
        return OMX_E_CAPACITY;
    if (n_ao>SIZE_MAX/n_ao)
        return OMX_E_OVERFLOW;
    total=n_ao*n_ao;
    if (r->action_capacity<total)
        return OMX_E_CAPACITY;
    if (total>SIZE_MAX/sizeof(*scratch))
        return OMX_E_OVERFLOW;
    if (r->atom_ao_offsets[0]!=0 ||
        r->atom_ao_offsets[n_atoms]!=n_ao)
        return OMX_E_RANGE;
    for (atom=0; atom<n_atoms; ++atom) {
        if (r->atom_ao_offsets[atom]>=r->atom_ao_offsets[atom+1] ||
            r->atom_ao_offsets[atom+1]>n_ao ||
            !r->local_orbital_blocks[atom])
            return OMX_E_RANGE;
    }
    for (j=0; j<3; ++j) {
        if (!isfinite(r->target_k_frac[j]) ||
            fabs(r->target_k_frac[j])>1.0)
            return OMX_E_NONFINITE;
    }
    status=omx_kmap_validate_crystal_operation(
        r->crystal,r->operation,r->direct_rotation,r->tolerance);
    if (status!=OMX_OK)
        return status;
    scratch=(double complex *)calloc(total,sizeof(*scratch));
    used=(unsigned char *)calloc(n_atoms,1);
    if (!scratch || !used) {
        status=OMX_E_MEMORY;
        goto done;
    }
    for (atom=0; atom<n_atoms; ++atom) {
        size_t matches=0, winner=SIZE_MAX, nsrc;
        long double lattice[3]={0.0L,0.0L,0.0L};
        long double transformed[3]={0.0L,0.0L,0.0L};
        const double complex *block=r->local_orbital_blocks[atom];
        for (j=0; j<3; ++j) {
            size_t q;
            transformed[j]=(long double)r->operation->fractional_translation[j];
            for (q=0; q<3; ++q)
                transformed[j]+=(long double)r->direct_rotation[j][q] *
                    (long double)r->crystal->atom_frac[atom][q];
        }
        for (dest=0; dest<n_atoms; ++dest) {
            int valid=1;
            if (r->crystal->atom_species[atom]!=r->crystal->atom_species[dest])
                continue;
            for (j=0; j<3; ++j) {
                long double shift=transformed[j]-
                    (long double)r->crystal->atom_frac[dest][j];
                if (!isfinite(shift) ||
                    fabsl(shift-nearbyintl(shift))>r->tolerance) {
                    valid=0;
                    break;
                }
            }
            if (valid) {
                ++matches;
                winner=dest;
            }
        }
        if (matches!=1 || used[winner]) {
            status=OMX_E_GEOMETRY;
            goto done;
        }
        used[winner]=1;
        nsrc=r->atom_ao_offsets[atom+1]-r->atom_ao_offsets[atom];
        if (nsrc!=r->atom_ao_offsets[winner+1]-
                 r->atom_ao_offsets[winner]) {
            status=OMX_E_GEOMETRY;
            goto done;
        }
        if (nsrc>SIZE_MAX/nsrc ||
            r->local_block_capacities[atom]<nsrc*nsrc) {
            status=OMX_E_CAPACITY;
            goto done;
        }
        for (j=0; j<3; ++j) {
            long double shift=transformed[j]-
                (long double)r->crystal->atom_frac[winner][j];
            lattice[j]=nearbyintl(shift);
        }
        {
            long double phase_angle=0.0L;
            double complex phase;
            double radians;
            for (j=0; j<3; ++j)
                phase_angle+=(long double)r->target_k_frac[j]*lattice[j];
            /* Source OpenMX SCFOUT Bloch coefficients require -k.T. */
            radians=(double)remainderl(-two_pi*phase_angle,two_pi);
            phase=cos(radians)+I*sin(radians);
            if (!finite_complex(phase)) {
                status=OMX_E_NONFINITE;
                goto done;
            }
            for (source_ao=0;source_ao<nsrc;++source_ao) {
                for (target_ao=0;target_ao<nsrc;++target_ao) {
                    double complex z=block[source_ao*nsrc+target_ao];
                    size_t col=r->atom_ao_offsets[atom]+source_ao;
                    size_t row=r->atom_ao_offsets[winner]+target_ao;
                    if (!finite_complex(z)) {
                        status=OMX_E_NONFINITE;
                        goto done;
                    }
                    scratch[row*n_ao+col]=phase*z;
                }
            }
        }
    }
    memcpy(r->ao_action,scratch,total*sizeof(*scratch));
    status=OMX_OK;
done:
    free(scratch);
    free(used);
    return status;
}
