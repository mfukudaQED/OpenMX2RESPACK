/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_source_ao_order.h"

#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int valid_sha(const char *sha)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(sha);
#else
    size_t j;
    if (!sha) return 0;
    for (j=0;j<64;++j) {
        unsigned char c=(unsigned char)sha[j];
        if (!isxdigit(c)) return 0;
    }
    return sha[64]=='\0';
#endif
}

OMXStatus omx_p1g3_fill_source_ao_order(
    const OMXInputOpenMX *input,
    const OMXInputSCFOUT *scf,
    const char *const *species_pao_sha256,
    size_t species_sha_capacity,
    OMXOrbital *orbitals,
    size_t orbital_capacity)
{
    OMXOrbital *scratch=NULL;
    size_t atom,i,shell,radial,comp,offset;
    OMXStatus status=OMX_OK;
    int l;
    if (!input || !scf || !species_pao_sha256 || !orbitals)
        return OMX_E_NULL;
    if (scf->spin!=0) return OMX_E_UNSUPPORTED;
    if (!input->n_ao || !input->n_atom || !input->n_species ||
        input->n_ao!=scf->n_ao || input->n_atom!=scf->n_atom ||
        !input->atoms || !input->species || !input->ao_offsets ||
        !scf->ao_offsets || !scf->ao_per_atom || !scf->positions_bohr)
        return OMX_E_RANGE;
    if (species_sha_capacity<input->n_species ||
        orbital_capacity<input->n_ao)
        return OMX_E_CAPACITY;
    if (input->n_ao>SIZE_MAX/sizeof(*scratch))
        return OMX_E_OVERFLOW;
    for (i=0;i<input->n_species;++i) {
        if (!valid_sha(species_pao_sha256[i]))
            return OMX_E_RANGE;
    }
    if (input->ao_offsets[0]!=0 || scf->ao_offsets[0]!=0 ||
        input->ao_offsets[input->n_atom]!=input->n_ao ||
        scf->ao_offsets[input->n_atom]!=input->n_ao)
        return OMX_E_RANGE;
    scratch=(OMXOrbital *)calloc(input->n_ao,sizeof(*scratch));
    if (!scratch)
        return OMX_E_MEMORY;
    offset=0;
    for (atom=0;atom<input->n_atom;++atom) {
        const OMXInputAtom *site=&input->atoms[atom];
        const OMXInputSpecies *sp;
        if (site->species_index>=input->n_species) {
            status=OMX_E_RANGE;goto done;
        }
        sp=&input->species[site->species_index];
        if (!sp->shells || !sp->n_shells ||
            input->ao_offsets[atom]!=offset ||
            scf->ao_offsets[atom]!=offset ||
            scf->ao_per_atom[atom]!=sp->n_ao ||
            sp->n_ao>input->n_ao-offset) {
            status=OMX_E_RANGE;goto done;
        }
        for (i=0;i<3;++i) {
            double cart=0.0;
            size_t j;
            if (!isfinite(site->fractional[i])) {
                status=OMX_E_NONFINITE;goto done;
            }
            for (j=0;j<3;++j)
                cart+=site->fractional[j]*input->direct_bohr[j][i];
            if (!isfinite(cart) ||
                fabs(cart-scf->positions_bohr[atom][i])>
                1e-7*fmax(1.0,fabs(cart))) {
                status=OMX_E_GEOMETRY;goto done;
            }
        }
        for (l=0;l<=3;++l) {
            size_t found=0;
            const OMXInputBasisShell *sh=NULL;
            for (shell=0;shell<sp->n_shells;++shell) {
                if (sp->shells[shell].angular_l==l) {
                    ++found;sh=&sp->shells[shell];
                } else if (sp->shells[shell].angular_l<0 ||
                           sp->shells[shell].angular_l>3) {
                    status=OMX_E_UNSUPPORTED;goto done;
                }
            }
            if (found>1) {
                status=OMX_E_DUPLICATE;goto done;
            }
            if (!found) continue;
            if (sh->n_radial==0) {status=OMX_E_RANGE;goto done;}
            for (radial=0;radial<sh->n_radial;++radial) {
                for (comp=0;comp<2u*(size_t)l+1u;++comp) {
                    OMXOrbital *o;
                    if (offset>=input->n_ao) {
                        status=OMX_E_RANGE;goto done;
                    }
                    o=&scratch[offset++];
                    o->atom_index=atom;
                    o->species_index=site->species_index;
                    o->l=l;
                    o->m=(int)comp-l;
                    o->radial_index=radial;
                    o->pao_sha256=species_pao_sha256[site->species_index];
                }
            }
        }
        if (offset!=input->ao_offsets[atom+1]) {
            status=OMX_E_RANGE;goto done;
        }
    }
    if (offset!=input->n_ao) {status=OMX_E_RANGE;goto done;}
    memcpy(orbitals,scratch,input->n_ao*sizeof(*scratch));
done:
    free(scratch);
    return status;
}
