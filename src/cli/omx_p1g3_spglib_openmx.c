/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_spglib.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* An additive adapter: physical cell/atom metadata comes from the existing
 * validated OpenMX and SCFOUT readers. It does not parse any new schema. */
OMXStatus omx_spglib_crystal_from_openmx(
    const OMXInputOpenMX *input,const OMXInputSCFOUT *scf,
    OMXCrystal *out,double (**out_frac)[3],size_t **out_types)
{
    OMXCrystal value={0};
    double (*positions)[3]=NULL;
    size_t *species=NULL;
    OMXStatus st;
    size_t i,j;
    char error[256]={0};
    if(!input || !scf || !out || !out_frac || !out_types)
        return OMX_E_NULL;
    if(out->n_atom || out->atom_frac || out->atom_species ||
       *out_frac || *out_types)
        return OMX_E_RANGE;
    if(!input->n_atom || !input->n_species || !input->atoms ||
       !input->species || !input->ao_offsets || !scf->positions_bohr ||
       !scf->ao_per_atom || !scf->ao_offsets)
        return OMX_E_NULL;
    if(input->n_atom>SIZE_MAX/sizeof(*positions) ||
       input->n_atom>SIZE_MAX/sizeof(*species))
        return OMX_E_OVERFLOW;
    st=omx_verify_scfout_input(input,scf,error,sizeof(error));
    if(st!=OMX_OK)return st;
    positions=(double (*)[3])calloc(input->n_atom,sizeof(*positions));
    species=(size_t *)calloc(input->n_atom,sizeof(*species));
    if(!positions || !species) {
        st=OMX_E_MEMORY;goto done;
    }
    value.n_atom=input->n_atom;
    value.n_species=input->n_species;
    value.atom_capacity=input->n_atom;
    value.species_capacity=input->n_atom;
    value.atom_frac=(const double (*)[3])positions;
    value.atom_species=species;
    for(i=0;i<3;++i)
        for(j=0;j<3;++j) {
            value.direct_bohr[i][j]=scf->direct_bohr[i][j];
            value.reciprocal_inv_bohr[i][j]=scf->reciprocal_inv_bohr[i][j];
        }
    for(i=0;i<input->n_atom;++i) {
        if(input->atoms[i].species_index>=input->n_species) {
            st=OMX_E_RANGE;goto done;
        }
        species[i]=input->atoms[i].species_index;
        for(j=0;j<3;++j)
            positions[i][j]=input->atoms[i].fractional[j];
    }
    st=omx_validate_crystal(&value);
    if(st==OMX_OK) {
        *out=value;
        *out_frac=positions;
        *out_types=species;
        positions=NULL;species=NULL;
    }
done:
    free(positions);
    free(species);
    return st;
}
