/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_native_metadata.h"

#include <math.h>
#include <stdint.h>
#include <sys/types.h>

static int private_empty(FILE *f)
{
    return f && fseeko(f, 0, SEEK_END) == 0 &&
           ftello(f) == (off_t)0 &&
           fseeko(f, 0, SEEK_SET) == 0;
}

static int finite_lattice(const double a[3][3])
{
    double det;
    size_t i,j;
    for(i=0;i<3;++i)
        for(j=0;j<3;++j)
            if(!isfinite(a[i][j])) return 0;
    det =
        a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1]) -
        a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0]) +
        a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
    return isfinite(det) && fabs(det)>1e-12;
}

OMXStatus omx_p1g23_write_native_metadata(
    const OMXP1G23NativeMetadata *r)
{
    FILE *f[5];
    OMXStatus st;
    size_t n, k, i, j;
    if(!r || !r->scf || !r->kpoints || !r->eigen_ha ||
       !r->centers_bohr || !r->completed_irr)
        return OMX_E_NULL;
    if(!r->n_band || !r->n_cwf || !r->kpoints->n_irr ||
       r->scf->spin!=0 || r->kpoints->n_irr>SIZE_MAX/r->n_band ||
       r->centers_capacity<r->n_cwf ||
       !isfinite(r->pw_cutoff_ry) || r->pw_cutoff_ry<=0 ||
       !isfinite(r->fermi_ha) || !isfinite(r->total_energy_ha) ||
       !finite_lattice(r->scf->direct_bohr))
        return OMX_E_RANGE;
    if(r->n_band>r->scf->n_ao || r->n_cwf>r->scf->n_ao)
        return OMX_E_RANGE;
    n=r->kpoints->n_irr*r->n_band;
    if(n>r->eigen_capacity) return OMX_E_CAPACITY;
    st=omx_validate_kpoint_set(r->kpoints);
    if(st!=OMX_OK) return st;
    f[0]=r->lattice;f[1]=r->sample_k;f[2]=r->eigenvalue;
    f[3]=r->bandcalc;f[4]=r->wan_center;
    for(i=0;i<5;++i) {
        if(!private_empty(f[i])) return OMX_E_RANGE;
        for(j=0;j<i;++j)
            if(f[j]==f[i]) return OMX_E_RANGE;
    }
    for(i=0;i<n;++i)
        if(!isfinite(r->eigen_ha[i])) return OMX_E_NONFINITE;
    for(i=0;i<r->n_cwf;++i)
        for(j=0;j<3;++j)
            if(!isfinite(r->centers_bohr[i][j]))
                return OMX_E_NONFINITE;

    /* The native Reader expects direct lattice vectors by row, in Bohr. */
    for(i=0;i<3;++i)
        if(fprintf(f[0],"%.17e %.17e %.17e\n",
                   r->scf->direct_bohr[i][0],
                   r->scf->direct_bohr[i][1],
                   r->scf->direct_bohr[i][2])<0)
            return OMX_E_RANGE;
    if(fprintf(f[1],"%zu\n",r->kpoints->n_irr)<0)
        return OMX_E_RANGE;
    for(k=0;k<r->kpoints->n_irr;++k)
        if(fprintf(f[1],"%.17e %.17e %.17e\n",
                   r->kpoints->irreducible[k].fractional[0],
                   r->kpoints->irreducible[k].fractional[1],
                   r->kpoints->irreducible[k].fractional[2])<0)
            return OMX_E_RANGE;
    if(fprintf(f[2],"%zu\n",r->n_band)<0)
        return OMX_E_RANGE;
    for(k=0;k<r->kpoints->n_irr;++k)
        for(i=0;i<r->n_band;++i)
            if(fprintf(f[2],"%.17e\n",
                       r->eigen_ha[k*r->n_band+i])<0)
                return OMX_E_RANGE;
    if(fprintf(f[3],"%.17e\n%.17e\n%.17e\n",
               r->pw_cutoff_ry, r->fermi_ha,
               r->total_energy_ha)<0)
        return OMX_E_RANGE;
    /* Official calc_intW/J discard exactly two center header lines. */
    if(fputs("#Wannier center: source-attested scalar CWF\n"
             "#1:x, 2:y, 3:z (Cartesian Bohr)\n",f[4])==EOF)
        return OMX_E_RANGE;
    for(i=0;i<r->n_cwf;++i)
        if(fprintf(f[4],"%.17e %.17e %.17e\n",
                   r->centers_bohr[i][0],r->centers_bohr[i][1],
                   r->centers_bohr[i][2])<0)
            return OMX_E_RANGE;
    for(i=0;i<5;++i)
        if(fflush(f[i])!=0 || ferror(f[i])) return OMX_E_RANGE;
    *r->completed_irr=r->kpoints->n_irr;
    return OMX_OK;
}
