/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_pao_pw.h"
#include "omx_p1g23_omp_evidence.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#define TWO_PI 6.283185307179586476925286766559
#define FOUR_PI 12.566370614359172953850573533118

static int finite3(const double p[3])
{
    return isfinite(p[0]) && isfinite(p[1]) && isfinite(p[2]);
}

static const OMXInputPAOSection *section(const OMXInputPAO *p, int l)
{
    size_t i;
    for (i = 0; i < p->n_sections; ++i)
        if (p->sections[i].angular_l == l) return &p->sections[i];
    return NULL;
}

/* M3: OpenMX Set_Orbitals_Grid.c real-harmonic component convention. */
static void harmonic(int l, const double q[3], double y[7])
{
    double x = q[0], v = q[1], z = q[2];
    size_t i;
    for (i = 0; i < 7; ++i) y[i] = 0.0;
    if (l == 0) y[0] = 0.282094791773878;
    else if (l == 1) {
        y[0] = 0.48860251190292*x;
        y[1] = 0.48860251190292*v;
        y[2] = 0.48860251190292*z;
    } else if (l == 2) {
        y[0] = 0.94617469575756*z*z-0.31539156525252;
        y[1] = 0.54627421529604*(x*x-v*v);
        y[2] = 1.09254843059208*x*v;
        y[3] = 1.09254843059208*x*z;
        y[4] = 1.09254843059208*v*z;
    } else if (l == 3) {
        y[0] = 0.373176332590116*(5.0*z*z*z-3.0*z);
        y[1] = 0.457045799464466*x*(5.0*z*z-1.0);
        y[2] = 0.457045799464466*v*(5.0*z*z-1.0);
        y[3] = 1.44530572132028*z*(x*x-v*v);
        y[4] = 2.89061144264055*x*v*z;
        y[5] = 0.590043589926644*x*(x*x-3.0*v*v);
        y[6] = 0.590043589926644*v*(3.0*x*x-v*v);
    }
}

/* M3: stable small-x series and recursion for j_l, l <= 3. */
static double bessel(int l, double x)
{
    double j0, j1, j2;
    if (x < 0.6) {
        double term = 1.0, sum;
        int j, m;
        for (j = 0; j < l; ++j) term *= x/(2*j+3);
        sum = term;
        for (m = 0; m < 40; ++m) {
            term *= (-x*x)/(2.0*(m+1)*(2*l+2*m+3));
            sum += term;
            if (fabs(term) < 1e-17*fmax(1.0,fabs(sum))) break;
        }
        return sum;
    }
    j0 = sin(x)/x;
    if (l == 0) return j0;
    j1 = sin(x)/(x*x)-cos(x)/x;
    if (l == 1) return j1;
    j2 = 3.0*j1/x-j0;
    if (l == 2) return j2;
    return 5.0*j2/x-j1;
}

static OMXStatus radial_integral(const OMXInputPAOSection *s, int l,
                                 size_t shell, double q, double *result)
{
    size_t i;
    double total = 0.0, previous = 0.0;
    if (!s || !result || shell >= s->n_radial || s->n_grid < 2 ||
        !s->radius_bohr || !s->values) return OMX_E_RANGE;
    for (i = 0; i < s->n_grid; ++i) {
        double r = s->radius_bohr[i], term;
        if (!isfinite(r) || r <= 0.0 ||
            (i && r <= s->radius_bohr[i-1])) return OMX_E_RANGE;
        term = r*r*s->values[i*s->n_radial+shell]*bessel(l,q*r);
        if (!isfinite(term)) return OMX_E_NONFINITE;
        if (i) total += 0.5*(term+previous)*(r-s->radius_bohr[i-1]);
        previous = term;
    }
    if (!isfinite(total)) return OMX_E_NONFINITE;
    *result = total;
    return OMX_OK;
}

/* Each row owns its scratch and writes only its own G-major slice.
 * The radial quadrature and AO order are identical to the serial kernel. */
static OMXStatus build_g_row(const OMXPAOPWBuild *req,
    const OMXInputSCFOUT *scf,const OMXInputOpenMX *m,const OMXGList *gl,
    double scale,size_t ig,OMXInputComplex *work)
{
    size_t i,j,a,l,shell,component,mu;
    OMXStatus st=OMX_OK;
    {
        double q[3] = {0.0,0.0,0.0}, dir[3] = {0.0,0.0,0.0};
        double qabs;
        for (j = 0; j < 3; ++j)
            for (i = 0; i < 3; ++i)
                q[j] += (req->k_frac[i]+(double)gl->g[ig].v[i]) *
                        scf->reciprocal_inv_bohr[i][j];
        qabs = hypot(hypot(q[0],q[1]),q[2]);
        if (!isfinite(qabs)) return OMX_E_NONFINITE;
        if (qabs)
            for (j = 0; j < 3; ++j) dir[j] = q[j]/qabs;
        mu = 0;
        for (a = 0; a < m->n_atom && st == OMX_OK; ++a) {
            const OMXInputAtom *atom = &m->atoms[a];
            const OMXInputSpecies *sp = &m->species[atom->species_index];
            const OMXInputPAO *p = &req->species_pao[atom->species_index];
            double theta = 0.0, ct, sn;
            for (j = 0; j < 3; ++j)
                theta += q[j]*scf->positions_bohr[a][j];
            ct = cos(theta);
            sn = sin(theta);
            for (l = 0; l <= 3 && st == OMX_OK; ++l) {
                const OMXInputPAOSection *sec = section(p,(int)l);
                size_t n_radial = 0;
                double yy[7];
                for (i = 0; i < sp->n_shells; ++i)
                    if (sp->shells[i].angular_l == (int)l)
                        n_radial = sp->shells[i].n_radial;
                harmonic((int)l,dir,yy);
                for (shell = 0; shell < n_radial && st == OMX_OK; ++shell) {
                    double R;
                    st = radial_integral(sec,(int)l,shell,qabs,&R);
                    if (st != OMX_OK) break;
                    for (component = 0; component < 2*l+1; ++component) {
                        double v = scale*yy[component]*R, re, im;
                        OMXInputComplex *out = &work[ig*m->n_ao+mu++];
                        if (l == 0) {re=v; im=0.0;}
                        else if (l == 1) {re=0.0; im=-v;}
                        else if (l == 2) {re=-v; im=0.0;}
                        else {re=0.0; im=v;}
                        out->real = ct*re + sn*im;
                        out->imag = ct*im - sn*re;
                        if (!isfinite(out->real) || !isfinite(out->imag)) {
                            st = OMX_E_NONFINITE;
                            break;
                        }
                    }
                    if (st != OMX_OK) break;
                }
            }
        }
        if (mu != m->n_ao && st == OMX_OK) st = OMX_E_RANGE;
    }
    return st;
}

OMXStatus omx_pao_pw_build(const OMXPAOPWBuild *req)
{
    const OMXInputSCFOUT *scf;
    const OMXInputOpenMX *m;
    const OMXGList *gl;
    OMXInputComplex *work = NULL;
    size_t i, j, a, ig, mu, count;
    double volume, scale;
    OMXStatus st = OMX_OK;

    if (!req || !req->scf || !req->input || !req->species_pao ||
        !req->g_list || !req->b_ga) return OMX_E_NULL;
    scf = req->scf;
    m = req->input;
    gl = req->g_list;
    if (scf->spin != 0) return OMX_E_UNSUPPORTED;
    if (!m->n_species || !m->n_atom || !m->n_ao ||
        m->n_ao != scf->n_ao || m->n_atom != scf->n_atom ||
        req->pao_capacity < m->n_species || !m->atoms || !m->species ||
        !m->ao_offsets || !scf->ao_offsets || !scf->ao_per_atom ||
        !scf->positions_bohr || !gl->g || !gl->n_g)
        return OMX_E_RANGE;
    if (!finite3(req->k_frac)) return OMX_E_NONFINITE;
    st = omx_checked_multiply(gl->n_g,m->n_ao,&count);
    if (st != OMX_OK) return st;
    if (gl->capacity < gl->n_g || req->b_capacity < count)
        return OMX_E_CAPACITY;
    if (count > SIZE_MAX/sizeof(*work)) return OMX_E_OVERFLOW;
    /* Unit and reciprocal lattice source checks. */
    {
        const double (*d)[3] = scf->direct_bohr;
        const double (*r)[3] = scf->reciprocal_inv_bohr;
        for (i = 0; i < 3; ++i) {
            for (j = 0; j < 3; ++j) {
                size_t h;
                double dot = 0.0;
                if (!isfinite(d[i][j]) || !isfinite(r[i][j]) ||
                    !isfinite(m->direct_bohr[i][j]) ||
                    fabs(d[i][j]-m->direct_bohr[i][j]) >
                    1e-7*fmax(1.0,fabs(d[i][j])))
                    return OMX_E_GEOMETRY;
                for (h = 0; h < 3; ++h) dot += d[i][h]*r[j][h];
                if (fabs(dot-(i==j ? TWO_PI : 0.0)) > 1e-8)
                    return OMX_E_GEOMETRY;
            }
        }
        volume = d[0][0]*(d[1][1]*d[2][2]-d[1][2]*d[2][1])
               - d[0][1]*(d[1][0]*d[2][2]-d[1][2]*d[2][0])
               + d[0][2]*(d[1][0]*d[2][1]-d[1][1]*d[2][0]);
        /* Physical cell volume is positive also for left-handed bases. */
        volume = fabs(volume);
        if (!(volume > 1e-12) || !isfinite(volume)) return OMX_E_GEOMETRY;
    }
    /* Check source atom/AO order and all PAO radial channels before I/O. */
    mu = 0;
    for (a = 0; a < m->n_atom; ++a) {
        const OMXInputAtom *atom = &m->atoms[a];
        const OMXInputSpecies *sp;
        const OMXInputPAO *p;
        size_t local = 0;
        if (atom->species_index >= m->n_species) return OMX_E_RANGE;
        sp = &m->species[atom->species_index];
        p = &req->species_pao[atom->species_index];
        if (scf->ao_offsets[a] != mu || m->ao_offsets[a] != mu ||
            scf->ao_per_atom[a] != sp->n_ao) return OMX_E_RANGE;
        if (!finite3(atom->fractional)) return OMX_E_NONFINITE;
        for (i = 0; i < 3; ++i) {
            double xyz = 0.0;
            for (j = 0; j < 3; ++j)
                xyz += atom->fractional[j]*scf->direct_bohr[j][i];
            if (!isfinite(xyz) || !isfinite(scf->positions_bohr[a][i]) ||
                fabs(xyz-scf->positions_bohr[a][i]) >
                1e-7*fmax(1.0,fabs(xyz))) return OMX_E_GEOMETRY;
        }
        for (i = 0; i < sp->n_shells; ++i) {
            int ll = sp->shells[i].angular_l;
            const OMXInputPAOSection *sec;
            if (ll < 0 || ll > 3) return OMX_E_UNSUPPORTED;
            for (j = 0; j < i; ++j)
                if (ll == sp->shells[j].angular_l) return OMX_E_DUPLICATE;
            sec = section(p,ll);
            if (!sec || sec->n_radial < sp->shells[i].n_radial)
                return OMX_E_RANGE;
            if (sp->shells[i].n_radial >
                (SIZE_MAX-local)/(2*(size_t)ll+1))
                return OMX_E_OVERFLOW;
            local += sp->shells[i].n_radial*(2*(size_t)ll+1);
        }
        if (local != sp->n_ao || local > m->n_ao-mu)
            return OMX_E_RANGE;
        mu += local;
    }
    if (mu != m->n_ao) return OMX_E_RANGE;
    for (ig = 0; ig < gl->n_g; ++ig)
        for (j = 0; j < ig; ++j)
            if (gl->g[ig].v[0] == gl->g[j].v[0] &&
                gl->g[ig].v[1] == gl->g[j].v[1] &&
                gl->g[ig].v[2] == gl->g[j].v[2]) return OMX_E_DUPLICATE;

    work = calloc(count,sizeof(*work));
    if (!work) return OMX_E_MEMORY;
    scale = FOUR_PI/sqrt(volume);
    /* Select the first failing G row deterministically. Do not expose any
     * partial PAO buffer to the caller on failure. */
    size_t failed_row=gl->n_g;
    int team=0;
    static atomic_flag reported=ATOMIC_FLAG_INIT;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) default(none) shared(req,scf,m,gl,scale,work,failed_row,st,team)
#endif
    for (size_t row=0;row<gl->n_g;++row) {
        if(row==0)team=omx_p1g23_actual_team();
        OMXStatus row_status=build_g_row(req,scf,m,gl,scale,row,work);
        if(row_status!=OMX_OK) {
#ifdef _OPENMP
#pragma omp critical(omx_pao_pw_error)
#endif
            {
                if(row<failed_row){failed_row=row;st=row_status;}
            }
        }
    }
    if(st==OMX_OK)st=omx_p1g23_omp_evidence(team,gl->n_g,"PAO_PW",&reported);
    if (st == OMX_OK)
        for (i = 0; i < count; ++i) req->b_ga[i] = work[i];
    free(work);
    return st;
}
