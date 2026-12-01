/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_openmx_dat.h"
#include "omx_text_util.h"

#include <math.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define BOHR_PER_ANGSTROM (1.0 / OMX_OPENMX_BOHR_RADIUS_ANGSTROM)

typedef struct {
    size_t species, atoms, lattice;
    size_t species_rows, atom_rows, lattice_rows;
    int species_active, atom_active, lattice_active;
    int atom_unit, lattice_unit;
    int seen_spin, seen_soc, seen_cwf, seen_kgrid;
    int extension_opted_in;
    int seen_guide, seen_window, seen_window_values;
    int seen_energy_decomposition;
    unsigned int seen_official_cwf_scalar;
    size_t plot_supercells[3]; /* Official Input_std.c (2*n+1)<=kgrid */
    size_t source_bytes;
} InputState;

static OMXStatus fail(char *error, size_t cap, OMXStatus code,
                      const char *why)
{
    if (error && cap) (void)snprintf(error, cap, "OpenMX input: %s", why);
    return code;
}

void omx_openmx_input_free(OMXInputOpenMX *m)
{
    size_t i;
    if (!m) return;
    for (i = 0; i < m->n_species; ++i) {
        free(m->species[i].label);
        free(m->species[i].pao_stem);
        free(m->species[i].shells);
        free(m->species[i].cwf_ao_radial_mask);
    }
    free(m->species);
    free(m->atoms);
    free(m->ao_offsets);
    free(m->mo_group_per_atom);
    free(m->mo_selection_per_group);
    memset(m, 0, sizeof(*m));
}

static char *duplicate(const char *s)
{
    size_t n = strlen(s);
    char *p = (char *)malloc(n + 1);
    if (p) memcpy(p, s, n + 1);
    return p;
}

static int word(const char **pos, char *dst, size_t capacity)
{
    const char *s = *pos;
    size_t n = 0;
    while (isspace((unsigned char)*s)) ++s;
    if (*s == 0 || *s == '#' || *s == '!') return 0;
    while (*s && !isspace((unsigned char)*s) && *s != '#' && *s != '!') {
        if (n + 1 >= capacity) return -1;
        dst[n++] = *s++;
    }
    dst[n] = 0;
    *pos = s;
    return 1;
}

static int is_name(const char *s)
{
    if (!*s || !strcmp(s, ".") || !strcmp(s, "..")) return 0;
    for (; *s; ++s)
        if (!(isalnum((unsigned char)*s) || *s == '-' || *s == '_' ||
              *s == '.' || *s == '+')) return 0;
    return 1;
}

static int basis(OMXInputSpecies *sp, const char *name)
{
    static const char letters[] = "spdfghik";
    const char *sep = strrchr(name, '-');
    const char *p;
    char stem[256];
    size_t n, count = 0;
    if (!sep) return 0;
    n = (size_t)(sep - name);
    if (n == 0 || n >= sizeof(stem)) return 0;
    memcpy(stem, name, n);
    stem[n] = 0;
    if (!is_name(stem)) return 0;
    sp->pao_stem = duplicate(stem);
    if (!sp->pao_stem) return 0;
    p = sep + 1;
    while (*p) {
        const char *letter = strchr(letters, *p++);
        size_t radial = 0, ao_for_shell, total;
        OMXInputBasisShell *next;
        if (!letter || *p < '0' || *p > '9') return 0;
        while (*p >= '0' && *p <= '9') {
            size_t digit = (size_t)(*p++ - '0');
            if (radial > (SIZE_MAX - digit) / 10) return 0;
            radial = radial * 10 + digit;
        }
        {
            size_t k;
            for (k = 0; k < count; ++k)
                if (sp->shells[k].angular_l == (int)(letter - letters))
                    return 0;
        }
        if (radial == 0 ||
            omx_checked_multiply(radial,
                  2 * (size_t)(letter - letters) + 1, &ao_for_shell) != OMX_OK ||
            sp->n_ao > SIZE_MAX - ao_for_shell ||
            count == SIZE_MAX / sizeof(*next)) return 0;
        total = sp->n_ao + ao_for_shell;
        next = (OMXInputBasisShell *)realloc(
                    sp->shells, (count + 1) * sizeof(*next));
        if (!next) return 0;
        sp->shells = next;
        next[count].angular_l = (int)(letter - letters);
        next[count].n_radial = radial;
        sp->n_shells = ++count;
        sp->n_ao = total;
    }
    return count != 0;
}

static int lattice_reciprocal(const double a[3][3], double b[3][3])
{
    const double twopi = 2.0 * acos(-1.0);
    double cof[3][3], det, scale = 0;
    size_t i, j, k;
    for (i = 0; i < 3; ++i) {
        size_t y = (i + 1) % 3, z = (i + 2) % 3;
        cof[i][0] = a[y][1] * a[z][2] - a[y][2] * a[z][1];
        cof[i][1] = a[y][2] * a[z][0] - a[y][0] * a[z][2];
        cof[i][2] = a[y][0] * a[z][1] - a[y][1] * a[z][0];
        for (j = 0; j < 3; ++j) scale += fabs(a[i][j]);
    }
    det = a[0][0]*cof[0][0]+a[0][1]*cof[0][1]+a[0][2]*cof[0][2];
    if (scale == 0 || !isfinite(det) ||
        fabs(det) < 1e-12 * scale * scale * scale) return 0;
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            b[i][j] = twopi * cof[i][j] / det;
            if (!isfinite(b[i][j])) return 0;
        }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            double dot = 0;
            for (k = 0; k < 3; ++k) dot += a[i][k] * b[j][k];
            if (fabs(dot - (i == j ? twopi : 0.0)) > 1e-8) return 0;
        }
    return 1;
}

static OMXStatus parse_species(OMXInputOpenMX *m, InputState *s,
                               const char *row, char *error, size_t cap)
{
    char name[256], basis_name[512], vps[512];
    const char *p = row;
    size_t i;
    OMXInputSpecies *sp;
    if (s->species_rows == s->species ||
        word(&p, name, sizeof(name)) != 1 ||
        word(&p, basis_name, sizeof(basis_name)) != 1 ||
        word(&p, vps, sizeof(vps)) != 1 || !omx_text_end(p) ||
        !is_name(name)) return fail(error, cap, OMX_E_RANGE,
                                    "invalid species definition");
    for (i = 0; i < s->species_rows; ++i)
        if (!strcmp(name, m->species[i].label))
            return fail(error, cap, OMX_E_DUPLICATE, "duplicate species");
    sp = &m->species[s->species_rows];
    sp->label = duplicate(name);
    if (!sp->label) return fail(error, cap, OMX_E_MEMORY, "species name allocation");
    if (!basis(sp, basis_name))
        return fail(error, cap, OMX_E_UNSUPPORTED,
                    "unsupported AO basis specification");
    ++s->species_rows;
    return OMX_OK;
}

static OMXStatus parse_atom(OMXInputOpenMX *m, InputState *s,
                            const char *row, char *error, size_t cap)
{
    char label[256];
    const char *p = row;
    size_t index, i;
    OMXInputAtom *atom;
    if (s->atom_rows == s->atoms ||
        omx_text_index(&p, &index) != 1 ||
        index != s->atom_rows + 1 ||
        word(&p, label, sizeof(label)) != 1)
        return fail(error, cap, OMX_E_RANGE, "invalid atom index/label");
    atom = &m->atoms[s->atom_rows];
    atom->species_index = SIZE_MAX;
    for (i = 0; i < m->n_species; ++i)
        if (m->species[i].label && !strcmp(label, m->species[i].label)) {
            atom->species_index = i;
            break;
        }
    if (atom->species_index == SIZE_MAX)
        return fail(error, cap, OMX_E_RANGE, "unknown atom species");
    for (i = 0; i < 3; ++i)
        if (omx_text_double(&p, &atom->fractional[i]) != 1)
            return fail(error, cap, OMX_E_NONFINITE,
                        "invalid atom coordinate");
    /* Spin populations may follow coordinates in OpenMX input. */
    ++s->atom_rows;
    return OMX_OK;
}

static OMXStatus parse_vector(OMXInputOpenMX *m, InputState *s,
                              const char *row, char *error, size_t cap)
{
    size_t i;
    const char *p = row;
    if (s->lattice_rows >= 3)
        return fail(error, cap, OMX_E_RANGE, "excess lattice rows");
    for (i = 0; i < 3; ++i)
        if (omx_text_double(&p, &m->direct_bohr[s->lattice_rows][i]) != 1)
            return fail(error, cap, OMX_E_GEOMETRY, "invalid lattice row");
    if (!omx_text_end(p))
        return fail(error, cap, OMX_E_RANGE, "extra lattice coordinates");
    ++s->lattice_rows;
    return OMX_OK;
}

static int key_value(char *line, char **name, char **value)
{
    char *p = line;
    while (*p && !isspace((unsigned char)*p)) ++p;
    if (*p == 0) return 0;
    *p++ = 0;
    *name = line;
    *value = omx_text_trim(p);
    /* Standard OpenMX scalar settings allow trailing #/! comments. */
    for (p = *value; *p; ++p) {
        if (*p == '#' || *p == '!') {
            *p = 0;
            break;
        }
    }
    *value = omx_text_trim(*value);
    return 1;
}

static int unit(const char *s)
{
    if (!strcmp(s, "Frac") || !strcmp(s, "frac") ||
        !strcmp(s, "FRAC")) return 1;
    if (!strcmp(s, "Bohr") || !strcmp(s, "bohr") ||
        !strcmp(s, "AU") || !strcmp(s, "au")) return 2;
    if (!strcmp(s, "Ang") || !strcmp(s, "ang")) return 3;
    return 0;
}

static int state_switch(int *seen, const char *value, const char *want)
{
    if (*seen) return 0;
    *seen = 1;
    return strcmp(value, want) == 0;
}

/* OpenMX 4.0.1 Input_std.c: official CWF scalar keys that are
 * source-ABI validated here but not used as physical KS/CWF metadata.
 * Type and arity must still match the native input_{logical,int,intv,
 * double,doublev} contracts. */
static OMXStatus validate_official_cwf_scalar(
    const char *name, const char *value, InputState *state,
    char *error, size_t cap)
{
    static const char *keys[] = {
        "CWF.Dis.vs.H", "CWF.Plot.SuperCells",
        "CWF.Wannier90.fileout",
        "CWF.disentangling.Erange.Bottom",
        "CWF.disentangling.Erange.Top",
        "CWF.disentangling.smearing.bound",
        "CWF.disentangling.smearing.kBT",
        "CWF.disentangling.smearing.kBT0",
        "CWF.disentangling.smearing.kBT1",
        "CWF.fileout.Num", "CWF.fileout.flag"
    };
    size_t i, n;
    const char *p = value;
    for (i = 0; i < sizeof(keys) / sizeof(keys[0]); ++i)
        if (!strcmp(name, keys[i])) break;
    if (i == sizeof(keys) / sizeof(keys[0]))
        return fail(error, cap, OMX_E_UNSUPPORTED,
                    "unregistered or unknown experimental CWF setting");
    if (state->seen_official_cwf_scalar & (1U << i))
        return fail(error, cap, OMX_E_DUPLICATE,
                    "duplicate official OpenMX CWF scalar setting");
    state->seen_official_cwf_scalar |= 1U << i;
    if (i == 0 || i == 2 || i == 10) {
        if (strcmp(value, "on") && strcmp(value, "off"))
            return fail(error, cap, OMX_E_RANGE,
                        "invalid OpenMX CWF logical (on/off) setting");
        return OMX_OK;
    }
    n = (i == 1) ? 3 : ((i == 6) ? 2 : 1);
    {
        size_t field;
        for (field = 0; field < n; ++field) {
            if (i == 1 || i == 9) {
                size_t index;
                if (omx_text_index(&p, &index) != 1 ||
                    index > (size_t)INT_MAX)
                    return fail(error, cap, OMX_E_RANGE,
                                "invalid OpenMX CWF native integer setting");
                if (i == 1) state->plot_supercells[field] = index;
            } else {
                double scalar;
                if (omx_text_double(&p, &scalar) != 1)
                    return fail(error, cap, OMX_E_RANGE,
                                "invalid OpenMX CWF real setting");
            }
        }
    }
    if (!omx_text_end(p))
        return fail(error, cap, OMX_E_RANGE,
                    "wrong OpenMX CWF scalar arity");
    return OMX_OK;
}

static int extension_matches(const char *name,
                             const OMXInputExtension *extension)
{
    size_t n;
    if (!extension) return 0;
    if (!strcmp(name, extension->control_key)) return 1;
    n = strlen(extension->namespace_prefix);
    return !strncmp(name, extension->namespace_prefix, n);
}

static OMXStatus parse_setting(OMXInputOpenMX *m, InputState *s,
                               char *row, const OMXInputExtension *extension,
                               char *error, size_t cap)
{
    char *name, *value;
    const char *p;
    size_t parsed, i;
    if (!key_value(row, &name, &value)) return OMX_OK;
    if (extension_matches(name, extension)) {
        OMXStatus st = extension->on_setting(
            name, value, extension->context, error, cap);
        if (st == OMX_OK && !strcmp(name, extension->control_key) &&
            !strcmp(value, "on")) s->extension_opted_in = 1;
        return st;
    }
    if (!strcmp(name, "Species.Number") ||
        !strcmp(name, "Atoms.Number")) {
        int species = !strcmp(name, "Species.Number");
        p = value;
        if ((species ? s->species : s->atoms) ||
            omx_text_index(&p, &parsed) != 1 ||
            parsed == 0 || parsed > s->source_bytes ||
            !omx_text_end(p))
            return fail(error, cap, OMX_E_RANGE, "invalid/duplicate count");
        if (species) {
            if (parsed > SIZE_MAX / sizeof(*m->species))
                return fail(error, cap, OMX_E_OVERFLOW, "species size overflow");
            m->n_species = s->species = parsed;
            m->species = (OMXInputSpecies *)calloc(parsed, sizeof(*m->species));
            if (!m->species) return fail(error, cap, OMX_E_MEMORY,
                                         "species allocation");
        } else {
            if (parsed > SIZE_MAX / sizeof(*m->atoms))
                return fail(error, cap, OMX_E_OVERFLOW, "atom size overflow");
            m->n_atom = s->atoms = parsed;
            m->atoms = (OMXInputAtom *)calloc(parsed, sizeof(*m->atoms));
            if (!m->atoms) return fail(error, cap, OMX_E_MEMORY,
                                       "atom allocation");
        }
    } else if (!strcmp(name, "Atoms.SpeciesAndCoordinates.Unit")) {
        if (s->atom_unit || !(s->atom_unit = unit(value)))
            return fail(error, cap, OMX_E_UNSUPPORTED, "invalid atom unit");
    } else if (!strcmp(name, "Atoms.UnitVectors.Unit")) {
        if (s->lattice_unit || !(s->lattice_unit = unit(value)) ||
            s->lattice_unit == 1)
            return fail(error, cap, OMX_E_UNSUPPORTED, "invalid lattice unit");
    } else if (!strcmp(name, "scf.SpinPolarization")) {
        if (!state_switch(&s->seen_spin, value, "off"))
            return fail(error, cap, OMX_E_UNSUPPORTED,
                        "requires nonmagnetic scf.SpinPolarization off");
    } else if (!strcmp(name, "scf.SpinOrbit.Coupling")) {
        if (!state_switch(&s->seen_soc, value, "off"))
            return fail(error, cap, OMX_E_UNSUPPORTED,
                        "requires SOC off");
    } else if (!strcmp(name, "CWF.Calc")) {
        if (!state_switch(&s->seen_cwf, value, "on"))
            return fail(error, cap, OMX_E_UNSUPPORTED, "CWF must be on");
        m->cwf_calc = 1;
    } else if (!strcmp(name, "CWF.Guiding.Orbitals")) {
        if (s->seen_guide)
            return fail(error, cap, OMX_E_DUPLICATE,
                        "duplicate CWF guiding mode");
        s->seen_guide = 1;
        if (!strcmp(value, "HO")) m->cwf_guide_mode = 1;
        else if (!strcmp(value, "AO")) m->cwf_guide_mode = 2;
        else if (!strcmp(value, "MO")) m->cwf_guide_mode = 3;
        else return fail(error, cap, OMX_E_UNSUPPORTED,
                         "unknown CWF guiding mode (HO/AO/MO)");
        m->cwf_guide_from_ao = m->cwf_guide_mode == 2;
    } else if (!strcmp(name, "CWF.Energy.Decomposition")) {
        if (s->seen_energy_decomposition ||
            (strcmp(value, "on") && strcmp(value, "off")))
            return fail(error, cap, OMX_E_RANGE,
                        "invalid/duplicate CWF.Energy.Decomposition");
        s->seen_energy_decomposition = 1;
        m->cwf_energy_decomposition = !strcmp(value, "on");
    } else if (!strcmp(name, "CWF.window.function")) {
        if (s->seen_window ||
            (strcmp(value, "Poly") && strcmp(value, "Fermi")))
            return fail(error, cap, OMX_E_UNSUPPORTED,
                        "invalid/duplicate Poly/Fermi window function");
        s->seen_window = 1;
        m->cwf_window_kind = !strcmp(value, "Poly") ? 1 : 2;
    } else if (!strcmp(name, "CWF.disentangling.Erange")) {
        if (s->seen_window_values)
            return fail(error, cap, OMX_E_DUPLICATE,
                        "duplicate CWF disentangling energy range");
        s->seen_window_values = 1;
        p = value;
        while (!omx_text_end(p) && m->cwf_window_value_count < 4) {
            if (omx_text_double(&p,
                  &m->cwf_window_values_ev[m->cwf_window_value_count]) != 1)
                return fail(error, cap, OMX_E_RANGE,
                            "invalid CWF energy window");
            ++m->cwf_window_value_count;
        }
        if (!omx_text_end(p) || m->cwf_window_value_count == 0)
            return fail(error, cap, OMX_E_RANGE,
                        "wrong CWF energy window dimensions");
    } else if (!strcmp(name, "scf.Kgrid")) {
        p = value;
        if (s->seen_kgrid) return fail(error, cap, OMX_E_DUPLICATE,
                                       "duplicate k grid");
        for (i = 0; i < 3; ++i)
            if (omx_text_index(&p, &m->kgrid[i]) != 1 || !m->kgrid[i])
                return fail(error, cap, OMX_E_RANGE, "invalid k grid");
        if (!omx_text_end(p))
            return fail(error, cap, OMX_E_RANGE, "invalid k-grid suffix");
        s->seen_kgrid = 1;
    } else if (!strncmp(name, "CWF.", 4)) {
        return validate_official_cwf_scalar(name, value, s, error, cap);
    }
    return OMX_OK;
}

static OMXStatus finalize(OMXInputOpenMX *m, InputState *s,
                          char *error, size_t cap)
{
    double b[3][3], lattice[3][3];
    size_t i, j, k;
    if (!s->species || !s->atoms || !s->lattice_rows ||
        s->species_rows != s->species || s->atom_rows != s->atoms ||
        s->lattice_rows != 3 || !s->atom_unit || !s->lattice_unit ||
        !s->seen_spin || !s->seen_cwf ||
        !s->seen_kgrid || !s->seen_guide)
        return fail(error, cap, OMX_E_RANGE,
                    "missing structural/physical keys or row counts");
    /* Native Input_std.c rejects CWF.Plot.SuperCells if
     * (2*plot+1)>Kspace_grid. Avoid multiplication overflow. */
    if (s->seen_official_cwf_scalar & (1U << 1))
        for (i = 0; i < 3; ++i)
            if (!m->kgrid[i] ||
                s->plot_supercells[i] > (m->kgrid[i] - 1) / 2)
                return fail(error, cap, OMX_E_RANGE,
                            "CWF.Plot.SuperCells incompatible with scf.Kgrid");
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            if (s->lattice_unit == 3)
                m->direct_bohr[i][j] *= BOHR_PER_ANGSTROM;
            lattice[i][j] = m->direct_bohr[i][j];
        }
    if (!lattice_reciprocal((const double (*)[3])lattice, b))
        return fail(error, cap, OMX_E_GEOMETRY,
                    "singular or nonfinite unit vectors");
    if (m->n_atom == SIZE_MAX)
        return fail(error, cap, OMX_E_OVERFLOW, "atom offset overflow");
    m->ao_offsets = (size_t *)calloc(m->n_atom + 1,
                                     sizeof(*m->ao_offsets));
    if (!m->ao_offsets) return fail(error, cap, OMX_E_MEMORY,
                                    "AO offset allocation");
    for (i = 0; i < m->n_atom; ++i) {
        OMXInputAtom *atom = &m->atoms[i];
        size_t count = m->species[atom->species_index].n_ao;
        if (m->ao_offsets[i] > SIZE_MAX - count)
            return fail(error, cap, OMX_E_OVERFLOW, "AO count overflow");
        m->ao_offsets[i+1] = m->ao_offsets[i] + count;
        if (s->atom_unit != 1) {
            double cart[3], frac[3] = {0, 0, 0};
            for (j = 0; j < 3; ++j) {
                cart[j] = atom->fractional[j] *
                          (s->atom_unit == 3 ? BOHR_PER_ANGSTROM : 1.0);
            }
            for (j = 0; j < 3; ++j)
                for (k = 0; k < 3; ++k)
                    frac[j] += cart[k] * b[j][k] / (2.0 * acos(-1.0));
            for (j = 0; j < 3; ++j)
                atom->fractional[j] = frac[j];
        }
        for (j = 0; j < 3; ++j) {
            if (!isfinite(atom->fractional[j]))
                return fail(error, cap, OMX_E_NONFINITE,
                            "nonfinite atomic fractional coordinate");
            /* A cancellation residual at the origin must not select the
             * neighboring AO image. Only roundoff-sized values are snapped;
             * the subsequent Cartesian source check still enforces the
             * original SCFOUT image and its Bloch phase convention. */
            if (fabs(atom->fractional[j]) <= 8.0 * DBL_EPSILON)
                atom->fractional[j] = 0.0;
            else
                atom->fractional[j] -= floor(atom->fractional[j]);
        }
    }
    m->n_ao = m->ao_offsets[m->n_atom];
    if (s->seen_window_values) {
        size_t expect = m->cwf_window_kind == 2 ? 2 : 4;
        const double *v = m->cwf_window_values_ev;
        if (m->cwf_window_value_count != expect ||
            (expect == 4 && !(v[0] < v[1] && v[1] <= v[2] &&
                               v[2] < v[3])) ||
            (expect == 2 && !(v[0] < v[1])))
            return fail(error, cap, OMX_E_RANGE,
                        "invalid Poly/Fermi CWF energy range");
    }
    return OMX_OK;
}

OMXStatus omx_openmx_input_read_ex(
    const char *path, OMXInputOpenMX *out,
    const OMXInputExtension *extension,
    char *error, size_t cap)
{
    FILE *f;
    char *line = NULL;
    size_t line_cap = 0;
    OMXInputOpenMX m = {0};
    InputState s = {0};
    OMXStatus st = OMX_E_RANGE;
    int rc;
    if (error && cap) error[0] = 0;
    if (!path || !out)
        return fail(error, cap, OMX_E_NULL, "null argument");
    if (extension &&
        (!extension->namespace_prefix || !*extension->namespace_prefix ||
         !extension->control_key || !*extension->control_key ||
         !extension->on_setting))
        return fail(error, cap, OMX_E_NULL,
                    "invalid experimental extension registration");
    memset(out, 0, sizeof(*out));
    f = fopen(path, "r");
    if (!f) return fail(error, cap, OMX_E_RANGE, "cannot open file");
    {
        long size;
        if (fseek(f, 0, SEEK_END) != 0 ||
            (size = ftell(f)) <= 0 ||
            fseek(f, 0, SEEK_SET) != 0) {
            st = fail(error, cap, OMX_E_RANGE,
                      "could not inspect input file size");
            goto done;
        }
        s.source_bytes = (size_t)size;
    }
    while ((rc = omx_text_line(f, &line, &line_cap)) == 1) {
        char *p = omx_text_trim(line);
        if (!*p || *p == '#' || *p == '!') continue;
        if (s.species_active) {
            if (!strcmp(p, "Definition.of.Atomic.Species>")) {
                s.species_active = 0;
                continue;
            }
            st = parse_species(&m, &s, p, error, cap);
        } else if (s.atom_active) {
            if (!strcmp(p, "Atoms.SpeciesAndCoordinates>")) {
                s.atom_active = 0;
                continue;
            }
            st = parse_atom(&m, &s, p, error, cap);
        } else if (s.lattice_active) {
            if (!strcmp(p, "Atoms.UnitVectors>")) {
                s.lattice_active = 0;
                continue;
            }
            st = parse_vector(&m, &s, p, error, cap);
        } else if (!strcmp(p, "<Definition.of.Atomic.Species")) {
            if (s.species_active || s.species_rows || !s.species) {
                st = fail(error, cap, OMX_E_RANGE, "bad species block");
            } else { s.species_active = 1; st = OMX_OK; }
        } else if (!strcmp(p, "<Atoms.SpeciesAndCoordinates")) {
            if (s.atom_active || s.atom_rows || !s.atoms) {
                st = fail(error, cap, OMX_E_RANGE, "bad atom block");
            } else { s.atom_active = 1; st = OMX_OK; }
        } else if (!strcmp(p, "<Atoms.UnitVectors")) {
            if (s.lattice_active || s.lattice_rows) {
                st = fail(error, cap, OMX_E_RANGE, "bad unit-vector block");
            } else { s.lattice_active = 1; st = OMX_OK; }
        } else st = parse_setting(&m, &s, p, extension, error, cap);
        if (st != OMX_OK) goto done;
    }
    if (rc < 0 || s.species_active || s.atom_active || s.lattice_active)
        st = fail(error, cap, OMX_E_RANGE, "truncated text or unclosed block");
    else st = finalize(&m, &s, error, cap);
    if (st == OMX_OK)
        st = omx_cwf_guide_blocks_read(path, &m, error, cap);
    if (st == OMX_OK && m.has_cwf_guiding_aos &&
        m.cwf_guide_mode != 3 && m.n_declared_guide == 0 &&
        !s.extension_opted_in)
        st = fail(error, cap, OMX_E_RANGE, "empty AO guiding selection");
    if (st == OMX_OK) {
        *out = m;
        memset(&m, 0, sizeof(m));
    }
done:
    free(line);
    omx_openmx_input_free(&m);
    if (fclose(f) != 0 && st == OMX_OK) {
        omx_openmx_input_free(out);
        st = fail(error, cap, OMX_E_RANGE, "close failed");
    }
    return st;
}

OMXStatus omx_openmx_input_read(const char *path, OMXInputOpenMX *out,
                               char *error, size_t cap)
{
    return omx_openmx_input_read_ex(path, out, NULL, error, cap);
}

OMXStatus omx_verify_scfout_input(const OMXInputOpenMX *input,
                                  const OMXInputSCFOUT *scf,
                                  char *error, size_t cap)
{
    size_t i, j;
    if (!input || !scf) return fail(error, cap, OMX_E_NULL,
                                    "null cross-source object");
    if (input->n_atom != scf->n_atom || input->n_ao != scf->n_ao)
        return fail(error, cap, OMX_E_RANGE,
                    "SCFOUT atom/AO count mismatch");
    for (i = 0; i < input->n_atom; ++i) {
        if (scf->ao_per_atom[i] !=
            input->species[input->atoms[i].species_index].n_ao ||
            scf->ao_offsets[i] != input->ao_offsets[i])
            return fail(error, cap, OMX_E_RANGE,
                        "SCFOUT per-atom AO/basis offset mismatch");
    }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            if (fabs(input->direct_bohr[i][j] - scf->direct_bohr[i][j])
                > 2e-7 * (1.0 + fabs(input->direct_bohr[i][j])))
                return fail(error, cap, OMX_E_GEOMETRY,
                            "SCFOUT lattice mismatch");
    for (i = 0; i < input->n_atom; ++i) {
        for (j = 0; j < 3; ++j) {
            double frac = 0, reciprocal[3][3];
            size_t k;
            if (!lattice_reciprocal(
                    (const double (*)[3])input->direct_bohr, reciprocal))
                return fail(error, cap, OMX_E_GEOMETRY, "bad lattice");
            for (k = 0; k < 3; ++k)
                frac += scf->positions_bohr[i][k] * reciprocal[j][k] /
                        (2 * acos(-1.0));
            if (fabs(frac - input->atoms[i].fractional[j] -
                     nearbyint(frac - input->atoms[i].fractional[j])) > 1e-6)
                return fail(error, cap, OMX_E_RANGE,
                            "SCFOUT atomic position mismatch");
        }
    }
    return OMX_OK;
}

OMXStatus omx_verify_pao_directory(const OMXInputOpenMX *input,
                                   const char *pao_dir,
                                   char *error, size_t cap)
{
    size_t i, j;
    if (!input || !pao_dir)
        return fail(error, cap, OMX_E_NULL, "null PAO source");
    for (i = 0; i < input->n_species; ++i) {
        char path[4096], msg[256];
        int len;
        OMXInputPAO pao = {0};
        OMXStatus st;
        if (!is_name(input->species[i].pao_stem))
            return fail(error, cap, OMX_E_RANGE,
                        "illegal PAO stem");
        len = snprintf(path, sizeof(path), "%s/%s.pao", pao_dir,
                       input->species[i].pao_stem);
        if (len <= 0 || (size_t)len >= sizeof(path))
            return fail(error, cap, OMX_E_RANGE, "PAO path too long");
        st = omx_pao_read(path, &pao, msg, sizeof(msg));
        if (st != OMX_OK)
            return fail(error, cap, st, "PAO source parse failed");
        for (j = 0; j < input->species[i].n_shells; ++j) {
            int l = input->species[i].shells[j].angular_l;
            size_t k;
            int found = 0;
            for (k = 0; k < pao.n_sections; ++k)
                if (pao.sections[k].angular_l == l &&
                    pao.sections[k].n_radial >=
                        input->species[i].shells[j].n_radial)
                    found = 1;
            if (!found) {
                omx_pao_free(&pao);
                return fail(error, cap, OMX_E_RANGE,
                            "basis shell exceeds available PAO radial functions");
            }
        }
        omx_pao_free(&pao);
    }
    return OMX_OK;
}
