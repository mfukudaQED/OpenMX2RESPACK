# OpenMX2RESPACK

**From localized-orbital DFT to plane-wave RPA and constrained RPA**

[日本語](README.ja.md) · [Installation](docs/install.md) · [Examples](examples/README.md) · [Configuration](docs/configuration.md) · [Benchmarks](docs/benchmarks.md)

OpenMX2RESPACK reconstructs Kohn–Sham (KS) states and closest Wannier functions (CWFs) from OpenMX and projects them onto plane waves. It generates the native input files of RESPACK, enabling screening calculations without repeating DFT in a plane-wave electronic-structure code.

![OpenMX to RESPACK workflow](docs/images/workflow.svg)

OpenMX and RESPACK are separate programs. The converter does not itself calculate dielectric functions or screened interactions.

## Features

- MPI/OpenMP parallel C11 implementation, PAO-to-plane-wave conversion.
- LAPACK generalized Hermitian eigensolver; optional compatible ELPA2.
- AO/Poly CWF reconstruction, site-reference or Berry-phase centers.
- Explicit spatial-symmetry modes, including electronic-state-preserving covariant subgroups.
- Twelve native RESPACK files and a COMPLETE marker; no ordinary cryptographic audit dependency.

## Quick start

The reference build uses Linux x86-64, a C11 compiler, MPI, OpenMP, LP64 Intel oneMKL (LAPACKE and CBLAS), and a compatible spglib C shared library. Install OpenMX 4.0 with official patch 4.0.1 and a compatible RESPACK separately. See [Installation](docs/install.md). The Makefile is not an OpenBLAS-only build.

Activate your compiler/MPI/oneMKL environment, then build in the source directory:

```bash
: "${MKLROOT:?Set MKLROOT to your oneMKL installation}"
make -j4 MPICC=mpicc
./omx2respack --help
```

Generate OpenMX SCF/CWF data using [the GaAs or La2CuO4 example](examples/README.md). Edit the JSON paths, select the matching solver (lapack for omx2respack), and run in the directory containing the OpenMX files:

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export TMPDIR="$PWD"
mpiexec -n 4 /path/to/omx2respack converter.covariant.json
```

This 8-core layout is an illustrative portable configuration, not a measured benchmark. Use your MPI launcher and allocation. After exit status 0 and COMPLETE, run the separately installed RESPACK tools as described in the [end-to-end examples](examples/README.md). For an optional ELPA2 build, see [Installation](docs/install.md). On Slurm, adapt [the generic batch example](examples/run.sbatch). ISSP ohtaka has a [separate SKILL](skills/openmx2respack-ohtaka/SKILL.md).

## Demonstrated results

| Material | k mesh | KS/CWF | Spatial operations | Irreducible k/q | ELPA2 conversion (s) | Official static cRPA/W/J |
|---|---|---|---:|---:|---:|---|
| SrVO₃ |13³|70/3|48|84|30|Completed|
| [GaAs](examples/GaAs/) |5³|52/8|24|10|4|Completed|
| [La₂CuO₄](examples/La2CuO4/) |5³|130/5|2|39|13|Completed|

SrVO₃/GaAs used source ddc1cf6 (S1–S5), La₂CuO₄ used 239f1aa (S8). Conversion timings use 8, 32 and 32 MPI ranks respectively, with four threads/rank on AMD EPYC 7702 nodes. All three completed official static cRPA and W/J. Maximum W differences relative to earlier ordinary runs were 0.143, 1.084 and 4.938 meV; bare interaction differences were at most 2.59e-8 eV. See [Benchmarks](docs/benchmarks.md) for the comparisons and resource differences. These are not formal fixed-reference acceptance or convergence studies.

## Scope and limitations

Use scalar nonmagnetic SOC-off OpenMX data, unshifted uniform k meshes and compatible AO guides. Covariant mode preserves the actual SCF grid, electronic state and compatible guide subgroup; it must not be used to impose a symmetry the physical state should break. General nonsymmorphic operations, arbitrary complex guides, magnetic/spinor/SOC, HO/MO, shifted/nonuniform meshes and dynamic covariant screening are outside the demonstrated scope. Real linear AO guides are implemented but not tested on a material. SrVO₃ uses a specialized producer and metadata not bundled here; the standard examples do not require them. S8 built with both solvers; S8 material execution has been demonstrated for La₂CuO₄ only. The portable examples and this packaged source have not been rebuilt or rerun. No automatic symmetry fallback is performed.

## Citation and licensing

Author: Masahiro Fukuda. See [CITATION.cff](CITATION.cff); cite OpenMX and RESPACK separately. The OpenMX2RESPACK original implementation is licensed under GPL-3.0-or-later; see [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Third-party programs, external objects, PAO/VPS, libraries and binaries are not included.

Project repository: [mfukudaQED/OpenMX2RESPACK](https://github.com/mfukudaQED/OpenMX2RESPACK). See [distribution and dependencies](docs/distribution-status.ja.md) for the source-only distribution scope.
