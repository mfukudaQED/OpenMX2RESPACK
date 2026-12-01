# End-to-end examples: OpenMX → RESPACK

[README](../README.md) · [Installation](../docs/install.md) · [Configuration](../docs/configuration.md) · [日本語利用ガイド](../docs/user-guide.ja.md)

The GaAs and La2CuO4 examples use standard OpenMX 4.0 + official patch 4.0.1, AO/Poly CWFs and DFT_DATA19. No custom producer is necessary. The supplied inputs retain demonstrated scientific settings, with installation paths replaced.

| Material | SCF cutoff (Ry) | k mesh | KS | CWF | PW cutoff (Ry) | epsilon cutoff (Ry) |
|---|---:|---|---:|---:|---:|---:|
| GaAs |250|5³|52|8|80|10|
| La2CuO4 |300|5³|130|5|81|3|

## 1. Prepare a working directory

Example for GaAs, from a shell outside the repository (replace the absolute paths). Use a new working directory and the executables built for your MPI environment.

```bash
set -e
export REPO=/absolute/path/to/OpenMX2RESPACK
export OPENMX=/absolute/path/to/openmx
export CONVERTER="$REPO/omx2respack"
export RESPACK_BIN=/absolute/path/to/respack/bin
mkdir GaAs-run
cd GaAs-run
cp "$REPO/examples/GaAs/"* .
```

Edit DATA.PATH in GaAs_CWF8_SP_FRESH_5k.dat to your installed DFT_DATA19. Edit input.pao_directory and symmetry.spglib_library in converter.covariant.json. Use the actual C shared library. Set wavefunctions.ks_solver to lapack for the default executable (the supplied material JSONs retain the demonstrated ELPA2 setting). For ELPA2, set CONVERTER to omx2respack-elpa2 and retain elpa2. Keep file prefixes unchanged.

## 2. Run OpenMX

These commands illustrate a general 8-core MPI/OpenMP layout (4 ranks × 2 threads), not the previously measured resource settings. Select ranks/threads appropriate to your memory, MPI and OpenMX installation. Make sure the MPI launcher is compatible with each executable.

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export TMPDIR="$PWD"
mpiexec -n 4 "$OPENMX" GaAs_CWF8_SP_FRESH_5k.dat -nt 2 > openmx.stdout 2> openmx.stderr
```

Confirm SCF convergence and successful CWF export. Keep the original .dat, .out, stdout, SCFOUT, AMN/EIG/WIN/MMN and actual PAO files. Covariant uses the real Num.Grid1/2/3 records in .out.

## 3. Convert

```bash
mpiexec -n 4 "$CONVERTER" converter.covariant.json > converter.stdout 2> converter.stderr
test -f respack_covariant/COMPLETE
```

The commands assume set -e from step 1; check the converter exit status as well as COMPLETE. The covariant JSON produces respack_covariant. For the older time-reversal-only path use converter.json, whose output directory is respack, and adjust subsequent paths. Do not overwrite existing directories. No automatic fallback occurs.

## 4. Static cRPA

Prepare a separate screening directory. The historical GaAs crpa.in uses MPI_num_qcomm=10 (La2CuO4 uses 7). For this illustrative four-rank layout use one q communicator by editing only the copied namelist. The number of MPI ranks must be divisible by the number of q communicators; check other RESPACK-specific constraints for your version. Preserve physical settings.

```bash
mkdir static
cp -r respack_covariant/dir-wfn respack_covariant/dir-wan static/
cp crpa.in static/input.in
# Adjust only the communicator count for this illustrative layout.
sed -i 's/MPI_num_qcomm=[0-9][0-9]*/MPI_num_qcomm=1/' static/input.in
(
  cd static
  mpiexec -n 4 "$RESPACK_BIN/calc_chiqw" < input.in > chiqw.stdout 2> chiqw.stderr
  test -d dir-eps
)
```

Confirm normal termination and expected dielectric output before proceeding.

## 5. W3D and J3D

Run each in a separate directory with the same native inputs and newly generated dielectric data. For the illustrative eight-core local allocation, run the two tasks sequentially with one MPI rank and eight OpenMP threads each.

```bash
for stage in W3D J3D; do
  mkdir "$stage"
  cp -r respack_covariant/dir-wfn respack_covariant/dir-wan static/dir-eps "$stage/"
  mkdir "$stage/dir-model"
  cp wj.in "$stage/input.in"
done
(
  cd W3D
  export OMP_NUM_THREADS=8
  mpiexec -n 1 "$RESPACK_BIN/calc_w3d" < input.in > stdout 2> stderr
  test -s dir-intW/dat.Wmat
  test -s dir-intW/dat.Vmat
)
(
  cd J3D
  export OMP_NUM_THREADS=8
  mpiexec -n 1 "$RESPACK_BIN/calc_j3d" < input.in > stdout 2> stderr
  test -s dir-intJ/dat.Jmat
  test -s dir-intJ/dat.Xmat
)
```

W/V are screened/bare direct interactions; J/X are screened/bare exchange. See RESPACK documentation for the matrix units, indexing and R ranges. For La2CuO4 substitute examples/La2CuO4 and La2CuO4_CWF5_FRESH_5k.dat in the steps. Its wj.in includes the demonstrated exchange R range. The generic linear-guide files at the parent level illustrate syntax only. SrVO3_static_* are reference namelists, not a complete standard OpenMX t2g example.

The demonstrated conversion and screening resources/results are in [benchmarks](../docs/benchmarks.md). The small portable MPI layouts above are not measured or guaranteed to fit every workstation; choose resources and q communicators appropriately. These settings are not convergence studies. Slurm users should adapt the [generic script](run.sbatch) or use the dedicated [ohtaka SKILL](../skills/openmx2respack-ohtaka/SKILL.md). Never copy a site's launcher settings to another environment without checking them.
