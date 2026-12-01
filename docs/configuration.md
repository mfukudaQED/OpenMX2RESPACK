# Configuration reference

The converter accepts one argument: CONFIG.json. Relative paths resolve from the execution working directory, not the directory of the JSON. Use [material examples](../examples/README.md) as complete starting points. Never mix files from different OpenMX runs.

| Field | Meaning |
|---|---|
| input.openmx_input, openmx_output, scfout | Original OpenMX input, output and scalar SCFOUT v3 |
| input.pao_directory | PAO directory actually used |
| input.cwf_amn, cwf_eig, cwf_win | Wannier90-format export from the same CWF run |
| input.openmx_stdout | Actual CWF window records; specify the captured stdout |
| input.cwf_mmn | Original MMN, required for Berry centers |
| input.source_index, cwf_metadata | Both required for the specialized explicit-metadata path; normally omit for standard AO |
| input.ao_linear_guides | Optional real-coefficient guide file; covariant Berry/automatic metadata only |
| wavefunctions.pw_cutoff_ry | PW expansion cutoff in Ry, distinct from SCF and dielectric cutoffs |
| wavefunctions.ks_solver | lapack or elpa2, matching the executable |
| wavefunctions.center_definition | guide_site_reference or berry_mmn_polar |
| symmetry.mode | auto (default), time_reversal_only, covariant |
| symmetry.spglib_library | Actual compatible C shared-library path |
| symmetry.symprec_bohr | Geometrical tolerance; default 1e-5 Bohr |
| symmetry.time_reversal | true in the supported ordinary interface |
| parallel.tile_rows | PW G-vector tile size, default 17 |
| parallel.memory_limit_mib_per_rank | Workspace budget per rank, default 512 MiB; not a total RSS cap |
| output.directory | New output directory; parent must already exist |

## Symmetry and centers

- auto: legacy spatial symmetry plus time reversal; may reject incompatible transport.
- time_reversal_only: identity spatial operation and time reversal; standard AO/Poly Berry path, original MMN required.
- covariant: AO/Poly, reference-site/mesh/guide-compatible group restricted to operations preserving the actual SCF grid, EIG and H/S. The input .out must contain consistent Num.Grid1/2/3 records. Candidate selection thresholds: EIG 1e-6 eV, H 1e-6 Ha, S 1e-8 (max element residual). These are not new final acceptance tolerances. Select a closed subgroup, not necessarily of maximum order. The working H/S is averaged; original SCFOUT is not modified. Identity-only is possible. Use only for states where the imposed symmetry is physically appropriate. No automatic fallback.
- guide_site_reference: center from compatible site/parity/stabilizer conditions. Not a substitute for Berry centers in an arbitrary system.
- berry_mmn_polar: finite-mesh center in Cartesian Bohr. Legacy paths use the exported MMN and polar factors; covariant uses MMN topology and new PW CWF coefficients for diagonal Berry links. The latter excludes nonzero fractional translations and is not a general nonsymmorphic implementation.

## Optional real AO linear guides

Use the same number of CWFs and window as the original standard AO/Poly export. Set input.ao_linear_guides with covariant + berry_mmn_polar and automatic metadata. Do not combine with explicit source_index/cwf_metadata. The three columns are one-based CWF index, one-based native AO index, and finite nonzero real coefficient. AO order follows the OpenMX atom/l/radial/real-harmonic order. Duplicate terms and dependent columns are rejected; columns are Euclidean-normalized. See the illustrative [guide file](../examples/ao-linear-guides.txt) and [JSON](../examples/converter.covariant-berry.json). These indices are not material-specific, and this option has no material demonstration yet.

## Output and failure handling

A successful run writes eight files in dir-wfn (dat.wfn, dat.kg, dat.nkm, dat.symmetry, dat.lattice, dat.sample-k, dat.eigenvalue, dat.bandcalc) and four in dir-wan (dat.wan, dat.umat, dat.ns-nb, dat.wan-center), plus COMPLETE. Require both a successful exit and COMPLETE. Partial files can remain on interruption; use a fresh directory for retry. The marker establishes structural completion, not independent numerical acceptance.

For missing libraries, inspect compiler/runtime compatibility and the actual library paths. For guide/window/EIG errors, check the original OpenMX outputs and actual window record. For symmetry errors, inspect the underlying physical symmetry, SCF mesh and guide conditions. Do not invent metadata, relax numerical tolerances or silently substitute a center definition. For memory/disk issues, review allocation and cutoff, and distinguish physical convergence choices from resource parameters.
