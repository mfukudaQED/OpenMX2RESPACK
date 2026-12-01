# Third-Party Notices

OpenMX2RESPACK is authored by Masahiro Fukuda. The project's original implementation is licensed under GPL-3.0-or-later; see LICENSE and the individual SPDX notices. The notices below do not impose additional restrictions on rights granted under the GPL.

## OpenMX

- Version used: OpenMX 4.0 plus official patch 4.0.1.
- Website: https://www.openmx-square.org/
- Purpose: electronic-structure, PAO, SCFOUT and closest Wannier function data generation.
- The local upstream openmx.c identifies Taisuke Ozaki as copyright holder and states GNU GPL, without specifying a version in the inspected header. Consult the complete applicable upstream terms.

The converter follows OpenMX's file formats and numerical conventions. The following upstream references are acknowledged:

| Converter file | OpenMX reference | Developer names in upstream file header |
|---|---|---|
| src/parsers/scfout_reader.c | read_scfout.c | T. Ozaki, H. Kotaka, N. Yamaguchi |
| src/parsers/pao_reader.c | SetPara_DFT.c (Read_PAO) | T. Ozaki |
| src/parsers/cwf_reader.c | CWF2W90.c | T. Ozaki, B. B. Prasad |
| src/physics/omx_pao_pw.c | Set_Orbitals_Grid.c | T. Ozaki |

These names identify upstream references, not coauthors of OpenMX2RESPACK. The limited local comparison found no direct match of substantive source lines in those four pairs. File-format and mathematical conventions are not by themselves proof of copying or of independent authorship.

The four listed converter files carry notices for the OpenMX2RESPACK original implementation, based on the copyright holder's confirmation of the necessary rights and authorization dated 2026-12-02. The upstream references and developer names above are retained. No ownership of upstream OpenMX code or grant of third-party rights is asserted. Preserve applicable upstream notices and license terms if separately using or distributing upstream material.

OpenMX source, executables, PAO/VPS databases and the modified T2G producer are not bundled. The T2G producer and its license obligations are handled separately.

## RESPACK

RESPACK is installed and executed separately; OpenMX2RESPACK generates its native input files. RESPACK source and executables are not bundled. Its complete upstream license was not established from the inspected local materials. Follow the applicable distribution terms.

## ELPA

- Version used: 2018.05.001, from the OpenMX distribution.
- Purpose: optional ELPA2 eigensolver backend.
- The inspected elpa_solve_evp_complex_2stage_double_impl.F90 header specifies LGPL version 3, with copyright in the original ELPA consortium code and additional modifications belonging to their respective authors.

Compatible ELPA object files and libraries must be obtained and built separately. None are bundled. Verify the terms and notices of the actual components used.

## spglib

- Version used: 1.16.0.
- Website: https://spglib.github.io/spglib/
- Local package metadata: BSD-3-Clause.
- Purpose: crystal symmetry operations, via an external shared library.

No spglib library is bundled. Follow the license and notices of the installed version.

## Intel oneAPI, oneMKL and Intel MPI

The demonstrated build uses the oneAPI 2023.0.0 module environment. These components provide numerical linear algebra, MPI communication and compiler runtime support. Users obtain them separately under their applicable terms. No Intel library or runtime is bundled; this source distribution does not grant permission to redistribute linked executables.

## OpenMP and system runtimes

GNU and Intel OpenMP runtimes and system libraries are supplied separately by the compiler and operating-system environments. The local GCC libgomp package includes GPL-family terms and exceptions; consult the actual runtime license and applicable exception. No runtime is bundled.

## OpenSSL

The ordinary build at the computational source revision b70ff64 does not compute SHA-256 or directly link against libcrypto or libssl. Both demonstrated executables had no OpenSSL startup dependency in the tested environment. Development-only verification code retains its separate crypto dependency; it is not the ordinary execution interface. No OpenSSL library is bundled.

## Distribution scope

OpenMX2RESPACK contains its converter source, build instructions, documentation and input examples. The original implementation, including omx_covariant.c and omx_covariant.h, is licensed under GPL-3.0-or-later. The covariant implementation uses the project's own symmetry and electronic-state algorithms; existing upstream acknowledgments remain in force. No third-party executables, numerical libraries, external objects, PAO/VPS databases or scientific calculation results are bundled. Users obtain external dependencies separately under their applicable terms. No binary redistribution permission or special linking exception is granted by this notice. The GPL rights granted by the project are not subject to additional restrictions.
