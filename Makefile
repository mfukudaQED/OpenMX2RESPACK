# Copyright (C) 2026 Masahiro Fukuda
# SPDX-License-Identifier: GPL-3.0-or-later

# Production build; no tests, pinned Reader, or Python build helpers.
.DEFAULT_GOAL := omx2respack
# Works as the standalone Makefile or as an include of the developer Makefile.
PROD_BUILD_FILE := $(lastword $(MAKEFILE_LIST))
export TMPDIR := $(CURDIR)
MPICC ?= mpicc
PROD_CFLAGS ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
PROD_OMPFLAGS ?= -fopenmp
PROD_LAPACK_CPPFLAGS ?= -I$(MKLROOT)/include
PROD_LAPACK_LIBS ?= -L$(MKLROOT)/lib/intel64 -Wl,-rpath,$(MKLROOT)/lib/intel64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread
PROD_CPPFLAGS = -Iinclude $(PROD_LAPACK_CPPFLAGS) -DOMX_ENABLE_LAPACK_DIRECT -DOMX_ENABLE_HYBRID -DOMX_PRODUCTION_BUILD
PROD_LDLIBS ?= -lm -ldl

PROD_SOURCES = src/cli/omx_p1g23_cli_execute.c \
    src/cli/omx_p1g23_derived_target.c \
    src/cli/omx_p1g23_fresh_fullk.c \
    src/cli/omx_p1g23_fresh_geometry.c \
    src/cli/omx_p1g23_fresh_ks_owner.c \
    src/cli/omx_p1g23_fresh_run_manifest.c \
    src/cli/omx_p1g23_fresh_run_source.c \
    src/cli/omx_p1g23_fresh_source_view.c \
    src/cli/omx_p1g23_fullk_bind.c \
    src/cli/omx_p1g23_fullk_g.c \
    src/cli/omx_p1g23_hybrid_run.c \
    src/cli/omx_p1g23_ks_dispatch.c \
    src/cli/omx_p1g23_mpi_dispatch.c \
    src/cli/omx_p1g23_native12_bundle.c \
    src/cli/omx_p1g23_native12_manifest_handoff.c \
    src/cli/omx_p1g23_owned_worker.c \
    src/cli/omx_p1g23_private12.c \
    src/cli/omx_p1g23_rank_shard.c \
    src/cli/omx_p1g23_run_metadata.c \
    src/cli/omx_p1g23_serial_driver.c \
    src/cli/omx_p1g23_site_centers.c \
    src/cli/omx_p1g3_spglib_openmx.c \
    src/experimental/omx_p1g3_t2g_ao_adapter.c \
    src/experimental/openmx_t2g_adapter.c \
    src/model/omx_model.c \
    src/model/omx_p1g23_source_index.c \
    src/model/omx_source_k.c \
    src/native/omx_native.c \
    src/native/omx_p1g23_native_metadata.c \
    src/native/omx_p1g3_spglib_respack.c \
    src/native/omx_p1g3_wan_full_stream.c \
    src/native/omx_p1g3_window_full_stream.c \
    src/native/omx_respack_native_gate.c \
    src/parsers/config_json.c \
    src/parsers/cwf_guide_blocks.c \
    src/parsers/cwf_reader.c \
    src/parsers/omx_p1g2_fermi_controls.c \
    src/parsers/openmx_input_reader.c \
    src/parsers/p1g2_native_k_index.c \
    src/parsers/pao_reader.c \
    src/parsers/scfout_reader.c \
    src/parsers/window_metadata.c \
    src/physics/omx_bloch.c \
    src/physics/omx_crystal_symmetry.c \
    src/physics/omx_covariant.c \
    src/physics/omx_cwf_polar.c \
    src/physics/omx_berry_centers.c \
    src/physics/omx_g_cutoff.c \
    src/physics/omx_g_permutation.c \
    src/physics/omx_guide.c \
    src/physics/omx_kmap.c \
    src/physics/omx_ks_lapack_optin.c \
    src/physics/omx_ks_subspace.c \
    src/physics/omx_p1g2_fresh_hs_ks_manifest.c \
    src/physics/omx_p1g2_fresh_ks_cwf_bridge.c \
    src/physics/omx_p1g2_fresh_scf_ks_source.c \
    src/physics/omx_p1g2_fresh_window.c \
    src/physics/omx_p1g2_g_stream.c \
    src/physics/omx_p1g3_angular_blocks.c \
    src/physics/omx_p1g3_ao_linear_guide.c \
    src/physics/omx_p1g3_ao_symmetry.c \
    src/physics/omx_p1g3_center_mixing.c \
    src/physics/omx_p1g3_guide_rep.c \
    src/physics/omx_p1g3_openmx_ao_guide.c \
    src/physics/omx_p1g3_real_angular.c \
    src/physics/omx_p1g3_source_ao_order.c \
    src/physics/omx_p1g3_spglib.c \
    src/physics/omx_p1g3_spglib_cwf.c \
    src/physics/omx_p1g3_spglib_cwf_compare.c \
    src/physics/omx_p1g3_spglib_kmap.c \
    src/physics/omx_p1g3_wan_expand.c \
    src/physics/omx_pao_pw.c \
    src/physics/omx_pw_tile.c \
    src/cli/omx2respack.c
PROD_OBJECTS = $(patsubst %.c,build/production-obj/%.o,$(PROD_SOURCES))

.PHONY: all production production-clean
all: omx2respack
production: omx2respack
omx2respack: $(PROD_OBJECTS)
	$(MPICC) $(PROD_CFLAGS) $(PROD_OMPFLAGS) -Wl,--gc-sections $^ -o $@ $(PROD_LAPACK_LIBS) $(PROD_LDLIBS)
build/production-obj/%.o: %.c $(PROD_BUILD_FILE)
	mkdir -p $(@D)
	$(MPICC) $(PROD_CPPFLAGS) $(PROD_CFLAGS) $(PROD_OMPFLAGS) -ffunction-sections -fdata-sections -MMD -MP -c $< -o $@
-include $(PROD_OBJECTS:.o=.d)


# Optional OpenMX ELPA2 backend. Supply compatible, user-built OpenMX
# ELPA2 objects or a static archive; never link the OpenMX main program.
# Use one MPI/Fortran/OpenMP/LP64 MKL toolchain throughout.
ELPA2_MPICC ?= mpiicc
ELPA2_MPIFC ?= mpiifort
ELPA2_OMPFLAGS ?= -qopenmp
ELPA2_FFLAGS ?= -O2
ELPA2_CFLAGS ?= -std=c11 -O2 -Wall -Wextra -Werror
# Object names from the OpenMX ELPA 2018.05.001 backend.
# ELPA2_DIR is optional; explicit ELPA2_OBJECTS also accepts an archive.
ELPA2_DIR ?=
ELPA2_NAMES = elpa1.o solve_evp_real.o solve_evp_complex.o \
    mod_precision.o elpa_utilities.o elpa1_compute_real.o elpa1_compute_complex.o \
    aligned_mem.o elpa2_determine_workload.o mod_redist_band_real.o \
    mod_redist_band_complex.o mod_pack_unpack_cpu_real.o mod_pack_unpack_cpu_complex.o \
    real.o complex.o mod_single_hh_trafo_real.o mod_compute_hh_trafo_real.o \
    mod_compute_hh_trafo_complex.o elpa2_compute_real.o elpa2_compute_complex.o \
    elpa_solve_evp_real_2stage_double_impl.o elpa_solve_evp_complex_2stage_double_impl.o
ELPA2_OBJECTS ?= $(if $(strip $(ELPA2_DIR)),$(addprefix $(ELPA2_DIR)/,$(ELPA2_NAMES)))
ELPA2_LIBS ?= -L$(MKLROOT)/lib/intel64 -Wl,-rpath,$(MKLROOT)/lib/intel64 -lmkl_scalapack_lp64 -lmkl_blacs_intelmpi_lp64 -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -lpthread
ELPA2_SOURCES = $(PROD_SOURCES) src/physics/omx_ks_openmx_elpa2_optin.c src/physics/omx_ks_openmx_elpa2_runtime.c
ELPA2_PROD_OBJECTS = $(patsubst %.c,build/production-elpa2-obj/%.o,$(ELPA2_SOURCES))
ELPA2_SHIM = build/production-elpa2-obj/elpa2_shim.o

.PHONY: production-elpa2 elpa2-build-input
elpa2-build-input:
	@test -n "$(strip $(ELPA2_OBJECTS))" || { echo "Set ELPA2_DIR or ELPA2_OBJECTS to compatible OpenMX ELPA2 objects/archive" >&2; exit 1; }
production-elpa2: omx2respack-elpa2
omx2respack-elpa2: $(ELPA2_PROD_OBJECTS) $(ELPA2_SHIM) $(ELPA2_OBJECTS) | elpa2-build-input
	$(ELPA2_MPIFC) -nofor-main $(ELPA2_OMPFLAGS) -Wl,--gc-sections $^ -o $@ $(ELPA2_LIBS) $(PROD_LDLIBS)
build/production-elpa2-obj/%.o: %.c $(PROD_BUILD_FILE) | elpa2-build-input
	mkdir -p $(@D)
	$(ELPA2_MPICC) $(PROD_CPPFLAGS) -DOMX_ENABLE_ELPA2_DIRECT $(ELPA2_CFLAGS) $(ELPA2_OMPFLAGS) -ffunction-sections -fdata-sections -MMD -MP -c $< -o $@
$(ELPA2_SHIM): src/physics/omx_ks_openmx_elpa2_shim.f90 $(PROD_BUILD_FILE) | elpa2-build-input
	mkdir -p $(@D)
	$(ELPA2_MPIFC) $(ELPA2_FFLAGS) $(ELPA2_OMPFLAGS) -c $< -o $@
-include $(ELPA2_PROD_OBJECTS:.o=.d)

# Remove only the ordinary build products, never inputs or RESPACK outputs.
production-clean:
	rm -rf build/production-obj build/production-elpa2-obj
	rm -f omx2respack omx2respack-elpa2
ifeq ($(firstword $(MAKEFILE_LIST)),$(PROD_BUILD_FILE))
.PHONY: clean
clean: production-clean
endif
