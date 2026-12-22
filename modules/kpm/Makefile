# This file is part of the tiberCAD module kpm.
#
# tiberCAD modules are licensed under the GNU General Public License v3.
#
# tiberCAD is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# tiberCAD is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.

topdir := ../..
.DEFAULT_GOAL := modules

include $(topdir)/Make.common

# Load shared CUDA defaults only for this explicit CUDA consumer.
ifeq ($(have_cuda),yes)
include $(topdir)/Make.cuda
endif

target := modules

core := $(dll_prefix)tckpm_core$(shared_libext)
core_objects := .$(ARCH)/KpmScalarCpu$(obj-suffix) .$(ARCH)/KpmTiming$(obj-suffix) .$(ARCH)/ChebyshevKpm$(obj-suffix) .$(ARCH)/OpticalKpm$(obj-suffix) .$(ARCH)/OpticalKpmBatch$(obj-suffix) .$(ARCH)/OpticalKpmTwoEnergy$(obj-suffix) .$(ARCH)/OpticalKpmTbpm$(obj-suffix)
# The numeric core is linked by FC, so include the host C++ runtime explicitly.
# Honor an explicit clang runtime choice; Darwin defaults to libc++.
ifneq ($(filter -stdlib=libc++,$(CXXFLAGS)),)
  core_cxx_runtime := -lc++
else ifneq ($(filter -stdlib=libstdc++,$(CXXFLAGS)),)
  core_cxx_runtime := -lstdc++
else ifeq ($(target_os),darwin)
  core_cxx_runtime := -lc++
else
  core_cxx_runtime := -lstdc++
endif
core_libs := $(if $(strip $(BLASLAPACK_LDFLAGS)),$(BLASLAPACK_LDFLAGS),-llapack -lblas) $(core_cxx_runtime) -pthread
installed_core := $(topdir)/$(ARCH)/modules/kpm/$(core)

# Keep controller objects in sync after local class-layout/config changes,
# including when an older installed build_module skips grouped dependencies.
# New core builds also track every prerequisite in the compiler's .d output.
# Invalidate the module's C++ objects together after local-header/config changes.
# build_module always names C++ objects .o (independent of obj-suffix).
# Match the module sources in module.conf; the numeric core is built separately.
cxx_sources := Kpm.cpp GmpKGrid.cpp KpmOptics.cpp KpmObservables.cpp
cxx_objects := $(patsubst %.cpp,.$(ARCH)/%.o,$(cxx_sources))
cxx_headers := $(wildcard *.h)
cxx_header_stamp := .$(ARCH)/kpm-cxx-headers.stamp

ifeq ($(target_os),linux)
  core_link_flags := -shared -Wl,-soname,$(core)
else ifeq ($(target_os),darwin)
  core_link_flags := -dynamiclib -Wl,-install_name,@loader_path/$(core)
else
  core_link_flags := -shared
endif

ifeq ($(have_cuda),yes)
  CUDA_SOURCES := ChebyshevKpmCuda.cu OpticalKpmCuda.cu
  core_objects += $(CUDA_OBJECTS)
  core_cppflags := -DKPM_WITH_CUDA
  core_libs += $(CUDA_LDFLAGS) -lcublas -lcufft
  $(CUDA_OBJECTS): KpmSnapshot.h KpmTiming.h KpmCudaTiming.h KpmTaskWorker.h KpmFastChebData.h KpmOpticalBatch.h KpmTbpm.h KpmTbpmData.h KpmTbpmCore.h KpmOccupation.h KpmOptics.h
endif

.PHONY: modules clean-core

modules: module.conf $(installed_core) $(cxx_header_stamp)
	@$(BUILDMODULE) module.conf

$(cxx_header_stamp): $(cxx_headers) module.conf Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(RM) $(cxx_objects)
	@touch $@

# KpmTiming.cpp is linked once into the numeric core.
.$(ARCH)/KpmTiming$(obj-suffix): KpmTiming.cpp KpmTiming.h KpmSnapshot.h KpmScalarCpu.h KpmOpticalBatch.h KpmFastChebData.h Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(CXX) $(CXXFLAGS) -fopenmp $(core_cppflags) -c $< -o $@

.$(ARCH)/OpticalKpmBatch$(obj-suffix): OpticalKpmBatch.cpp KpmOpticalBatch.h KpmTiming.h KpmFastChebData.h Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(CXX) $(CXXFLAGS) -O3 -fopenmp $(core_cppflags) -c $< -o $@

.$(ARCH)/ChebyshevKpm$(obj-suffix): ChebyshevKpm.f90 KpmTiming.fh Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -fopenmp -c $< -o $@

.$(ARCH)/OpticalKpm$(obj-suffix): OpticalKpm.f90 KpmTiming.fh Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -fopenmp -c $< -o $@

# TBPM probe propagation and Fourier reconstruction (shared CPU/CUDA ABI).
.$(ARCH)/OpticalKpmTbpm$(obj-suffix): OpticalKpmTbpm.cpp KpmTbpm.h KpmTbpmData.h KpmTbpmCore.h KpmOptics.h KpmOccupation.h KpmOpticalBatch.h KpmFastChebData.h KpmTiming.h Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(CXX) $(CXXFLAGS) -O3 -fopenmp $(core_cppflags) -c $< -o $@

# Two-energy bin contraction and streaming kernels.
.$(ARCH)/OpticalKpmTwoEnergy$(obj-suffix): OpticalKpmTwoEnergy.f90 KpmTiming.fh Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -fopenmp -c $< -o $@

# Portable scalar kernels plus runtime-dispatched AVX2/FMA, without a
# machine-specific global -march setting.
.$(ARCH)/KpmScalarCpu$(obj-suffix): KpmScalarCpu.cpp KpmScalarCpu.h KpmScalarCpuPlans.h KpmMemory.h KpmCpuKQueue.h KpmTiming.h Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(CXX) $(CXXFLAGS) -O3 -fopenmp $(core_cppflags) -c $< -o $@

$(core): $(core_objects)
	$(CXX) $(LDFLAGS) -fopenmp $(core_link_flags) -o $@ $^ $(core_libs)

$(installed_core): $(core)
	@mkdir -p $(dir $@)
	@cp $< $@

clean distclean: clean-core

clean-core:
	$(RM) $(core) $(installed_core) *.mod

include $(topdir)/Make.rules
