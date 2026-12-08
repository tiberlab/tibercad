topdir := ../..
.DEFAULT_GOAL := modules

include $(topdir)/Make.common

target := modules

core := $(dll_prefix)tckpm_core$(shared_libext)
core_objects := .$(ARCH)/ChebyshevKpm$(obj-suffix) .$(ARCH)/OpticalKpm$(obj-suffix)
core_libs := $(if $(strip $(BLASLAPACK_LDFLAGS)),$(BLASLAPACK_LDFLAGS),-llapack -lblas)
installed_core := $(topdir)/$(ARCH)/modules/kpm/$(core)

# build_module's dependency parser skips lines containing more than three
# tokens. GCC groups our short local header names on the first .d line, so
# an updated class layout can otherwise leave Kpm.o older than KpmOptics.o.
# Invalidate the module's C++ objects together after local-header/config changes.
# build_module always names C++ objects .o (independent of obj-suffix).
cxx_objects := $(patsubst %.cpp,.$(ARCH)/%.o,$(wildcard *.cpp))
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
  core_objects += .$(ARCH)/ChebyshevKpmCuda$(obj-suffix) .$(ARCH)/OpticalKpmCuda$(obj-suffix)
  core_cppflags := -DKPM_WITH_CUDA
  core_libs += $(CUDA_LDFLAGS) -lcublas -lstdc++
endif

.PHONY: modules clean-core

modules: module.conf $(installed_core) $(cxx_header_stamp)
	@$(BUILDMODULE) module.conf

$(cxx_header_stamp): $(cxx_headers) module.conf Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(RM) $(cxx_objects)
	@touch $@

.$(ARCH)/ChebyshevKpm$(obj-suffix): ChebyshevKpm.f90 Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -c $< -o $@

.$(ARCH)/OpticalKpm$(obj-suffix): OpticalKpm.f90 Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -c $< -o $@

ifeq ($(have_cuda),yes)
.$(ARCH)/ChebyshevKpmCuda$(obj-suffix): ChebyshevKpmCuda.cu Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	"$(CUDA_NVCC)" $(NVCCFLAGS) -O3 -Xcompiler=-fPIC -c $< -o $@
endif

ifeq ($(have_cuda),yes)
.$(ARCH)/OpticalKpmCuda$(obj-suffix): OpticalKpmCuda.cu Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	"$(CUDA_NVCC)" $(NVCCFLAGS) -O3 -Xcompiler=-fPIC -c $< -o $@
endif

$(core): $(core_objects)
	$(FC) $(FCFLAGS) $(core_link_flags) -o $@ $^ $(core_libs)

$(installed_core): $(core)
	@mkdir -p $(dir $@)
	@cp $< $@

clean distclean: clean-core

clean-core:
	$(RM) $(core) $(installed_core)

include $(topdir)/Make.rules
