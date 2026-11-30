topdir := ../..
.DEFAULT_GOAL := modules

include $(topdir)/Make.common

target := modules

core := $(dll_prefix)tckpm_core$(shared_libext)
core_objects := .$(ARCH)/ChebyshevKpm$(obj-suffix)
installed_core := $(topdir)/$(ARCH)/modules/kpm/$(core)

ifeq ($(target_os),linux)
  core_link_flags := -shared -Wl,-soname,$(core)
else ifeq ($(target_os),darwin)
  core_link_flags := -dynamiclib -Wl,-install_name,@loader_path/$(core)
else
  core_link_flags := -shared
endif

ifeq ($(have_cuda),yes)
  core_objects += .$(ARCH)/ChebyshevKpmCuda$(obj-suffix)
  core_cppflags := -DKPM_WITH_CUDA
  core_libs := $(CUDA_LDFLAGS) -lstdc++
endif

.PHONY: modules clean-core

modules: module.conf $(installed_core)
	@$(BUILDMODULE) module.conf

.$(ARCH)/ChebyshevKpm$(obj-suffix): ChebyshevKpm.f90 Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
	$(FC) $(FCFLAGS) $(core_cppflags) -cpp -O3 -c $< -o $@

ifeq ($(have_cuda),yes)
.$(ARCH)/ChebyshevKpmCuda$(obj-suffix): ChebyshevKpmCuda.cu Makefile $(topdir)/Make.common $(topdir)/Make.defs | .$(ARCH)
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
