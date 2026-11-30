topdir := ../..
.DEFAULT_GOAL := modules

include $(topdir)/Make.common

target := modules

core := $(dll_prefix)tckpm_core$(shared_libext)
core_object := .$(ARCH)/ChebyshevKpm$(obj-suffix)
installed_core := $(topdir)/$(ARCH)/modules/kpm/$(core)

ifeq ($(target_os),linux)
  core_link_flags := -shared -Wl,-soname,$(core)
else ifeq ($(target_os),darwin)
  core_link_flags := -dynamiclib -Wl,-install_name,@loader_path/$(core)
else
  core_link_flags := -shared
endif

.PHONY: modules clean-core

modules: module.conf $(installed_core)
	@$(BUILDMODULE) module.conf

$(core_object): ChebyshevKpm.f90 | .$(ARCH)
	$(FC) $(FCFLAGS) -O3 -c $< -o $@

$(core): $(core_object)
	$(FC) $(FCFLAGS) $(core_link_flags) -o $@ $<

$(installed_core): $(core)
	@mkdir -p $(dir $@)
	@cp $< $@

clean distclean: clean-core

clean-core:
	$(RM) $(core) $(installed_core)

include $(topdir)/Make.rules
