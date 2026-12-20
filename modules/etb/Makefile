# $Id: Makefile 2399 2011-02-23 15:43:57Z maufder $

topdir := ../..

include $(topdir)/Make.common

target := modules

modules: libuptight module.conf
	@$(BUILDMODULE) module.conf

.PHONY: libuptight distclean

# Direct module builds must also pick up changes to the generated wrapper.
# Installed SDK trees may have no config.status; retain their existing Makefile.
ifneq ($(wildcard $(topdir)/config.status),)
libuptight/Makefile: libuptight/Makefile.in $(topdir)/config.status
	@cd "$(topdir)" && ./config.status modules/etb/libuptight/Makefile
endif

libuptight: libuptight/Makefile
	@$(MAKE) --no-print-directory -C libuptight $(MAKECMDGOALS)
ifeq ($(filter clean distclean maintainer-clean,$(MAKECMDGOALS)),)
	@mkdir -p $(topdir)/$(ARCH)/modules/empirical_tb
	@cp libuptight/libuptight.so $(topdir)/$(ARCH)/modules/empirical_tb
endif

distclean:
	cd libuptight/src/api; $(MAKE) clean
	cd libuptight; $(MAKE) distclean
	$(MAKE) clean


include $(topdir)/Make.rules
