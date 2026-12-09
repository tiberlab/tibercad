# $Id$
#

topdir := ../..

include $(topdir)/Make.common


# Only the implementation needs CUDA headers; the public API is SDK-independent.
ifeq ($(have_cuda),yes)
CPPFLAGS += -DTC_HAVE_CUDA $(CUDA_INCLUDE)
endif

.$(ARCH)/CudaRuntime$(obj-suffix): Makefile $(topdir)/Make.common $(topdir)/Make.defs

include $(topdir)/Make.rules

