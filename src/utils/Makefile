# $Id$
#

topdir := ../..

include $(topdir)/Make.common


# Only the implementation needs CUDA headers; the public API is SDK-independent.
ifeq ($(have_cuda),yes)
CPPFLAGS += -DTC_HAVE_CUDA $(CUDA_INCLUDE)
endif

include $(topdir)/Make.rules

# Keep Make.rules' all target as the default for clean utility builds.
.$(ARCH)/CudaRuntime$(obj-suffix): Makefile $(topdir)/Make.common $(topdir)/Make.defs
