# $Id$
#

topdir := ../

# we have to compile each module
subdirs += common signals
subdirs += thermal drift-diffusion elasticity
subdirs += vff etb efa
subdirs += kpm
subdirs += dd_generic
subdirs += quantumespresso
subdirs += data_importer
subdirs += imagereader
subdirs += polarizationgrid 
subdirs += negf 
subdirs += tmm 
subdirs += masstransport degradation pvmodule 

.IGNORE:

include $(topdir)/Make.common

#modules: all

include $(topdir)/Make.rules

