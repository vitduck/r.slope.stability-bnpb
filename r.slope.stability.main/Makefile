MODULE_TOPDIR = ../..

PGM = r.slope.stability.main

EXTRA_INC = $(PROJINC) $(GDALCFLAGS)
EXTRA_CFLAGS = -fopenmp
LIBES = $(GISLIB) $(SEGMENTLIB) $(RASTERLIB) $(GMATHLIB) -fopenmp
DEPENDENCIES = $(GPROJDEP) $(GISDEP) $(GMATHDEP)

include $(MODULE_TOPDIR)/include/Make/Module.make

default: cmd

# no html page: GRASS makes it by running the new binary, and icc -x binaries stop on a CPU without those instructions
htmldesc = touch $(2)
