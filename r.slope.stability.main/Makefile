MODULE_TOPDIR = ../..

PGM = r.slope.stability.main

EXTRA_INC = $(PROJINC) $(GDALCFLAGS)
EXTRA_CFLAGS = -fopenmp
# icc: threadprivate in thread-local storage for every thread, as with gcc (the default leaves the primary thread on the globals, next to shared ones)
ifneq (,$(findstring icc,$(CC)))
EXTRA_CFLAGS += -qopenmp-threadprivate=compat
endif
LIBES = $(GISLIB) $(SEGMENTLIB) $(RASTERLIB) $(GMATHLIB) -fopenmp
DEPENDENCIES = $(GPROJDEP) $(GISDEP) $(GMATHDEP)

include $(MODULE_TOPDIR)/include/Make/Module.make

default: cmd

# no html page: GRASS makes it by running the new binary, and icc -x binaries stop on a CPU without those instructions
htmldesc = touch $(2)
