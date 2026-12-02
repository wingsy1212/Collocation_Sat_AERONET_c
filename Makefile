# Build the generic collocation binary.
# On chip (compute node):
#   module load netCDF/4.9.2-gompi-2023b              (nc-config must be on PATH)
#   module load HDF/4.2.16-2-GCCcore-13.2.0           (optional: HDF4 granules, e.g. MODIS C6.1)
#   make clean; make
# HDF4 support is compiled in when the HDF module is loaded ($EBROOTHDF set).
# On triton: source servers/triton.env (conda env colloc gives gcc + nc-config), then make,
#   e.g. srun -p research -c2 --mem=4G -t 00:10:00 bash -c 'source servers/triton.env && make clean && make'

CC      ?= gcc
CFLAGS  ?= -O2 -Wall
NC_CFLAGS := $(shell nc-config --cflags)
NC_LIBS   := $(shell nc-config --libs) -Wl,-rpath,$(shell nc-config --libdir)

ifdef EBROOTHDF
H4_CFLAGS := -DHAVE_HDF4 -I$(EBROOTHDF)/include/hdf
H4_LIBS   := -L$(EBROOTHDF)/lib -lmfhdf -ldf -ljpeg -lz -ltirpc -Wl,-rpath,$(EBROOTHDF)/lib
endif

# Embed the library paths of the loaded modules, so collocate runs without `module load`.
# libnetcdf's own RUNPATH lacks HDF5/bzip2, so those are linked here directly (by soname they
# are then already loaded when libnetcdf needs them).
DEPS   := -Wl,--no-as-needed $(if $(EBROOTHDF5),-L$(EBROOTHDF5)/lib -lhdf5_hl -lhdf5) \
          $(if $(EBROOTBZIP2),-L$(EBROOTBZIP2)/lib -lbz2) -Wl,--as-needed
RPATHS := -Wl,--disable-new-dtags $(foreach d,$(subst :, ,$(LD_LIBRARY_PATH)),-Wl,-rpath,$(d))

SRCS = src/collocate.c src/granule.c src/aeronet.c src/tauf_tauc.c

collocate: $(SRCS) src/granule.h src/aeronet.h src/calculate_eta.h
	$(CC) $(CFLAGS) $(NC_CFLAGS) $(H4_CFLAGS) -Isrc $(SRCS) -o $@ $(H4_LIBS) $(NC_LIBS) -lm $(DEPS) $(RPATHS)

clean:
	rm -f collocate

.PHONY: clean
