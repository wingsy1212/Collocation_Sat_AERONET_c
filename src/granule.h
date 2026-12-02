/* granule.h - read a numeric variable by name from a netCDF or HDF4 granule.
 *
 * The file type is detected from its magic number.  HDF4 support is compiled in when
 * HAVE_HDF4 is defined (Makefile does this when the HDF module is loaded).
 */
#ifndef GRANULE_H
#define GRANULE_H

#include <stddef.h>

#define GR_MAXDIMS 8

typedef struct {
    int     is_hdf4;
    int     ncid;               /* netCDF */
    long    sd;                 /* HDF4 SD interface id */
    char    name[1024];
} Granule;

typedef struct {
    int     ndims;
    size_t  len[GR_MAXDIMS];
    long    dimkey[GR_MAXDIMS]; /* netCDF dim id; -1 for HDF4 (dims are then matched by length) */
    double  *data;              /* raw (packed) values as double */
    size_t  ntot;
    int     has_fill;
    double  fill, vmin, vmax;   /* vmin/vmax: valid range in packed units (+-HUGE_VAL if none) */
    double  scale, offset;
    int     hdf4_offset;        /* 1: unpack as scale*(x - offset) (HDF4/MODIS convention),
                                   0: scale*x + offset (CF / netCDF) */
} RawVar;

void granule_open(Granule *g, const char *path);
void granule_close(Granule *g);
/* shape only (data == NULL); dies if the variable does not exist or is not numeric */
void granule_inq(Granule *g, const char *path, RawVar *r);
/* shape, attributes and data */
void granule_read(Granule *g, const char *path, RawVar *r);

#endif
