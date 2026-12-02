/* granule.c - netCDF / HDF4 reading by variable name, see granule.h */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <netcdf.h>
#include "granule.h"
#ifdef HAVE_HDF4
#include <mfhdf.h>
#endif

static void gdie(const char *msg, const char *what)
{
    fprintf(stderr, "collocate: %s%s%s\n", msg, what ? ": " : "", what ? what : "");
    exit(2);
}

static void nccheck(int status, const char *what)
{
    if (status != NC_NOERR) {
        fprintf(stderr, "collocate: netCDF error (%s): %s\n", what, nc_strerror(status));
        exit(2);
    }
}

static int file_is_hdf4(const char *path)
{
    unsigned char m[4] = {0};
    FILE *fp = fopen(path, "rb");
    if (!fp) gdie("cannot open granule", path);
    if (fread(m, 1, 4, fp) != 4) m[0] = 0;
    fclose(fp);
    return m[0] == 0x0e && m[1] == 0x03 && m[2] == 0x13 && m[3] == 0x01;
}

void granule_open(Granule *g, const char *path)
{
    memset(g, 0, sizeof(*g));
    snprintf(g->name, sizeof(g->name), "%s", path);
    g->is_hdf4 = file_is_hdf4(path);
    if (g->is_hdf4) {
#ifdef HAVE_HDF4
        g->sd = SDstart(path, DFACC_READ);
        if (g->sd == FAIL) gdie("HDF4 SDstart failed", path);
#else
        gdie("HDF4 file, but collocate was built without HDF4 (load the HDF module, make clean, make)", path);
#endif
    } else {
        nccheck(nc_open(path, NC_NOWRITE, &g->ncid), path);
    }
}

void granule_close(Granule *g)
{
#ifdef HAVE_HDF4
    if (g->is_hdf4) { SDend((int32)g->sd); return; }
#endif
    nc_close(g->ncid);
}

static void init_raw(RawVar *r)
{
    memset(r, 0, sizeof(*r));
    r->vmin = -HUGE_VAL;
    r->vmax = HUGE_VAL;
    r->scale = 1.0;
}

/*---------------------------------------------------------------- netCDF */
/* "geophysical_data/Aerosol_Optical_Depth" -> group ncid + varid; plain name = root */
static void nc_find(int root, const char *path, int *gid, int *varid)
{
    char grp[1024];
    const char *slash = strrchr(path, '/');

    *gid = root;
    if (slash && slash != path) {
        if (path[0] == '/') snprintf(grp, sizeof(grp), "%.*s", (int)(slash - path), path);
        else snprintf(grp, sizeof(grp), "/%.*s", (int)(slash - path), path);
        if (nc_inq_grp_full_ncid(root, grp, gid) != NC_NOERR) gdie("group not found", grp);
    }
    if (nc_inq_varid(*gid, slash ? slash + 1 : path, varid) != NC_NOERR)
        gdie("variable not found", path);
}

static void nc_rawvar(Granule *g, const char *path, RawVar *r, int with_data)
{
    int gid, varid, dimids[NC_MAX_VAR_DIMS], i;
    nc_type xtype, atype;
    size_t alen;

    init_raw(r);
    nc_find(g->ncid, path, &gid, &varid);
    nccheck(nc_inq_var(gid, varid, NULL, &xtype, &r->ndims, dimids, NULL), path);
    if (xtype == NC_CHAR || xtype == NC_STRING) gdie("not a numeric variable", path);
    if (r->ndims > GR_MAXDIMS) gdie("too many dimensions", path);
    r->ntot = 1;
    for (i = 0; i < r->ndims; i++) {
        nccheck(nc_inq_dimlen(gid, dimids[i], &r->len[i]), path);
        r->dimkey[i] = dimids[i];
        r->ntot *= r->len[i];
    }
    if (!with_data) return;

    if (!(r->data = malloc(r->ntot * sizeof(double)))) gdie("out of memory reading", path);
    nccheck(nc_get_var_double(gid, varid, r->data), path);
    if (nc_inq_att(gid, varid, "_FillValue", &atype, &alen) == NC_NOERR) {
        nccheck(nc_get_att_double(gid, varid, "_FillValue", &r->fill), path);
        r->has_fill = 1;
    }
    if (nc_inq_att(gid, varid, "valid_range", &atype, &alen) == NC_NOERR && alen == 2) {
        double vr[2];
        nccheck(nc_get_att_double(gid, varid, "valid_range", vr), path);
        r->vmin = vr[0]; r->vmax = vr[1];
    }
    if (nc_inq_att(gid, varid, "valid_min", &atype, &alen) == NC_NOERR)
        nccheck(nc_get_att_double(gid, varid, "valid_min", &r->vmin), path);
    if (nc_inq_att(gid, varid, "valid_max", &atype, &alen) == NC_NOERR)
        nccheck(nc_get_att_double(gid, varid, "valid_max", &r->vmax), path);
    if (nc_inq_att(gid, varid, "scale_factor", &atype, &alen) == NC_NOERR)
        nccheck(nc_get_att_double(gid, varid, "scale_factor", &r->scale), path);
    if (nc_inq_att(gid, varid, "add_offset", &atype, &alen) == NC_NOERR)
        nccheck(nc_get_att_double(gid, varid, "add_offset", &r->offset), path);
}

/*---------------------------------------------------------------- HDF4 */
#ifdef HAVE_HDF4
/* convert n values of HDF4 number type `type` to double */
static int hdf_to_double(const void *buf, int32 type, size_t n, double *out)
{
    size_t i;
    switch (type) {
#define CONV(T) for (i = 0; i < n; i++) out[i] = (double)((const T *)buf)[i]; return 0;
    case DFNT_INT8:    CONV(int8)
    case DFNT_UINT8:   CONV(uint8)
    case DFNT_CHAR8:   CONV(int8)
    case DFNT_UCHAR8:  CONV(uint8)
    case DFNT_INT16:   CONV(int16)
    case DFNT_UINT16:  CONV(uint16)
    case DFNT_INT32:   CONV(int32)
    case DFNT_UINT32:  CONV(uint32)
    case DFNT_FLOAT32: CONV(float32)
    case DFNT_FLOAT64: CONV(float64)
#undef CONV
    }
    return -1;
}

/* read attribute `name` (up to max values) as double; returns the count, 0 if absent */
static int hdf_attr(int32 sds, const char *name, double *out, int max)
{
    char  aname[H4_MAX_NC_NAME];
    int32 idx = SDfindattr(sds, name), type, count;
    void  *buf;
    if (idx == FAIL || SDattrinfo(sds, idx, aname, &type, &count) == FAIL) return 0;
    if (type == DFNT_CHAR8 || type == DFNT_UCHAR8) return 0;
    if (!(buf = malloc((size_t)count * 8))) return 0;
    if (SDreadattr(sds, idx, buf) == FAIL) { free(buf); return 0; }
    if (count > max) count = max;
    {
        double tmp[64];
        int n = count > 64 ? 64 : count;
        if (hdf_to_double(buf, type, (size_t)n, tmp) == 0) memcpy(out, tmp, n * sizeof(double));
        else n = 0;
        free(buf);
        return n;
    }
}

static void hdf_rawvar(Granule *g, const char *path, RawVar *r, int with_data)
{
    char  sname[H4_MAX_NC_NAME];
    int32 idx, sds, rank, dims[H4_MAX_VAR_DIMS], type, nattr, start[H4_MAX_VAR_DIMS] = {0};
    const char *name = strrchr(path, '/') ? strrchr(path, '/') + 1 : path;
    void  *buf;
    int   i;
    double vr[2];

    init_raw(r);
    r->hdf4_offset = 1;
    if ((idx = SDnametoindex((int32)g->sd, name)) == FAIL) gdie("variable not found", path);
    sds = SDselect((int32)g->sd, idx);
    if (SDgetinfo(sds, sname, &rank, dims, &type, &nattr) == FAIL) gdie("SDgetinfo failed", path);
    if (type == DFNT_CHAR8 || type == DFNT_UCHAR8) gdie("not a numeric variable", path);
    if (rank > GR_MAXDIMS) gdie("too many dimensions", path);
    r->ndims = rank;
    r->ntot = 1;
    for (i = 0; i < rank; i++) {
        r->len[i] = (size_t)dims[i];
        r->dimkey[i] = -1;
        r->ntot *= r->len[i];
    }
    if (with_data) {
        if (!(buf = malloc(r->ntot * 8)) || !(r->data = malloc(r->ntot * sizeof(double))))
            gdie("out of memory reading", path);
        if (SDreaddata(sds, start, NULL, dims, buf) == FAIL) gdie("SDreaddata failed", path);
        if (hdf_to_double(buf, type, r->ntot, r->data)) gdie("unsupported HDF4 number type", path);
        free(buf);
        r->has_fill = hdf_attr(sds, "_FillValue", &r->fill, 1) == 1;
        if (hdf_attr(sds, "valid_range", vr, 2) == 2) { r->vmin = vr[0]; r->vmax = vr[1]; }
        hdf_attr(sds, "scale_factor", &r->scale, 1);
        hdf_attr(sds, "add_offset", &r->offset, 1);
    }
    SDendaccess(sds);
}
#endif

void granule_inq(Granule *g, const char *path, RawVar *r)
{
#ifdef HAVE_HDF4
    if (g->is_hdf4) { hdf_rawvar(g, path, r, 0); return; }
#endif
    nc_rawvar(g, path, r, 0);
}

void granule_read(Granule *g, const char *path, RawVar *r)
{
#ifdef HAVE_HDF4
    if (g->is_hdf4) { hdf_rawvar(g, path, r, 1); return; }
#endif
    nc_rawvar(g, path, r, 1);
}
