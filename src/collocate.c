/* collocate.c - collocate a 2-D satellite L2 aerosol swath (netCDF or HDF4) with AERONET.
 *
 * Generalised from viirs_aeronet_{land,ocean}v10.c / *_pace.c / *_fordb.c
 * (J. Zhang, Y. Shi, V. Sawyer).  Variables are addressed by name ("group/sub/var"),
 * read from a plan file, so no netCDF variable IDs or column numbers are needed, and
 * one binary serves every sensor and both land and ocean.
 *
 * Usage:
 *   collocate <plan> <granule.nc> <aeronet_file> <year> <frac_jday> <gap_minutes>
 *   collocate --header <plan> <granule.nc>     (prints "index<TAB>name", one per column)
 *
 * Plan file (one keyword per line, '#' starts a comment):
 *   LAT       <path>                        latitude  (2-D: lines x pixels)
 *   LON       <path>                        longitude (same dimensions)
 *   REF       <path> [band=<i>]             AOD used for the 3x3 std and the output check
 *   VALID_MIN <value>                       print a row only if REF >= value
 *   SURFACE   <path> <value>                optional: use only pixels where <path> == value
 *   COUNT     none | site | pixel <path>    last column: none -> -1; site -> number of
 *                                           collocated pixels assigned to the same site;
 *                                           pixel -> value of <path> at the pixel
 *   MAX_DEG   <degrees>                     lat/lon box half width (default 0.30)
 *   VAR       <path> <name> [band=<i>] [raw] [labels=a,b,... | names=a,b,...]
 *                                           output column(s); a 3-D variable expands to
 *                                           one column per band, named <name>_<label>, or
 *                                           exactly as given by names=.  raw: stored values,
 *                                           no fill / valid-range masking, no scaling.
 *                                           labels=/names= must be the last option.
 *
 * Every variable is read as double; _FillValue, NaN and values outside valid_range /
 * valid_min / valid_max become -9999, then scale_factor and add_offset are applied when
 * present (CF rules, same as netCDF4-python; for HDF4 files the HDF4/MODIS rule
 * scale_factor * (x - add_offset)), so any numeric type works.
 *
 * Output row: year, 49 AERONET columns, sat lat, sat lon, VAR columns, stdaod, mtime,
 * count -- the same layout and number format as the old programs.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "aeronet.h"
#include "granule.h"

#define  MAX_VARS     200
#define  MAX_PATH     512
#define  MAX_NAME     128
#define  MAX_BANDS    64
#define  FILL_OUT     -9999.0

typedef struct {
    char    path[MAX_PATH];
    char    name[MAX_NAME];
    int     band;                   /* selected band, -1 = all bands */
    int     nlabels;
    char    labels[MAX_BANDS][MAX_NAME];
    int     full_names;             /* labels are complete column names (names=) */
    int     raw;                    /* keep stored values: no fill/valid-range mask, no scaling */
    /* filled after reading */
    double  *data;
    int     nbands;                 /* bands in the file (1 for 2-D) */
    long    stride_pix;             /* offset between pixels  */
    long    stride_band;            /* offset between bands   */
} Var;

typedef struct {
    Var     lat, lon, ref, surface, countvar;
    int     has_surface, count_mode;    /* count_mode: 0 none, 1 site, 2 pixel */
    double  surface_value, valid_min, max_deg;
    int     nvars;
    Var     vars[MAX_VARS];
} Plan;

static void die(const char *msg, const char *what)
{
    fprintf(stderr, "collocate: %s%s%s\n", msg, what ? ": " : "", what ? what : "");
    exit(2);
}

/*======================================================================*/
/* plan file                                                            */
/*======================================================================*/
static void parse_var_options(Var *v, char *tok)
{
    char *s;
    for (; tok; tok = strtok(NULL, " \t\r\n")) {
        if (strncmp(tok, "band=", 5) == 0) {
            v->band = atoi(tok + 5);
        } else if (!strcmp(tok, "raw")) {
            v->raw = 1;
        } else if (strncmp(tok, "labels=", 7) == 0 || strncmp(tok, "names=", 6) == 0) {
            int off = tok[0] == 'l' ? 7 : 6;
            v->full_names = (off == 6);
            v->nlabels = 0;
            for (s = strtok(tok + off, ","); s; s = strtok(NULL, ",")) {
                if (v->nlabels >= MAX_BANDS) die("too many labels for", v->path);
                snprintf(v->labels[v->nlabels++], MAX_NAME, "%s", s);
            }
            return;                 /* strtok state is consumed by the label list (keep it last) */
        } else {
            die("unknown option in plan", tok);
        }
    }
}

static void read_plan(const char *fname, Plan *p)
{
    FILE *fp;
    char line[4096], *key, *tok;
    int  lineno = 0;

    memset(p, 0, sizeof(*p));
    p->ref.band = -1;
    p->valid_min = -3.;
    p->max_deg = 0.30;
    p->count_mode = 0;
    if ((fp = fopen(fname, "r")) == NULL) die("cannot open plan file", fname);

    while (fgets(line, sizeof(line), fp)) {
        lineno++;
        if ((tok = strchr(line, '#'))) *tok = '\0';
        if (!(key = strtok(line, " \t\r\n"))) continue;

        if (!strcmp(key, "LAT") || !strcmp(key, "LON") || !strcmp(key, "REF")) {
            Var *v = !strcmp(key, "LAT") ? &p->lat : !strcmp(key, "LON") ? &p->lon : &p->ref;
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing path after", key);
            snprintf(v->path, MAX_PATH, "%s", tok);
            snprintf(v->name, MAX_NAME, "%s", key);
            v->band = -1;
            parse_var_options(v, strtok(NULL, " \t\r\n"));
        } else if (!strcmp(key, "VALID_MIN")) {
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing value after", key);
            p->valid_min = atof(tok);
        } else if (!strcmp(key, "MAX_DEG")) {
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing value after", key);
            p->max_deg = atof(tok);
        } else if (!strcmp(key, "SURFACE")) {
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing path after", key);
            snprintf(p->surface.path, MAX_PATH, "%s", tok);
            p->surface.band = -1;
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing value after SURFACE", p->surface.path);
            p->surface_value = atof(tok);
            p->has_surface = 1;
        } else if (!strcmp(key, "COUNT")) {
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing mode after", key);
            if (!strcmp(tok, "none"))      p->count_mode = 0;
            else if (!strcmp(tok, "site")) p->count_mode = 1;
            else if (!strcmp(tok, "pixel")) {
                p->count_mode = 2;
                if (!(tok = strtok(NULL, " \t\r\n"))) die("missing path after COUNT pixel", NULL);
                snprintf(p->countvar.path, MAX_PATH, "%s", tok);
                p->countvar.band = -1;
            } else die("COUNT must be none, site or pixel, got", tok);
        } else if (!strcmp(key, "VAR")) {
            Var *v;
            if (p->nvars >= MAX_VARS) die("too many VAR lines", NULL);
            v = &p->vars[p->nvars++];
            v->band = -1;
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing path after", key);
            snprintf(v->path, MAX_PATH, "%s", tok);
            if (!(tok = strtok(NULL, " \t\r\n"))) die("missing output name for VAR", v->path);
            snprintf(v->name, MAX_NAME, "%s", tok);
            parse_var_options(v, strtok(NULL, " \t\r\n"));
        } else {
            fprintf(stderr, "collocate: %s line %d: unknown keyword %s\n", fname, lineno, key);
            exit(2);
        }
    }
    fclose(fp);
    if (!p->lat.path[0] || !p->lon.path[0] || !p->ref.path[0])
        die("plan needs LAT, LON and REF lines", fname);
}

/*======================================================================*/
/* reading by name (netCDF or HDF4, see granule.c)                      */
/*======================================================================*/
/* Read v->path as double.  Pixel dimensions must match (ny, nx) of latitude: by
 * dimension id first (netCDF), by length otherwise.  At most one extra (band) dimension.
 * Fill / NaN / out-of-valid-range values become FILL_OUT, the rest are unpacked. */
static void read_var(Granule *g, Var *v, const long geo_dimkey[2], const size_t geo_len[2])
{
    RawVar  r;
    int     i, ndims, axis_y = -1, axis_x = -1, axis_b = -1;
    long    stride[GR_MAXDIMS];
    size_t  n;

    granule_read(g, v->path, &r);
    ndims = r.ndims;
    if (ndims < 2 || ndims > 3) die("only 2-D or 3-D variables are supported", v->path);
    for (i = 0; i < ndims; i++) {            /* match by dimension id */
        if (r.dimkey[i] >= 0 && r.dimkey[i] == geo_dimkey[0] && axis_y < 0) axis_y = i;
        else if (r.dimkey[i] >= 0 && r.dimkey[i] == geo_dimkey[1] && axis_x < 0) axis_x = i;
    }
    if (axis_y < 0 || axis_x < 0) {          /* fall back to matching by length */
        axis_y = axis_x = -1;
        for (i = 0; i < ndims; i++) {
            if (r.len[i] == geo_len[0] && axis_y < 0) axis_y = i;
            else if (r.len[i] == geo_len[1] && axis_x < 0) axis_x = i;
        }
    }
    if (axis_y < 0 || axis_x < 0)
        die("cannot find the (lines, pixels) dimensions of", v->path);
    /* supported layouts: (y,x), (y,x,band), (band,y,x).  Then the data offset of pixel
     * k = y*nx + x is k*stride_x, because stride_y == nx*stride_x. */
    if (axis_x != axis_y + 1)
        die("unsupported dimension order (need lines, pixels adjacent) for", v->path);
    for (i = 0; i < ndims; i++) if (i != axis_y && i != axis_x) axis_b = i;

    stride[ndims - 1] = 1;
    for (i = ndims - 2; i >= 0; i--) stride[i] = stride[i + 1] * r.len[i + 1];
    v->stride_pix  = stride[axis_x];
    v->nbands      = (axis_b >= 0) ? (int)r.len[axis_b] : 1;
    v->stride_band = (axis_b >= 0) ? stride[axis_b] : 0;
    if (v->band >= v->nbands) die("band index out of range for", v->path);
    if (v->nlabels && v->band < 0 && v->nlabels != v->nbands)
        die("number of labels does not match the band dimension of", v->path);

    if (r.vmin > r.vmax) {                      /* malformed range: ignore it */
        fprintf(stderr, "collocate: ignoring valid_range %g..%g of %s\n", r.vmin, r.vmax, v->path);
        r.vmin = -HUGE_VAL; r.vmax = HUGE_VAL;
    }
    v->data = r.data;
    if (v->raw) return;                         /* stored values as they are (e.g. QA bytes) */
    for (n = 0; n < r.ntot; n++) {
        double x = v->data[n];
        if ((r.has_fill && x == r.fill) || isnan(x) || x < r.vmin || x > r.vmax) v->data[n] = FILL_OUT;
        else v->data[n] = r.hdf4_offset ? r.scale * (x - r.offset) : x * r.scale + r.offset;
    }
}

/* value of v at pixel k, band b */
static double at(const Var *v, long k, int b)
{
    return v->data[k * v->stride_pix + (long)b * v->stride_band];
}

/* columns contributed by one VAR line */
static int var_ncols(const Var *v) { return v->band >= 0 ? 1 : v->nbands; }

/*======================================================================*/
/* helpers                                                              */
/*======================================================================*/
static double lon_diff(double a, double b)
{
    double d = fabs(a - b);
    return d > 180. ? 360. - d : d;
}

static int  *g_site;                     /* site index per collocated pixel, for sorting */
static long *g_pix;
static int cmp_site(const void *a, const void *b)
{
    int ia = *(const int *)a, ib = *(const int *)b;
    if (g_site[ia] != g_site[ib]) return g_site[ia] < g_site[ib] ? -1 : 1;
    return g_pix[ia] < g_pix[ib] ? -1 : (g_pix[ia] > g_pix[ib]);
}

/* standard error of REF in the 3x3 box around pixel (j,i); -1 if the pixel is invalid
 * or has no valid neighbour */
static float box_stderr(const double *aot, int ny, int nx, int j, int i)
{
    int m, n, js = j > 0 ? j - 1 : 0, je = j < ny - 1 ? j + 1 : ny - 1;
    int is = i > 0 ? i - 1 : 0, ie = i < nx - 1 ? i + 1 : nx - 1, nnp = 0;
    double std = 0, tot = 0, a;

    if (aot[(long)j * nx + i] < 0) return -1;
    for (m = js; m <= je; m++)                 /* buddy check: any valid neighbour */
        for (n = is; n <= ie; n++)
            if (!(m == j && n == i) && aot[(long)m * nx + n] >= 0) nnp++;
    if (nnp < 1) return -1;

    nnp = 0;
    for (m = js; m <= je; m++)
        for (n = is; n <= ie; n++) {
            a = aot[(long)m * nx + n];
            if (a >= 0 && a <= 6) { std += a * a; tot += a; nnp++; }
        }
    if (nnp < 2) return -1;
    return sqrt((std - (tot * tot / nnp)) / (nnp - 1.0)) / sqrt(nnp * 1.0);
}

/*======================================================================*/
int main(int argc, char *argv[])
{
    static Plan p;
    static float an_arr[AN_LENGTH][AN_PTR];
    int     header_only = 0;
    Granule g;
    RawVar  geo;
    long    geo_dimkey[2];
    int     ny, nx, i, j, b, v, col, nsite, year = 0, nmatch;
    size_t  geo_len[2];
    long    k, npix, cap;
    float   m_time = 0, day_gap = 0;
    double  *ref, dis, d, dlat, dlon;
    long    *pix;
    int     *site, *order, *count;

    if (argc == 4 && !strcmp(argv[1], "--header")) {
        header_only = 1;
        argv++;                                    /* argv[1]=plan, argv[2]=granule */
    } else if (argc != 7) {
        fprintf(stderr,
            "Usage: collocate <plan> <granule.nc> <aeronet_file> <year> <frac_jday> <gap_minutes>\n"
            "       collocate --header <plan> <granule.nc>\n");
        return 2;
    }
    read_plan(argv[1], &p);

    /* ---- satellite granule ---- */
    granule_open(&g, argv[2]);
    granule_inq(&g, p.lat.path, &geo);
    if (geo.ndims != 2) die("latitude must be 2-D", p.lat.path);
    geo_len[0] = geo.len[0];
    geo_len[1] = geo.len[1];
    geo_dimkey[0] = geo.dimkey[0];
    geo_dimkey[1] = geo.dimkey[1];
    ny = (int)geo_len[0];
    nx = (int)geo_len[1];
    npix = (long)ny * nx;

    read_var(&g, &p.lat, geo_dimkey, geo_len);
    read_var(&g, &p.lon, geo_dimkey, geo_len);
    read_var(&g, &p.ref, geo_dimkey, geo_len);
    if (p.ref.band < 0 && p.ref.nbands > 1) die("REF is 3-D, give band=<i>", p.ref.path);
    if (p.has_surface) read_var(&g, &p.surface, geo_dimkey, geo_len);
    if (p.count_mode == 2) read_var(&g, &p.countvar, geo_dimkey, geo_len);

    for (v = 0; v < p.nvars; v++) {
        read_var(&g, &p.vars[v], geo_dimkey, geo_len);

    }
    granule_close(&g);

    if (header_only) {
        col = 0;
        printf("%d\tyear\n", col++);
        for (j = 0; j < AN_PTR; j++) printf("%d\t%s\n", col++, aeronet_colnames[j]);
        printf("%d\tMOD-LAT\n", col++);
        printf("%d\tMOD-LON\n", col++);
        for (v = 0; v < p.nvars; v++) {
            Var *pv = &p.vars[v];
            if (var_ncols(pv) == 1) printf("%d\t%s\n", col++, pv->name);
            else for (b = 0; b < pv->nbands; b++) {
                if (pv->full_names) printf("%d\t%s\n", col++, pv->labels[b]);
                else if (pv->nlabels) printf("%d\t%s_%s\n", col++, pv->name, pv->labels[b]);
                else             printf("%d\t%s_%d\n", col++, pv->name, b);
            }
        }
        printf("%d\tstdaod\n", col++);
        printf("%d\tmtime\n", col++);
        printf("%d\tpotentialnumberaod\n", col++);
        return 0;
    }

    /* ---- AERONET ---- */
    year    = atoi(argv[4]);
    m_time  = atof(argv[5]);
    day_gap = atof(argv[6]) / 24. / 60.;
    nsite   = readaeronet(argv[3], year, m_time, day_gap, an_arr);
    if (nsite == 0) return 1;

    /* REF value per pixel */
    ref = malloc(npix * sizeof(double));
    for (k = 0; k < npix; k++) ref[k] = at(&p.ref, k, p.ref.band < 0 ? 0 : p.ref.band);

    /* ---- pixels inside the lat/lon box of any site, assigned to the nearest site ---- */
    cap  = npix > 16 ? npix : 16;
    pix  = malloc(cap * sizeof(long));
    site = malloc(cap * sizeof(int));
    nmatch = 0;
    for (k = 0; k < npix; k++) {
        double la = at(&p.lat, k, 0), lo = at(&p.lon, k, 0);
        int inbox = 0, best = -1;
        if (la == FILL_OUT || lo == FILL_OUT) continue;
        if (p.has_surface && at(&p.surface, k, 0) != p.surface_value) continue;
        for (j = 0; j < nsite && !inbox; j++)
            if (fabs(la - an_arr[j][AN_LAT]) < p.max_deg && lon_diff(lo, an_arr[j][AN_LON]) < p.max_deg)
                inbox = 1;
        if (!inbox) continue;
        dis = 9999;
        for (j = 0; j < nsite; j++) {
            dlat = la - an_arr[j][AN_LAT];
            dlon = lon_diff(lo, an_arr[j][AN_LON]);
            d = dlat * dlat + dlon * dlon;
            if (d < dis) { dis = d; best = j; }
        }
        /* the nearest site, plus any other site at exactly the same coordinates (co-located
         * instruments with different Site_IDs, e.g. GSFC 0004 / 1688): each gets the pixel */
        for (j = 0; j < nsite; j++) {
            if (j != best && (an_arr[j][AN_LAT] != an_arr[best][AN_LAT] ||
                              an_arr[j][AN_LON] != an_arr[best][AN_LON])) continue;
            if (nmatch >= cap) {
                cap *= 2;
                pix  = realloc(pix, cap * sizeof(long));
                site = realloc(site, cap * sizeof(int));
                if (!pix || !site) die("out of memory", NULL);
            }
            pix[nmatch]  = k;
            site[nmatch] = j;
            nmatch++;
        }
    }
    if (nmatch == 0) return 1;

    order = malloc(nmatch * sizeof(int));
    for (i = 0; i < nmatch; i++) order[i] = i;
    g_site = site; g_pix = pix;
    qsort(order, nmatch, sizeof(int), cmp_site);

    /* number of collocated pixels per site (COUNT site) */
    count = calloc(nsite, sizeof(int));
    for (i = 0; i < nmatch; i++) count[site[i]]++;

    /* ---- print ---- */
    for (i = 0; i < nmatch; i++) {
        int  s = site[order[i]];
        long kk = pix[order[i]];
        if (!(ref[kk] >= p.valid_min)) continue;

        printf("%d ", year);
        for (j = 0; j < AN_PTR; j++) printf(" %f ", an_arr[s][j]);
        printf(" %f ", (float)at(&p.lat, kk, 0));
        printf(" %f ", (float)at(&p.lon, kk, 0));
        for (v = 0; v < p.nvars; v++) {
            Var *pv = &p.vars[v];
            if (pv->band >= 0) printf(" %f ", (float)at(pv, kk, pv->band));
            else for (b = 0; b < pv->nbands; b++) printf(" %f ", (float)at(pv, kk, b));
        }
        printf(" %f ", box_stderr(ref, ny, nx, (int)(kk / nx), (int)(kk % nx)));
        printf(" %f ", m_time);
        if (p.count_mode == 1)      printf(" %d ", count[s]);
        else if (p.count_mode == 2) printf(" %d ", (int)at(&p.countvar, kk, 0));
        else                        printf(" %d ", -1);
        printf("\n");
    }
    return 0;
}
