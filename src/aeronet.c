/* aeronet.c - read and time-average AERONET V3 level 2.0 combined AOD+SDA records.
 * Moved out of viirs_aeronet_{land,ocean}v10.c (J. Zhang, Y. Shi).  The averaging
 * is unchanged.  Reading now maps columns by the header line when the file has one
 * (current files add an Empty_Col after AOD_380nm, which shifted every later column
 * in the old fixed-position reader); site ids of any length; bounded record buffer.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "calculate_eta.h"
#include "aeronet.h"

#define  MAX_CHAR       1500      /* maximum characters in a line */

const char *aeronet_colnames[AN_PTR] = {
    "jday", "AOD_1640nm", "AOD_1020nm", "AOD_870nm", "AOD_865nm", "AOD_779nm",
    "AOD_675nm", "AOD_667nm", "AOD_620nm", "AOD_560nm", "AOD_555nm", "AOD_551nm",
    "AOD_532nm", "AOD_531nm", "AOD_510nm", "AOD_500nm", "AOD_490nm", "AOD_443nm",
    "AOD_440nm", "AOD_412nm", "AOD_400nm", "AOD_380nm", "AOD_340nm", "AOD_554nm",
    "prep_water", "ozone", "Faod", "eta", "FAE", "TotalAE", "num_Adata",
    "calculated_eta", "calculated_FAE", "calculated_TotalAE", "median_554", "max554",
    "min554", "stddev554", "stddev870", "stddev675", "stddev440", "stddevFAOD",
    "stddevETA", "stddevFAE", "stddevTotalAE", "site_id", "Elevation", "AERO-LAT",
    "AERO-LON"
};

/* standard error of the mean from running sums */
static float stderr_of(float sum2, float sum, float n)
{
    return sqrt((sum2 - (sum * sum / n)) / (n - 1.0)) / sqrt(n * 1.0);
}

/* names of AERONET fields 1..29 in the file header (index 0 is jday) */
static const char *file_colnames[30] = {
    "Day_of_Year(Fraction)", "AOD_1640nm", "AOD_1020nm", "AOD_870nm", "AOD_865nm",
    "AOD_779nm", "AOD_675nm", "AOD_667nm", "AOD_620nm", "AOD_560nm", "AOD_555nm",
    "AOD_551nm", "AOD_532nm", "AOD_531nm", "AOD_510nm", "AOD_500nm", "AOD_490nm",
    "AOD_443nm", "AOD_440nm", "AOD_412nm", "AOD_400nm", "AOD_380nm", "AOD_340nm",
    "AOD_554nm", "Precipitable_Water(cm)", "Ozone(Dobson)", "Fine_AOD", "eta", "Fine_AE",
    "Total_AE"
};

#define  MAX_TOK        80

/* split a comma separated line in place; returns the number of fields */
static int split_csv(char *line, char *tok[], int maxtok)
{
    int n = 0;
    char *p = line, *e;
    if ((e = strpbrk(line, "\r\n"))) *e = '\0';
    while (n < maxtok) {
        tok[n++] = p;
        if (!(p = strchr(p, ','))) break;
        *p++ = '\0';
    }
    return n;
}

int readaeronet(const char *filename, int myear, float mday, float day_gap,
                float aeronetarr[][AN_PTR])
{
    FILE    *fp;
    char    line[MAX_CHAR], *tok[MAX_TOK];
    int     i, j, k, year, rmon, rday, nrec, ct, num, ntok, lineno = 0;
    int     colmap[30];
    float   jday, tmplat, tmplon, tempval;
    float   linedata[AN_PTR], tmp[AN_PTR], std1[AN_PTR], tot1[AN_PTR];
    static float internal[AN_MAXREC][AN_PTR];
    int     ctarr[AN_MAXREC + 1];
    float   max554, min554, median554;
    double  WAVLEN[5] = {0.870, 0.675, 0.500, 0.440, 0.380};
    double  TAU[5];
    char    *apriori_type[] = {"stan", "stan"};
    struct  result r;

    if ((fp = fopen(filename, "r")) == NULL) {
        fprintf(stderr, "Can not open AERONET file %s\n", filename);
        exit(2);
    }

    /* Column layout: files with a header line ("Site_ID,...") are read by column name,
     * which handles the extra Empty_Col of the current files; files without a header
     * use the original fixed layout (id,lat,lon,date,elev,jday, then 29 fields). */
    for (i = 0; i < 30; i++) colmap[i] = 5 + i;

    /* keep the records inside the time window */
    nrec = 0;
    while (fgets(line, MAX_CHAR, fp) != NULL) {
        lineno++;
        ntok = split_csv(line, tok, MAX_TOK);
        if (lineno == 1 && !(tok[0][0] >= '0' && tok[0][0] <= '9')) {
            for (i = 0; i < 30; i++) {
                for (j = 0; j < ntok && strcmp(tok[j], file_colnames[i]); j++) ;
                if (j == ntok) {
                    fprintf(stderr, "AERONET file %s: column %s not in header\n", filename, file_colnames[i]);
                    exit(2);
                }
                colmap[i] = j;
            }
            continue;
        }
        if (ntok < 6 || sscanf(tok[3], "%d:%d:%d", &rday, &rmon, &year) != 3) continue;
        jday = atof(tok[colmap[0]]);
        if (!((myear == year) && (fabs(jday - mday - 0.00069) < day_gap))) continue;

        linedata[0] = jday;
        for (i = 1; i < 30; i++) {
            if (colmap[i] >= ntok || tok[colmap[i]][0] == 'N' || tok[colmap[i]][0] == '\0')
                linedata[i] = -9999.;
            else
                linedata[i] = atof(tok[colmap[i]]);
        }
        for (i = 30; i < 45; i++) linedata[i] = 0.;
        linedata[AN_SITEID] = atoi(tok[0]);
        linedata[46] = atof(tok[4]);
        linedata[AN_LAT] = atof(tok[1]);
        linedata[AN_LON] = atof(tok[2]);
        if (nrec >= AN_MAXREC) {
            fprintf(stderr, "Too many AERONET records in the time window (> %d)\n", AN_MAXREC);
            exit(2);
        }
        for (i = 0; i < AN_PTR; i++) internal[nrec][i] = linedata[i];
        nrec++;
    }
    fclose(fp);

    /* Bring each site's records together (first-appearance order of the sites, file order
     * within a site); a site = same Site_ID and coordinates.  A daily file merged from updates
     * can hold one site in several separate blocks; without this each block became its own
     * "site" and only the first block was used.  Grouped files are unchanged.  Different
     * sites at the same coordinates (e.g. GSFC 0004 and 1688) stay separate. */
    if (nrec > 1) {
        static int   grp[AN_MAXREC];
        static float sorted[AN_MAXREC][AN_PTR];
        float glat[AN_LENGTH * 4], glon[AN_LENGTH * 4], gid[AN_LENGTH * 4];
        int   ng = 0, g, n = 0;
        for (i = 0; i < nrec; i++) {
            for (g = 0; g < ng; g++)
                if (internal[i][AN_SITEID] == gid[g] && fabs(internal[i][AN_LAT] - glat[g]) < 0.001 &&
                    fabs(internal[i][AN_LON] - glon[g]) < 0.001)
                    break;
            if (g == ng) {
                if (ng >= AN_LENGTH * 4) {
                    fprintf(stderr, "Too many AERONET sites in the time window (> %d)\n", AN_LENGTH);
                    exit(2);
                }
                glat[ng] = internal[i][AN_LAT];
                glon[ng] = internal[i][AN_LON];
                gid[ng]  = internal[i][AN_SITEID];
                ng++;
            }
            grp[i] = g;
        }
        for (g = 0; g < ng; g++)
            for (i = 0; i < nrec; i++)
                if (grp[i] == g) memcpy(sorted[n++], internal[i], sizeof(internal[i]));
        memcpy(internal, sorted, (size_t)nrec * sizeof(internal[0]));
    }

    /* split the records into sites (now grouped by site) */
    ct = 0;
    if (nrec > 0) {
        tmplat = internal[0][AN_LAT];
        tmplon = internal[0][AN_LON];
        ct = 1;
        ctarr[0] = 0;
    }
    for (i = 0; i < nrec; i++) {
        if (fabs(internal[i][AN_LAT] - tmplat) >= 0.001 || fabs(internal[i][AN_LON] - tmplon) >= 0.001 ||
            (i > 0 && internal[i][AN_SITEID] != internal[i - 1][AN_SITEID])) {
            ctarr[ct] = i;
            ct++;
            tmplat = internal[i][AN_LAT];
            tmplon = internal[i][AN_LON];
        }
    }
    ctarr[ct] = nrec;
    if (ct > AN_LENGTH) {
        fprintf(stderr, "Too many AERONET sites in the time window (> %d)\n", AN_LENGTH);
        exit(2);
    }

    /* average each site */
    for (k = 0; k < ct; k++) {
        float sd[AN_PTR];
        max554 = 0.; min554 = 10.; median554 = -9999.;
        for (i = 0; i < AN_PTR; i++) sd[i] = -9999.;
        for (i = 0; i < 30; i++) { tmp[i] = 0; std1[i] = 0; tot1[i] = 0; }

        for (i = ctarr[k]; i < ctarr[k + 1]; i++) {
            for (j = 0; j < 30; j++) {
                if (internal[i][j] >= 0) {
                    tot1[j] += internal[i][j];
                    std1[j] += internal[i][j] * 1.0 * internal[i][j];
                    tmp[j]++;
                }
            }
            if (internal[i][23] >= max554) max554 = internal[i][23];
            if (internal[i][23] <= min554) min554 = internal[i][23];
        }
        if (tmp[23] > 1) {
            for (i = ctarr[k]; i < ctarr[k + 1] - 1; i++)
                for (j = i + 1; j < ctarr[k + 1]; j++)
                    if (internal[j][23] < internal[i][23]) {
                        tempval = internal[i][23];
                        internal[i][23] = internal[j][23];
                        internal[j][23] = tempval;
                    }
            num = ctarr[k + 1] - ctarr[k];
            if (num % 2 == 0)
                median554 = (internal[ctarr[k] + num / 2][23] + internal[ctarr[k] + num / 2 - 1][23]) / 2.0;
            else
                median554 = internal[ctarr[k] + num / 2][23];
            sd[23] = stderr_of(std1[23], tot1[23], tmp[23]);
        }
        if (tmp[23] == 1.) median554 = internal[ctarr[k]][23];
        if (tmp[3]  > 1) sd[3]  = stderr_of(std1[3],  tot1[3],  tmp[3]);
        if (tmp[6]  > 1) sd[6]  = stderr_of(std1[6],  tot1[6],  tmp[6]);
        if (tmp[18] > 1) sd[18] = stderr_of(std1[18], tot1[18], tmp[18]);
        if (tmp[26] > 1) sd[26] = stderr_of(std1[26], tot1[26], tmp[26]);
        if (tmp[27] > 1) sd[27] = stderr_of(std1[27], tot1[27], tmp[27]);
        if (tmp[28] > 1) sd[28] = stderr_of(std1[28], tot1[28], tmp[28]);
        if (tmp[29] > 1) sd[29] = stderr_of(std1[29], tot1[29], tmp[29]);

        for (j = 0; j < 30; j++)
            aeronetarr[k][j] = (tmp[j] > 0) ? tot1[j] / tmp[j] : -9999;

        /* eta, fine AE and total AE from the averaged spectrum */
        aeronetarr[k][31] = aeronetarr[k][32] = aeronetarr[k][33] = -9999.;
        if (aeronetarr[k][3] > 0 && aeronetarr[k][6] > 0 && aeronetarr[k][15] > 0 &&
            aeronetarr[k][18] > 0 && aeronetarr[k][21] > 0) {
            TAU[0] = aeronetarr[k][3];  TAU[1] = aeronetarr[k][6];  TAU[2] = aeronetarr[k][15];
            TAU[3] = aeronetarr[k][18]; TAU[4] = aeronetarr[k][21];
            r = tauf_tauc(TAU, WAVLEN, 5, apriori_type, 'y', 'y', .006, 0.5, 2);
            aeronetarr[k][31] = r.eta;
            aeronetarr[k][32] = r.alpha_f;
            aeronetarr[k][33] = r.alpha;
        }
        aeronetarr[k][30] = ctarr[k + 1] - ctarr[k];
        aeronetarr[k][34] = median554;
        aeronetarr[k][35] = max554;
        aeronetarr[k][36] = min554;
        aeronetarr[k][37] = sd[23];
        aeronetarr[k][38] = sd[3];
        aeronetarr[k][39] = sd[6];
        aeronetarr[k][40] = sd[18];
        aeronetarr[k][41] = sd[26];
        aeronetarr[k][42] = sd[27];
        aeronetarr[k][43] = sd[28];
        aeronetarr[k][44] = sd[29];
        for (j = AN_SITEID; j < AN_PTR; j++) aeronetarr[k][j] = internal[ctarr[k]][j];
    }
    return ct;
}
