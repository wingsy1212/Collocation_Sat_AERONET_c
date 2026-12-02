/* aeronet.h - reader for the combined AERONET V3 AOD+SDA time-based daily files */
#ifndef AERONET_H
#define AERONET_H

#define  AN_LENGTH      2000      /* maximum number of AERONET sites in one time window */
#define  AN_PTR         49        /* values stored per site (see column map below) */
#define  AN_MAXREC      5000      /* maximum AERONET records inside one time window */

/* Column map of one site row (output column = index + 1, because "year" is printed first)
 *  0      jday (fractional day of year, averaged)
 *  1-29   averaged AERONET fields (AOD 1640..340nm, AOD_554nm, water, ozone, Faod, eta, FAE, TotalAE)
 *  30     number of AERONET records averaged
 *  31-33  eta, FAE, TotalAE recomputed from the averaged AOD with tauf_tauc
 *  34-37  median, max, min, std error of AOD 554nm
 *  38-44  std errors of AOD 870, 675, 440, FAOD, eta, FAE, TotalAE
 *  45-48  site id, elevation, latitude, longitude
 */
#define  AN_SITEID      45
#define  AN_LAT         47
#define  AN_LON         48

extern const char *aeronet_colnames[AN_PTR];

/* Read filename, keep records of year myear with |jday - mday| < day_gap, and average
 * them per site.  Returns the number of sites written to aeronetarr. */
int readaeronet(const char *filename, int myear, float mday, float day_gap,
                float aeronetarr[][AN_PTR]);

#endif
