#!/usr/bin/env python3
"""Average collocated cells per AERONET site and granule (replaces average_databasev6.pl).

Input is the .data/.header pair written by run_collocation.py (one row per satellite cell).
Rows are grouped by (site_id, AERONET jday, mtime): one group = one site in one granule.
Within a group, rows are kept when they pass the filters

  ls_codes   L_S_FLAG in the list          (Perl --LS_codes)
  qa_codes   L_O_QA in the list            (Perl --QA_codes)
  max_km     cell-site great-circle distance <= max_km   (Perl --latlon_km_diff, in metres there)
  max_deg    |dlat| and |dlon| <= max_deg  (Perl --latlon_deg_diff)

and every column is averaged over the kept rows, ignoring fill (-9999).

Output, same layout as the Perl script so existing readers work:
  <out>          all header columns averaged, [site_name], n_used, n_latlon, n_qa
  <out>.header   index<TAB>name for <out>
With `layout` (an old header file, index<TAB>name), <out> instead has exactly the columns of
that header, in its order (old names such as AERO_LAT, MODIS_TIME, Site_name are mapped, see
LAYOUT_ALIASES); columns the new data does not have are -9999.  The full output is then
written to <out>full (e.g. X.avgfull) with its own header.
  <out>.std      site_id, jday, mtime, then <col>_std and <col>_n for each satellite column
  <out>.std.header

Differences from average_databasev6.pl (intentional):
  - a fill value no longer resets the running sum (Perl restarted the mean after each fill)
  - `circular` columns (azimuths) use a circular mean
  - `mode` columns (flags) use the most frequent value (ties -> smallest) instead of a mean
  - output is sorted by mtime, site_id instead of Perl hash order

  python average.py --data X.data --header X.header --out X.avg [--qa 0] [--ls 1] [--max-km 27.5]
"""
import argparse
import math
import sys
from collections import Counter, defaultdict

import numpy as np

FILL = -9999.0
# values the old collocation programs wrote for fill; mapped to FILL like the Perl script
OLD_FILLS = {'-999.000000', '-9.999001', '-0.999900'}
R_EARTH_KM = 6373.0                         # same radius as the Perl script


# old layout column name -> name in the new output (compared case-insensitively)
LAYOUT_ALIASES = {
    'median554': 'median_554', 'aero_lat': 'AERO-LAT', 'aero_lon': 'AERO-LON',
    'mod_lat': 'MOD-LAT', 'mod_lon': 'MOD-LON', 'modis_time': 'mtime',
    'aod_std_550_dt': 'stdaod', 'num_potential_modis_collocated': 'potentialnumberaod',
    'site_name': 'site_name', 'num_modis_within_qa_and_latlon_range': 'n_used',
    'num_modis_within_latlon_range': 'n_latlon', 'num_modis_within_qa_range': 'n_qa',
}


def layout_map(layout_names, names):
    """index into `names` for each layout column (None = not available -> fill)"""
    low = {n.lower(): i for i, n in enumerate(names)}
    out = []
    for n in layout_names:
        k = LAYOUT_ALIASES.get(n.lower(), n).lower()
        out.append(low.get(k))
    return out


def read_header(path):
    names = {}
    for line in open(path):
        if line.strip():
            i, n = line.rstrip('\n').split('\t')
            names[int(i)] = n
    return [names[i] for i in range(len(names))]


def read_site_names(path):
    lookup = {}
    if path:
        for line in open(path):
            if ',' in line:
                i, n = line.split(',', 1)
                lookup[int(i)] = n.strip()
    return lookup


def great_circle_km(lat1, lon1, lat2, lon2):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    c = (math.cos(p1) * math.cos(p2) * math.cos(math.radians(lon1 - lon2))
         + math.sin(p1) * math.sin(p2))
    return R_EARTH_KM * math.acos(max(-1.0, min(1.0, c)))


def code_in(value, codes):
    return codes is None or (value != FILL and int(round(value)) in codes)


def circular_mean_std(v):
    rad = np.radians(v)
    m = math.degrees(math.atan2(np.mean(np.sin(rad)), np.mean(np.cos(rad))))
    if m < 0 and np.all(v >= 0):           # keep the input convention (0..360 or -180..180)
        m += 360.0
    d = (v - m + 180.0) % 360.0 - 180.0
    return m, (float(np.std(d, ddof=1)) if v.size > 1 else FILL)


def mode_value(v):
    c = Counter(v.tolist())
    top = max(c.values())
    return min(x for x, n in c.items() if n == top)


def average(data, header, out, qa_codes=None, ls_codes=None, max_km=None, max_deg=None,
            circular=(), mode=(), site_names=None, layout=None):
    names = read_header(header)
    col = {n: i for i, n in enumerate(names)}
    for need in ('site_id', 'jday', 'mtime', 'AERO-LAT', 'AERO-LON', 'MOD-LAT', 'MOD-LON'):
        if need not in col:
            raise ValueError(f'{header}: column {need} missing')
    if qa_codes is not None and 'L_O_QA' not in col:
        raise ValueError(f'qa_codes given but {header} has no L_O_QA column')
    if ls_codes is not None and 'L_S_FLAG' not in col:
        raise ValueError(f'ls_codes given but {header} has no L_S_FLAG column')
    circ = {col[n] for n in circular if n in col}
    modec = {col[n] for n in mode if n in col}
    sat0 = col['MOD-LAT']                   # satellite columns start here
    sites = read_site_names(site_names)
    qa_codes = None if qa_codes is None else {int(c) for c in qa_codes}
    ls_codes = None if ls_codes is None else {int(c) for c in ls_codes}

    groups = defaultdict(list)
    nbad = 0
    for line in open(data):
        f = line.split()
        if not f:
            continue
        if len(f) != len(names):
            nbad += 1
            continue
        try:
            row = [FILL if (x in OLD_FILLS or x.lower() in ('nan', '-nan')) else float(x) for x in f]
        except ValueError:
            nbad += 1
            continue
        groups[(row[col['site_id']], row[col['jday']], row[col['mtime']])].append(row)
    if nbad:
        print(f'{data}: skipped {nbad} malformed rows', file=sys.stderr)

    out_rows, std_rows = [], []
    for key in sorted(groups, key=lambda k: (k[2], k[0], k[1])):
        n_used = n_latlon = n_qa = 0
        kept = []
        for r in groups[key]:
            ls_ok = ls_codes is None or code_in(r[col['L_S_FLAG']], ls_codes)
            qa_ok = qa_codes is None or code_in(r[col['L_O_QA']], qa_codes)
            if max_km is not None:
                loc_ok = great_circle_km(r[col['AERO-LAT']], r[col['AERO-LON']],
                                         r[col['MOD-LAT']], r[col['MOD-LON']]) <= max_km
            elif max_deg is not None:
                loc_ok = (abs(r[col['AERO-LAT']] - r[col['MOD-LAT']]) <= max_deg and
                          abs(r[col['AERO-LON']] - r[col['MOD-LON']]) <= max_deg)
            else:
                loc_ok = True
            n_latlon += ls_ok and loc_ok
            n_qa += ls_ok and qa_ok
            if ls_ok and qa_ok and loc_ok:
                kept.append(r)
                n_used += 1
        if not kept:
            continue
        a = np.array(kept)
        avg, std, cnt = [], [], []
        for j in range(a.shape[1]):
            v = a[:, j][a[:, j] != FILL]
            if v.size == 0:
                m, s = FILL, FILL
            elif j in circ:
                m, s = circular_mean_std(v)
            elif j in modec:
                m, s = mode_value(v), (float(np.std(v, ddof=1)) if v.size > 1 else FILL)
            else:
                m, s = float(np.mean(v)), (float(np.std(v, ddof=1)) if v.size > 1 else FILL)
            avg.append(m)
            std.append(s)
            cnt.append(v.size)
        out_rows.append((avg, sites.get(int(key[0]), 'unknown') if sites else None, n_used, n_latlon, n_qa))
        std_rows.append(' '.join(f'{x:.6f}' for x in key) + ' ' +
                        ' '.join(f'{std[j]:.6f} {cnt[j]}' for j in range(sat0, len(names))) + '\n')

    extra = (['site_name'] if sites else []) + ['n_used', 'n_latlon', 'n_qa']
    full = names + extra
    full_out = out + 'full' if layout else out
    with open(full_out, 'w') as fo:
        for avg, sname, *cnt in out_rows:
            fo.write(' '.join([f'{x:.6f}' for x in avg] + ([sname] if sname else []) +
                              [str(c) for c in cnt]) + '\n')
    with open(full_out + '.header', 'w') as fo:
        fo.writelines(f'{i}\t{n}\n' for i, n in enumerate(full))
    if layout:
        lnames = read_header(layout)
        lmap = layout_map(lnames, full)
        if 'site_name' in [LAYOUT_ALIASES.get(n.lower(), n) for n in lnames] and not sites:
            raise ValueError(f'layout {layout} has Site_name: set site_names')
        with open(out, 'w') as fo:
            for avg, sname, *cnt in out_rows:
                vals = [f'{x:.6f}' for x in avg] + ([sname] if sname else []) + [str(c) for c in cnt]
                fo.write(' '.join(vals[j] if j is not None else f'{FILL:.6f}' for j in lmap) + '\n')
        with open(out + '.header', 'w') as fo:
            fo.writelines(f'{i}\t{n}\n' for i, n in enumerate(lnames))
        missing = [n for n, j in zip(lnames, lmap) if j is None]
        dropped = [n for n in full if n not in {full[j] for j in lmap if j is not None}]
        with open(out + '.layout.txt', 'w') as fo:
            fo.write(f'layout {layout}: {len(lnames)} columns\n'
                     f'filled with {FILL:g} (not in the new output): {", ".join(missing) or "none"}\n'
                     f'in {full_out} but not in the layout: {", ".join(dropped) or "none"}\n')
    with open(out + '.std', 'w') as fo:
        fo.writelines(std_rows)
    snames = ['site_id', 'jday', 'mtime'] + [f'{n}_{k}' for n in names[sat0:] for k in ('std', 'n')]
    with open(out + '.std.header', 'w') as fo:
        fo.writelines(f'{i}\t{n}\n' for i, n in enumerate(snames))
    return len(out_rows), sum(len(g) for g in groups.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data', required=True)
    ap.add_argument('--header', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--qa', help='comma list of L_O_QA values to keep')
    ap.add_argument('--ls', help='comma list of L_S_FLAG values to keep')
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--max-km', type=float)
    g.add_argument('--max-deg', type=float)
    ap.add_argument('--circular', default='', help='comma list of columns averaged as angles')
    ap.add_argument('--mode', default='', help='comma list of flag columns (most frequent value)')
    ap.add_argument('--site-names', help='AERONET "id, name" list')
    ap.add_argument('--layout', help='old header file; write <out> in exactly that column layout')
    a = ap.parse_args()
    split = lambda s: [x for x in s.split(',') if x] if s else None
    ngrp, nrow = average(a.data, a.header, a.out, split(a.qa), split(a.ls), a.max_km, a.max_deg,
                         split(a.circular) or (), split(a.mode) or (), a.site_names, a.layout)
    print(f'{nrow} rows -> {ngrp} averaged site/granule records -> {a.out}')


if __name__ == '__main__':
    main()
