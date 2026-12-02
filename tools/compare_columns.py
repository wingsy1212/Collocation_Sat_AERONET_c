#!/usr/bin/env python3
"""Column-by-column comparison of two .avg files in the same layout, for records matched by
site_id and granule time (MODIS_TIME within 1 minute).  Prints, per column, the share of
matched records with identical values (|d| <= 1e-4 or relative 1e-5) and the mean |d|.

  python tools/compare_columns.py <new.avg> <ref.avg> <layout header> [--year 2008] [--out x.csv]
"""
import argparse
import csv

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('new')
ap.add_argument('ref')
ap.add_argument('header')
ap.add_argument('--year', type=int)
ap.add_argument('--time', default='MODIS_TIME')
ap.add_argument('--out')
a = ap.parse_args()
names = [l.rstrip('\n').split('\t')[1] for l in open(a.header) if '\t' in l]
isite, itime, iyear = names.index('site_id'), names.index(a.time), names.index('year')


def load(path):
    d = {}
    for l in open(path):
        f = l.split()
        if len(f) != len(names) or (a.year and int(float(f[iyear])) != a.year):
            continue
        d.setdefault((int(float(f[isite])), round(float(f[itime]) * 1440)), f)
    return d


new, ref = load(a.new), load(a.ref)
pairs = []
for k, f in new.items():
    for dt in (0, -1, 1):
        g = ref.get((k[0], k[1] + dt))
        if g is not None:
            pairs.append((f, g))
            break
print(f'{len(new)} new, {len(ref)} reference records, {len(pairs)} matched')
rows = []
for j, n in enumerate(names):
    same, diffs, nboth = 0, [], 0
    for f, g in pairs:
        try:
            x, y = float(f[j]), float(g[j])
        except ValueError:                          # text column (site name)
            same += f[j] == g[j]
            continue
        if abs(x - y) <= max(1e-4, 1e-5 * abs(y)):
            same += 1
        if x != -9999 and y != -9999:
            diffs.append(abs(x - y))
            nboth += 1
    rows.append((j, n, 100.0 * same / max(1, len(pairs)), np.mean(diffs) if diffs else 0.0, nboth))
for j, n, p, d, nb in rows:
    flag = '' if p >= 99 else '  <--'
    print(f'{j:4d} {n:50s} identical {p:6.2f}%  mean|d| {d:.5f}{flag}')
if a.out:
    with open(a.out, 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['index', 'column', 'percent_identical', 'mean_abs_diff', 'n_both_valid'])
        w.writerows(rows)
