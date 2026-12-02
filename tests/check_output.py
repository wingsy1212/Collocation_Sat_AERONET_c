#!/usr/bin/env python3
"""Independent check of collocate output for one granule.

Recomputes the expected rows from the granule (netCDF4 auto mask/scale) and the AERONET
file, using only the plan and header, and compares with what collocate printed.

  python tests/check_output.py <plan> <header> <granule.nc> <aeronet_file> <frac_jday> <gap_min> <data>
"""
import sys

import netCDF4
import numpy as np

plan_f, header_f, granule, afile, frac, gap, data_f = sys.argv[1:8]
frac, gap = float(frac), float(gap) / 1440.0

# ---- plan ----
plan = {'VAR': []}
for line in open(plan_f):
    line = line.split('#')[0].split()
    if not line:
        continue
    k, rest = line[0], line[1:]
    if k == 'VAR':
        opts = dict((o.split('=', 1) + [''])[:2] for o in rest[2:])
        names = opts['names'].split(',') if 'names' in opts else None
        plan['VAR'].append((rest[0], rest[1], int(opts['band']) if 'band' in opts else None,
                            opts['labels'].split(',') if 'labels' in opts else None, names, 'raw' in opts))
    else:
        plan[k] = rest
header = [l.rstrip('\n').split('\t')[1] for l in open(header_f)]
col = {n: i for i, n in enumerate(header)}

with open(granule, 'rb') as f:
    is_hdf4 = f.read(4) == b'\x0e\x03\x13\x01'
if is_hdf4:
    from pyhdf.SD import SD
    sd = SD(granule)
else:
    ds = netCDF4.Dataset(granule)


def get_hdf4(path):
    """HDF4 SDS unpacked by hand: fill / valid_range -> -9999, else scale*(x - offset)."""
    s = sd.select(path.split('/')[-1])
    a = np.asarray(s[:], dtype='f8')
    at = s.attributes()
    bad = np.isnan(a)
    if '_FillValue' in at:
        bad |= a == at['_FillValue']
    vr = at.get('valid_range')
    if vr is not None and vr[0] <= vr[1]:
        bad |= (a < vr[0]) | (a > vr[1])
    a = at.get('scale_factor', 1.0) * (a - at.get('add_offset', 0.0))
    a[bad] = -9999.0
    return a


def get_raw(path):
    """stored values, no masking or scaling"""
    if is_hdf4:
        return np.asarray(sd.select(path.split('/')[-1])[:], dtype='f8')
    node = ds
    for g in path.strip('/').split('/')[:-1]:
        node = node.groups[g]
    v = node.variables[path.split('/')[-1]]
    v.set_auto_maskandscale(False)
    return np.asarray(v[:], dtype='f8')


def get(path):
    if is_hdf4:
        return get_hdf4(path)
    node = ds
    for g in path.strip('/').split('/')[:-1]:
        node = node.groups[g]
    v = node.variables[path.split('/')[-1]]
    v.set_auto_maskandscale(True)
    a = v[:]
    return np.ma.filled(a.astype('f8'), -9999.0)


lat, lon = get(plan['LAT'][0]), get(plan['LON'][0])
ny, nx = lat.shape
ref = get(plan['REF'][0])
if 'band=' in ' '.join(plan['REF']):
    ref = ref[..., int(plan['REF'][1].split('=')[1])] if ref.shape[:2] == (ny, nx) else ref[int(plan['REF'][1].split('=')[1])]
valid_min = float(plan['VALID_MIN'][0])
max_deg = float(plan.get('MAX_DEG', ['0.3'])[0])
surf = get(plan['SURFACE'][0]) if 'SURFACE' in plan else None
surf_val = float(plan['SURFACE'][1]) if 'SURFACE' in plan else None

# ---- AERONET: sites and records inside the window, fields by header name ----
FILE_NAMES = ['AOD_1640nm', 'AOD_1020nm', 'AOD_870nm', 'AOD_865nm', 'AOD_779nm', 'AOD_675nm',
              'AOD_667nm', 'AOD_620nm', 'AOD_560nm', 'AOD_555nm', 'AOD_551nm', 'AOD_532nm',
              'AOD_531nm', 'AOD_510nm', 'AOD_500nm', 'AOD_490nm', 'AOD_443nm', 'AOD_440nm',
              'AOD_412nm', 'AOD_400nm', 'AOD_380nm', 'AOD_340nm', 'AOD_554nm',
              'Precipitable_Water(cm)', 'Ozone(Dobson)', 'Fine_AOD', 'eta', 'Fine_AE', 'Total_AE']
OUT_NAMES = ['AOD_1640nm', 'AOD_1020nm', 'AOD_870nm', 'AOD_865nm', 'AOD_779nm',
             'AOD_675nm', 'AOD_667nm', 'AOD_620nm', 'AOD_560nm', 'AOD_555nm', 'AOD_551nm',
             'AOD_532nm', 'AOD_531nm', 'AOD_510nm', 'AOD_500nm', 'AOD_490nm', 'AOD_443nm',
             'AOD_440nm', 'AOD_412nm', 'AOD_400nm', 'AOD_380nm', 'AOD_340nm', 'AOD_554nm',
             'prep_water', 'ozone', 'Faod', 'eta', 'FAE', 'TotalAE']
lines = open(afile).read().splitlines()
if lines and not lines[0][:1].isdigit():
    hdr = lines.pop(0).split(',')
    cols = [hdr.index(n) for n in FILE_NAMES]
else:
    cols = list(range(6, 35))
recs = {}
for line in lines:
    f = line.strip().split(',')
    jd = float(f[5])
    if abs(jd - frac - 0.00069) < gap:
        recs.setdefault((float(f[1]), float(f[2]), int(f[0])), []).append(
            [float(f[c]) if f[c][:1] not in ('N', '') else -9999.0 for c in cols])
sites = list(recs)

# ---- expected matches ----
def dlon(a, b):
    d = np.abs(a - b)
    return np.where(d > 180, 360 - d, d)

expected = {}                                     # (pixel, site index) -> True
for k in range(ny * nx):
    j, i = divmod(k, nx)
    if lat[j, i] == -9999 or lon[j, i] == -9999:
        continue
    if surf is not None and surf[j, i] != surf_val:
        continue
    if not any(abs(lat[j, i] - s[0]) < max_deg and dlon(lon[j, i], s[1]) < max_deg for s in sites):
        continue
    d = [(lat[j, i] - s[0]) ** 2 + dlon(lon[j, i], s[1]) ** 2 for s in sites]
    b = int(np.argmin(d))
    for si, s in enumerate(sites):                 # nearest site + co-located sites
        if si == b or (s[0] == sites[b][0] and s[1] == sites[b][1]):
            expected[(k, si)] = True
per_site = np.bincount([si for _, si in expected], minlength=len(sites))
expected = {ks: True for ks in expected if ref[ks[0] // nx, ks[0] % nx] >= valid_min}

# ---- compare ----
rows = [list(map(float, l.split())) for l in open(data_f) if l.strip()]
errors = []
if any(len(r) != len(header) for r in rows):
    errors.append(f'row length {set(map(len, rows))} != header length {len(header)}')
site_index = {(s[0], s[1], s[2]): si for si, s in enumerate(sites)}
pix_of = {}
for r in rows:
    d = (lat - r[col['MOD-LAT']]) ** 2 + (lon - r[col['MOD-LON']]) ** 2
    si = min(site_index, key=lambda s: abs(s[0] - r[col['AERO-LAT']]) + abs(s[1] - r[col['AERO-LON']])
             + abs(s[2] - r[col['site_id']]))
    pix_of[id(r)] = (int(np.argmin(d)), site_index[si])
got = sorted(pix_of.values())
if got != sorted(expected):
    errors.append(f'pixel/site set differs: got {len(got)}, expected {len(expected)}')

nchecked = 0
for r in rows:
    k, s = pix_of[id(r)]
    j, i = divmod(k, nx)
    if (k, s) not in expected:
        continue
    site = sites[s]
    if abs(r[col['AERO-LAT']] - site[0]) > 1e-3 or abs(r[col['AERO-LON']] - site[1]) > 1e-3:
        errors.append(f'pixel {k}: wrong site')
    for fi, name in enumerate(OUT_NAMES):          # every averaged AERONET field
        v = [x[fi] for x in recs[site] if x[fi] >= 0]
        e = float(np.mean(np.float32(v), dtype=np.float32)) if v else -9999.0
        if abs(r[col[name]] - e) > 1e-4 * max(1.0, abs(e)):
            errors.append(f'pixel {k}: {name} {r[col[name]]} vs {e}')
    if int(r[col['num_Adata']]) != len(recs[site]):
        errors.append(f'pixel {k}: num_Adata {r[col["num_Adata"]]} vs {len(recs[site])}')
    if plan.get('COUNT', ['none'])[0] == 'site' and int(r[-1]) != per_site[s]:
        errors.append(f'pixel {k}: count {r[-1]} vs {per_site[s]}')
    for path, name, band, labels, full, raw in plan['VAR']:
        a = get_raw(path) if raw else get(path)
        if a.ndim == 2:
            vals, names = [a[j, i]], [name]
        else:
            band_axis = 2 if a.shape[:2] == (ny, nx) else 0
            v = a[j, i, :] if band_axis == 2 else a[:, j, i]
            if band is not None:
                vals, names = [v[band]], [name]
            else:
                vals = list(v)
                names = full or ([f'{name}_{l}' for l in labels] if labels else [f'{name}_{b}' for b in range(len(vals))])
        for n, e in zip(names, vals):
            g_ = r[col[n]]
            if abs(g_ - e) > 1e-5 * max(1.0, abs(e)):
                errors.append(f'pixel {k}: {n} = {g_}, expected {e}')
            nchecked += 1
    # 3x3 standard error of REF
    box = ref[max(j - 1, 0):j + 2, max(i - 1, 0):i + 2]
    nb = np.sum(box >= 0) - (1 if ref[j, i] >= 0 else 0)
    ok = box[(box >= 0) & (box <= 6)]
    e = -1.0 if (ref[j, i] < 0 or nb < 1 or ok.size < 2) else np.std(ok, ddof=1) / np.sqrt(ok.size)
    if abs(r[col['stdaod']] - e) > 1e-5:
        errors.append(f'pixel {k}: stdaod {r[col["stdaod"]]} vs {e}')

print(f'{len(rows)} rows, {len(expected)} expected, {nchecked} satellite values compared, '
      f'{len(errors)} problems')
for e in errors[:20]:
    print('  ', e)
sys.exit(1 if errors else 0)
