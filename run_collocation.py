#!/usr/bin/env python3
"""Satellite L2 aerosol / AERONET collocation driver.

Replaces get_varids.py / get_varids.pro and the per-sensor wrappers.  A sensor is
described by one YAML file in sensors/; this script checks it against a granule,
writes the plan file the C program reads, and runs the C program over a date range.

  # check a sensor config against one granule, write plan + header, no AERONET needed
  python run_collocation.py plan  --sensor pace_oci_uaa --surface ocean --sample <granule.nc>

  # collocate a date range (YYYY-JJJ, inclusive)
  python run_collocation.py run   --sensor pace_oci_uaa --start 2025-155 --end 2025-160 \
        --out <output_dir> [--aeronet-dir <dir>] [--surface ocean land] [--workers 8]

  # average an existing .data file again with other filters
  python run_collocation.py average --sensor pace_oci_uaa --surface ocean --data <file.data> \
        [--qa 0,1] [--max-km 15] [--out <file.avg>]

Each granule is collocated into its own file, <out>/granules/<surface>/<YYYYJJJ>/<granule>.data
(empty if nothing matched; <granule>.err if it failed).  Rerunning the same command skips
granules that are done, so only failed/missing ones run again (--redo forces all); `gather`
recombines the per-granule files without collocating.
Pixel-level data are also written per month with a header line:
<out>/monthly/<sensor>_<surface>_<YYYYMM>.data (--no-monthly to skip).

Output per surface: <out>/<sensor>_<surface>_<start>_<end>.data (one row per cell) with its
.header (index<TAB>name), then the per-site/granule average .avg, .avg.header, .avg.std
(see average.py).  Filters come from the sensor YAML (average:) and can be overridden.
"""
import argparse
import glob
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import netCDF4
import numpy as np
import yaml

import average as avg

HERE = os.path.dirname(os.path.abspath(__file__))
COLLOCATE = os.path.join(HERE, 'collocate')
# default AERONET time-based database: environment variable AERONET_TIMEBASED, else the chip location
AERONET_DIR = os.environ.get('AERONET_TIMEBASED', '/umbc/rs/pi_zzbatmos/common/Data/AERONET/AOD20_timebased')
AERONET_GLOB = '{yyyymm}/{year}_{month}_{day}_level*'


# --------------------------------------------------------------------------
# sensor config -> plan
# --------------------------------------------------------------------------
class H4Var:
    """Minimal netCDF4.Variable look-alike for an HDF4 SDS (shape and type only)."""
    TYPES = {20: 'i1', 21: 'u1', 22: 'i2', 23: 'u2', 24: 'i4', 25: 'u4', 5: 'f4', 6: 'f8',
             3: 'u1', 4: 'S1'}

    def __init__(self, f, sds):
        name, rank, dims, typ, _ = sds.info()
        self._f = f
        self.shape = tuple(dims) if rank > 1 else (dims,)
        self.ndim = rank
        self.dimensions = tuple(sds.dim(i).info()[0] for i in range(rank))
        self.dtype = np.dtype(self.TYPES.get(typ, 'S1'))

    def group(self):
        return self._f


class H4File:
    """Minimal netCDF4.Dataset look-alike for a flat HDF4 file (pyhdf)."""
    def __init__(self, path):
        from pyhdf.SD import SD
        self._sd = SD(path)
        self.groups, self.parent = {}, None
        self.variables = {n: H4Var(self, self._sd.select(n)) for n in self._sd.datasets()}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self._sd.end()


def open_granule(path):
    with open(path, 'rb') as f:
        if f.read(4) == b'\x0e\x03\x13\x01':
            return H4File(path)
    return netCDF4.Dataset(path)


CRITERIA_FILE = os.path.join(HERE, 'config', 'criteria.yaml')


def load_criteria(cfg, args):
    """Criteria for a run: the preset (--criteria, else the sensor's `criteria`, else leo) from
    config/criteria.yaml, then --gap / --max-km / --max-deg overrides.
    Returns dict(name, gap, max_km, max_deg)."""
    presets = yaml.safe_load(open(CRITERIA_FILE))
    name = getattr(args, 'criteria', None) or cfg.get('criteria', 'leo')
    if name not in presets:
        raise ValueError(f'criteria preset "{name}" not in {CRITERIA_FILE} ({", ".join(presets)})')
    c = dict(name=name, gap=presets[name]['time_window_minutes'],
             max_km=presets[name].get('max_km') or None, max_deg=None)
    if getattr(args, 'gap', None):
        c['gap'], c['name'] = args.gap, name + '+custom'
    if getattr(args, 'max_km', None) is not None:
        c['max_km'], c['max_deg'], c['name'] = (args.max_km or None), None, c['name'].split('+')[0] + '+custom'
    if getattr(args, 'max_deg', None) is not None:
        c['max_deg'], c['max_km'], c['name'] = (args.max_deg or None), None, c['name'].split('+')[0] + '+custom'
    return c


def load_sensor(name):
    path = name if name.endswith('.yaml') else os.path.join(HERE, 'sensors', name + '.yaml')
    with open(path) as f:
        return yaml.safe_load(f)


def nc_var(ds, path):
    """Return the netCDF4 variable for 'group/sub/var' (plain name = root)."""
    node = ds
    parts = path.strip('/').split('/')
    for g in parts[:-1]:
        if g not in node.groups:
            raise ValueError(f'group "{g}" not found for {path}')
        node = node.groups[g]
    if parts[-1] not in node.variables:
        close = [v for v in node.variables if v.lower() == parts[-1].lower()]
        hint = f' (did you mean {close[0]}?)' if close else ''
        raise ValueError(f'variable "{path}" not found{hint}')
    return node.variables[parts[-1]]


def band_coord(ds, var, pixel_dims):
    """Band dimension name and its coordinate values (None if 2-D or no coordinate)."""
    extra = [d for d in var.dimensions if d not in pixel_dims]
    if not extra:
        return None, None
    dim = extra[0]
    node = var.group()
    while node is not None:                 # coordinate variable in this or a parent group
        if dim in node.variables:
            return dim, np.asarray(node.variables[dim][:]).ravel()
        node = node.parent
    return dim, None


def resolve(ds, spec, pixel_dims, what):
    """Check one variable spec and turn it into (path, band, labels)."""
    var = nc_var(ds, spec['path'])
    if var.dtype.kind not in 'iuf':
        raise ValueError(f'{what}: {spec["path"]} is not numeric ({var.dtype})')
    if var.ndim not in (2, 3) or not all(d in var.dimensions for d in pixel_dims):
        raise ValueError(f'{what}: {spec["path"]} has dims {var.dimensions}, '
                         f'expected {pixel_dims} plus at most one band dimension')
    dim, coord = band_coord(ds, var, pixel_dims)
    band, labels = None, None
    if 'band' in spec:
        band = int(spec['band'])
    elif 'wavelength' in spec:
        if coord is None:
            raise ValueError(f'{what}: no coordinate variable "{dim}" to look up wavelength')
        idx = int(np.argmin(np.abs(coord - spec['wavelength'])))
        if abs(coord[idx] - spec['wavelength']) > 1.0:
            raise ValueError(f'{what}: {spec["wavelength"]} nm not in {dim} = {coord.tolist()}')
        band = idx
    elif 'labels' in spec or 'columns' in spec:
        labels = [str(l) for l in spec.get('columns', spec.get('labels'))]
        if dim is None or len(labels) != var.shape[var.dimensions.index(dim)]:
            raise ValueError(f'{what}: {len(labels)} labels but {spec["path"]} has dims {var.dimensions} '
                             f'{var.shape}')
    elif dim is not None:
        if coord is not None and len(coord) == var.shape[var.dimensions.index(dim)]:
            labels = [f'{c:g}' for c in coord]
    if ('labels' in spec or 'columns' in spec) and band is not None:
        raise ValueError(f'{what}: give labels/columns or band/wavelength, not both')
    if 'labels' in spec and 'columns' in spec:
        raise ValueError(f'{what}: give labels or columns, not both')
    if band is not None and dim is None:
        raise ValueError(f'{what}: band given but {spec["path"]} is 2-D')
    return spec['path'], band, labels


def flatten(specs):
    """A vars list may nest lists (YAML aliases such as [*common, *land_only])."""
    for x in specs:
        yield from (flatten(x) if isinstance(x, list) else [x])


def build_plan(cfg, surface, sample):
    """Validate the sensor config against a granule and return the plan text."""
    s = cfg['surfaces'][surface]
    lines = [f'# sensor {cfg["sensor"]}, surface {surface}, checked against {os.path.basename(sample)}']
    with open_granule(sample) as ds:
        lat = nc_var(ds, cfg['lat'])
        if lat.ndim != 2:
            raise ValueError(f'latitude {cfg["lat"]} must be 2-D, has dims {lat.dimensions}')
        pixel_dims = lat.dimensions
        nc_var(ds, cfg['lon'])
        lines += [f'LAT {cfg["lat"]}', f'LON {cfg["lon"]}']

        path, band, _ = resolve(ds, s['ref'], pixel_dims, 'ref')
        lines.append(f'REF {path}' + (f' band={band}' if band is not None else ''))
        lines.append(f'VALID_MIN {s.get("valid_min", -3)}')
        lines.append(f'MAX_DEG {cfg.get("max_deg", 0.30)}')
        if s.get('surface'):
            path, _, _ = resolve(ds, s['surface'], pixel_dims, 'surface')
            lines.append(f'SURFACE {path} {s["surface"]["value"]}')
        count = s.get('count', 'none')
        if isinstance(count, dict):                     # {pixel: <path>}
            path, _, _ = resolve(ds, {'path': count['pixel']}, pixel_dims, 'count')
            lines.append(f'COUNT pixel {path}')
        else:
            lines.append(f'COUNT {count}')

        names = set()
        for spec in flatten(s['vars']):
            path, band, labels = resolve(ds, spec, pixel_dims, spec['name'])
            if spec['name'] in names:
                raise ValueError(f'duplicate output name {spec["name"]}')
            names.add(spec['name'])
            line = f'VAR {path} {spec["name"]}'
            if band is not None:
                line += f' band={band}'
            if spec.get('raw'):
                line += ' raw'
            if labels and band is None:
                line += (' names=' if 'columns' in spec else ' labels=') + ','.join(labels)
            lines.append(line)
    return '\n'.join(lines) + '\n'


def write_plan(cfg, surface, sample, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    plan = os.path.join(out_dir, f'{cfg["sensor"]}_{surface}.plan')
    with open(plan, 'w') as f:
        f.write(build_plan(cfg, surface, sample))
    header = os.path.join(out_dir, f'{cfg["sensor"]}_{surface}.header')
    with open(header, 'w') as f:
        subprocess.run([COLLOCATE, '--header', plan, sample], stdout=f, check=True)
    return plan, header


# --------------------------------------------------------------------------
# running
# --------------------------------------------------------------------------
def granule_time(cfg, path):
    m = re.search(cfg['files']['time_regex'], os.path.basename(path))
    if not m:
        raise ValueError(f'cannot read time from {path} with {cfg["files"]["time_regex"]}')
    return datetime.strptime(m.group(1), cfg['files']['time_format'])


def day_granules(cfg, day):
    pat = cfg['files']['day_glob'].format(year=day.strftime('%Y'), month=day.strftime('%m'),
                                          day=day.strftime('%d'), jday=day.strftime('%j'))
    return sorted(glob.glob(os.path.join(cfg['files']['root'], pat)))


def aeronet_file(aeronet_dir, day):
    pat = AERONET_GLOB.format(yyyymm=day.strftime('%Y%m'), year=day.strftime('%Y'),
                              month=day.strftime('%m'), day=day.strftime('%d'))
    hits = sorted(glob.glob(os.path.join(aeronet_dir, pat)))
    return hits[0] if hits else None


def granule_paths(out, surface, granule, t):
    """per-granule output: <out>/granules/<surface>/<YYYYJJJ>/<granule name>.data / .err"""
    d = os.path.join(out, 'granules', surface, f'{t:%Y%j}')
    stem = os.path.join(d, os.path.basename(granule))
    return d, stem + '.data', stem + '.err'


def collocate_one(plan, granule, afile, t, gap, out, surface, redo):
    """Collocate one granule into its own file.  Returns 'done', 'skip' (already done) or 'fail'.
    Success writes <granule>.data (empty when nothing matched) via a temporary file, so a
    killed job never leaves a partial file; failure writes <granule>.err instead."""
    d, data, err = granule_paths(out, surface, granule, t)
    if not redo and os.path.exists(data):
        return 'skip'
    os.makedirs(d, exist_ok=True)
    frac = t.timetuple().tm_yday + (t.hour + t.minute / 60.0 + t.second / 3600.0) / 24.0
    cmd = [COLLOCATE, plan, granule, afile, str(t.year), f'{frac:.6f}', str(gap)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode not in (0, 1):                      # 1 = no AERONET site / no pixel
        with open(err, 'w') as fe:
            fe.write(f'{" ".join(cmd)}\nexit {r.returncode}\n{r.stderr.strip()}\n')
        if os.path.exists(data):
            os.remove(data)
        return 'fail'
    tmp = data + '.tmp'
    with open(tmp, 'w') as fo:
        fo.write(r.stdout)
    os.replace(tmp, data)
    if os.path.exists(err):
        os.remove(err)
    return 'done'


def find_jobs(cfg, args, d0, d1):
    jobs, no_aeronet = [], []                           # (granule, aeronet file, time)
    day = d0
    while day <= d1:
        granules = day_granules(cfg, day)
        afile = aeronet_file(args.aeronet_dir, day)
        if granules and afile is None:
            no_aeronet.append(f'{day:%Y-%j} ({len(granules)} granules)')
        elif granules:
            jobs += [(g, afile, granule_time(cfg, g)) for g in granules]
        day += timedelta(days=1)
    jobs.sort(key=lambda j: (j[2], j[0]))
    return jobs, no_aeronet


def gather(cfg, surface, jobs, out, tag):
    """Concatenate the per-granule files (time order) into <SENSOR>_<surface>_<tag>.data and
    list missing/failed granules in its .error file.  Returns (big file, rows, n missing)."""
    big = os.path.join(out, f'{cfg["sensor"]}_{surface}_{tag}.data')
    nrow, missing = 0, []
    with open(big, 'w') as fo:
        for g, _, t in jobs:
            _, data, err = granule_paths(out, surface, g, t)
            if os.path.exists(data):
                with open(data) as fi:
                    rows = fi.read()
                fo.write(rows)
                nrow += rows.count('\n')
            else:
                missing.append(open(err).read() if os.path.exists(err) else f'{g}: not run\n')
    with open(big + '.error', 'w') as fe:
        fe.writelines(missing)
    return big, nrow, len(missing)


def write_monthly(cfg, surface, jobs, out):
    """Pixel-level monthly files <out>/monthly/<SENSOR>_<surface>_<YYYYMM>.data: a header line
    (column names, space separated) and every collocated cell of that month in granule time
    order.  Built from ALL per-granule files of the month in <out> (also those of earlier runs),
    so a month filled by several runs is complete; only months touched by these jobs are
    rewritten (temporary file + rename).  Returns [(path, rows)]."""
    names = [l.rstrip('\n').split('\t')[1] for l in
             open(os.path.join(out, f'{cfg["sensor"]}_{surface}.header')) if '\t' in l]
    gdir = os.path.join(out, 'granules', surface)
    mdir = os.path.join(out, 'monthly')
    os.makedirs(mdir, exist_ok=True)
    written = []
    for ym in sorted({t.strftime('%Y%m') for _, _, t in jobs}):
        files = []
        for d in sorted(os.listdir(gdir)) if os.path.isdir(gdir) else []:
            if len(d) == 7 and d.isdigit() and datetime.strptime(d, '%Y%j').strftime('%Y%m') == ym:
                for f in os.listdir(os.path.join(gdir, d)):
                    if f.endswith('.data'):
                        name = f[:-len('.data')]
                        files.append((granule_time(cfg, name), name, os.path.join(gdir, d, f)))
        path = os.path.join(mdir, f'{cfg["sensor"]}_{surface}_{ym}.data')
        nrow = 0
        with open(path + '.tmp', 'w') as fo:
            fo.write(' '.join(names) + '\n')
            for _, _, f in sorted(files):
                with open(f) as fi:
                    rows = fi.read()
                fo.write(rows)
                nrow += rows.count('\n')
        os.replace(path + '.tmp', path)
        written.append((path, nrow))
    return written


def check_plan(plan_text, out, surface, cfg, redo, gap):
    """Per-granule files are only combinable if they were made with the same plan and time window."""
    path = os.path.join(out, f'{cfg["sensor"]}_{surface}.plan')
    gdir = os.path.join(out, 'granules', surface)
    gfile = os.path.join(out, f'{cfg["sensor"]}_{surface}.time_window')
    if os.path.isdir(gdir) and os.path.exists(gfile) and not redo and float(open(gfile).read()) != float(gap):
        raise ValueError(f'{gdir} was collocated with +-{open(gfile).read().strip()} min, this run uses '
                         f'+-{gap} min: use --redo (or a new --out)')
    os.makedirs(out, exist_ok=True)
    with open(gfile, 'w') as f:
        f.write(f'{gap}\n')
    if os.path.exists(path) and os.path.isdir(gdir) and not redo:
        old = [l for l in open(path) if not l.startswith('#')]
        new = [l + '\n' for l in plan_text.splitlines() if not l.startswith('#')]
        if old != new:
            raise ValueError(f'{path} differs from the current sensor config, so existing files in '
                             f'{gdir} have other columns: use --redo (or a new --out)')


def apply_data_options(cfg, args):
    """research runs: another satellite data location / layout (e.g. a test version)"""
    if getattr(args, 'data_root', None):
        cfg['files']['root'] = args.data_root
    if getattr(args, 'day_glob', None):
        cfg['files']['day_glob'] = args.day_glob
    return cfg


def cmd_run(args):
    cfg = apply_data_options(load_sensor(args.sensor), args)
    d0 = datetime.strptime(args.start, '%Y-%j')
    d1 = datetime.strptime(args.end, '%Y-%j')
    crit = load_criteria(cfg, args)
    gap = crit['gap']
    print(f'criteria {crit["name"]}: +-{gap} min, '
          + (f'{crit["max_km"]} km' if crit['max_km'] else f'{crit["max_deg"]} deg' if crit['max_deg'] else 'no distance limit'))
    surfaces = args.surface or list(cfg['surfaces'])
    jobs, no_aeronet = find_jobs(cfg, args, d0, d1)
    for m in no_aeronet:
        print(f'no AERONET file: {m}', file=sys.stderr)
    if not jobs:
        sys.exit('no granules found for this date range')
    print(f'{len(jobs)} granules, {d0:%Y-%j} to {d1:%Y-%j}, surfaces {surfaces}')

    tag = f'{d0:%Y%j}_{d1:%Y%j}'
    for surface in surfaces:
        check_plan(build_plan(cfg, surface, jobs[0][0]), args.out, surface, cfg, args.redo, gap)
        plan, header = write_plan(cfg, surface, jobs[0][0], args.out)
        with ThreadPoolExecutor(args.workers) as pool:
            status = list(pool.map(lambda j: collocate_one(plan, j[0], j[1], j[2], gap, args.out,
                                                           surface, args.redo), jobs))
        big, nrow, nmiss = gather(cfg, surface, jobs, args.out, tag)
        if not args.no_monthly:
            mon = write_monthly(cfg, surface, jobs, args.out)
            print(f'{surface}: monthly pixel files ' + ', '.join(f'{os.path.basename(p)} ({n} rows)' for p, n in mon))
        print(f'{surface}: {status.count("done")} granules run, {status.count("skip")} already done, '
              f'{status.count("fail")} failed -> {big}: {nrow} rows (header {header})')
        if nmiss:
            print(f'{surface}: {nmiss} granules failed or missing, listed in {big}.error; '
                  f'rerun the same command to retry only those')
        if not args.no_average:
            run_average(cfg, surface, big, header, re.sub(r'\.data$', '.avg', big), args)


def cmd_gather(args):
    """Rebuild the big .data (and .avg) from the per-granule files without collocating."""
    cfg = apply_data_options(load_sensor(args.sensor), args)
    d0 = datetime.strptime(args.start, '%Y-%j')
    d1 = datetime.strptime(args.end, '%Y-%j')
    jobs, _ = find_jobs(cfg, args, d0, d1)
    tag = f'{d0:%Y%j}_{d1:%Y%j}'
    for surface in args.surface or list(cfg['surfaces']):
        header = os.path.join(args.out, f'{cfg["sensor"]}_{surface}.header')
        big, nrow, nmiss = gather(cfg, surface, jobs, args.out, tag)
        if not args.no_monthly:
            mon = write_monthly(cfg, surface, jobs, args.out)
            print(f'{surface}: monthly pixel files ' + ', '.join(f'{os.path.basename(p)} ({n} rows)' for p, n in mon))
        print(f'{surface}: {len(jobs) - nmiss} of {len(jobs)} granules -> {big}: {nrow} rows'
              + (f'; {nmiss} failed or missing (see {big}.error)' if nmiss else ''))
        if not args.no_average:
            run_average(cfg, surface, big, header, re.sub(r'\.data$', '.avg', big), args)


def average_settings(cfg, surface, args):
    """Average options: sensor-level `average`, then the surface's `average`, then the criteria
    preset's distance filter, then the CLI."""
    opt = dict(cfg.get('average') or {})
    opt.update(cfg['surfaces'][surface].get('average') or {})
    crit = load_criteria(cfg, args)
    opt['max_km'], opt['max_deg'] = crit['max_km'], crit['max_deg']
    if os.environ.get('AERONET_SITE_LIST'):            # this server's site id list
        opt['site_names'] = os.environ['AERONET_SITE_LIST']
    split = lambda x: [int(c) for c in x.split(',') if c != '']
    if getattr(args, 'qa', None) is not None:
        opt['qa_codes'] = split(args.qa) or None
    if getattr(args, 'ls', None) is not None:
        opt['ls_codes'] = split(args.ls) or None
    if opt.get('max_km') and opt.get('max_deg'):
        raise ValueError('average: give max_km or max_deg, not both')
    return {k: opt.get(k) for k in ('qa_codes', 'ls_codes', 'max_km', 'max_deg', 'site_names', 'layout')} | \
        {'circular': opt.get('circular') or (), 'mode': opt.get('mode') or ()}


def run_average(cfg, surface, data, header, out, args):
    opt = average_settings(cfg, surface, args)
    ngrp, nrow = avg.average(data, header, out, **opt)
    shown = {k: v for k, v in opt.items() if v and k in ('qa_codes', 'ls_codes', 'max_km', 'max_deg')}
    print(f'{surface}: {nrow} rows -> {ngrp} site/granule averages -> {out}  {shown}')
    if opt.get('layout'):
        print(open(out + '.layout.txt').read().rstrip())


def cmd_average(args):
    cfg = load_sensor(args.sensor)
    header = args.header or re.sub(r'_\d{7}_\d{7}\.data$', '.header', args.data)
    run_average(cfg, args.surface, args.data, header,
                args.out or re.sub(r'\.data$', '', args.data) + '.avg', args)


def cmd_plan(args):
    cfg = load_sensor(args.sensor)
    for surface in args.surface or list(cfg['surfaces']):
        plan, header = write_plan(cfg, surface, args.sample, args.out)
        print(open(plan).read())
        print(f'plan   -> {plan}\nheader -> {header}\n')


def add_average_options(p):
    p.add_argument('--criteria', help='criteria preset in config/criteria.yaml (default: the sensor\'s, '
                                      'else leo): time window and distance filter')
    g = p.add_argument_group('average filters (override the sensor YAML / criteria preset)')
    g.add_argument('--qa', help='L_O_QA values to keep, e.g. 0,1,2 ("" = no QA filter)')
    g.add_argument('--ls', help='L_S_FLAG values to keep ("" = no filter)')
    g.add_argument('--max-km', type=float, help='max cell-site distance in km (0 = none)')
    g.add_argument('--max-deg', type=float, help='max |dlat|,|dlon| in degrees (0 = none)')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)

    p = sub.add_parser('plan', help='check a sensor config against a granule and write plan/header')
    p.add_argument('--sensor', required=True, help='name in sensors/ or path to a .yaml')
    p.add_argument('--sample', required=True, help='one granule of this sensor')
    p.add_argument('--surface', nargs='*', help='default: all surfaces in the config')
    p.add_argument('--out', default='plans')
    p.set_defaults(func=cmd_plan)

    r = sub.add_parser('run', help='collocate a date range')
    r.add_argument('--sensor', required=True)
    r.add_argument('--start', required=True, help='YYYY-JJJ')
    r.add_argument('--end', required=True, help='YYYY-JJJ (inclusive)')
    r.add_argument('--aeronet-dir', default=AERONET_DIR,
                   help='directory with YYYYMM/YYYY_MM_DD_level* combined AOD+SDA time-based files '
                        f'(default {AERONET_DIR})')
    r.add_argument('--out', required=True)
    r.add_argument('--surface', nargs='*', help='default: all surfaces in the config')
    r.add_argument('--gap', type=int, help='time window in minutes (overrides the criteria preset)')
    r.add_argument('--workers', type=int, default=4)
    r.add_argument('--no-average', action='store_true', help='skip the per-site average step')
    r.add_argument('--redo', action='store_true', help='recollocate granules that already have output')
    r.add_argument('--no-monthly', action='store_true', help='do not write the monthly pixel-level files')
    r.add_argument('--data-root', help='satellite data root (default: the sensor YAML), e.g. a test version')
    r.add_argument('--day-glob', help='file pattern for one day under the data root (default: the sensor YAML)')
    add_average_options(r)
    r.set_defaults(func=cmd_run)

    g = sub.add_parser('gather', help='combine existing per-granule files into the big .data (+ .avg)')
    for k in ('--sensor', '--start', '--end', '--out'):
        g.add_argument(k, required=True)
    g.add_argument('--aeronet-dir', default=AERONET_DIR)
    g.add_argument('--surface', nargs='*')
    g.add_argument('--no-average', action='store_true')
    g.add_argument('--no-monthly', action='store_true')
    g.add_argument('--data-root')
    g.add_argument('--day-glob')
    add_average_options(g)
    g.set_defaults(func=cmd_gather)

    a = sub.add_parser('average', help='average an existing .data file per site and granule')
    a.add_argument('--sensor', required=True)
    a.add_argument('--surface', required=True, help='surface whose YAML average settings apply')
    a.add_argument('--data', required=True)
    a.add_argument('--header', help='default: <sensor>_<surface>.header next to the data file')
    a.add_argument('--out', help='default: <data without .data>.avg')
    add_average_options(a)
    a.set_defaults(func=cmd_average)

    args = ap.parse_args()
    try:
        args.func(args)
    except (ValueError, KeyError) as e:
        sys.exit(f'error: {e}')


if __name__ == '__main__':
    main()
