#!/usr/bin/env python3
"""Systematic (permanent) collocation products: keep them up to date after each AERONET update.

  python systematic_update.py --server servers/<server>.yaml [--product NAME ...] [--dry-run]

The server config names the AERONET time-based database and the permanent products (sensor YAML,
criteria preset, satellite data root, first date). Each product lives in
<output_root>/<product>/ and each run, per product:
  1. finds the work:
     - NEW granules: a granule (from the product's first date to --end, default today) with no
       per-granule result yet, or whose last attempt failed;
     - CHANGED days: every granule of a day whose AERONET file changed in an AERONET update not
       yet applied to this product (the changes.csv of each AERONET run). These are recollocated.
  2. collocates them: one file per granule, granules/<surface>/<YYYYJJJ>/<granule>.data, as in
     run_collocation.py.
  3. rebuilds the products touched:
     - monthly/<SENSOR>_<surface>_<YYYYMM>.data   pixel level, header line, every cell of the month
     - yearly/<SENSOR>_<surface>_<YYYY>.avg       per site/granule averages of the year (old column
       layout; plus .avgfull and .avg.std)
  4. records the result in state.json: the AERONET runs applied, the criteria, and the months or
     years still to rebuild (so a run that stops is completed by the next one).
Criteria (time window, distance filter) come from the product's preset in config/criteria.yaml
and are fixed for the life of a product; changing them needs a new product (or --rebuild).
A lock per product prevents two runs at once. Exit status: 0 ok, 1 some granules failed
(they are retried by the next run), 2 error.
"""
import argparse
import csv
import fcntl
import fnmatch
import json
import os
import shutil
import sys
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta

import yaml

import average as avg
import run_collocation as rc


def log(msg, fh=None):
    line = f'{datetime.now():%Y-%m-%d %H:%M:%S}  {msg}'
    print(line, flush=True)
    if fh:
        fh.write(line + '\n')
        fh.flush()


class DirCache:
    """Directory listings read once (a satellite archive can hold 50,000 files per directory)."""
    def __init__(self):
        self.d = {}

    def list(self, path):
        if path not in self.d:
            try:
                self.d[path] = os.listdir(path)
            except FileNotFoundError:
                self.d[path] = []
        return self.d[path]

    def glob(self, pattern):
        """pattern with wildcards in the file name only"""
        dirname, base = os.path.split(pattern)
        return sorted(os.path.join(dirname, f) for f in fnmatch.filter(self.list(dirname), base))


def day_granules(cfg, day, cache):
    pat = cfg['files']['day_glob'].format(year=day.strftime('%Y'), month=day.strftime('%m'),
                                          day=day.strftime('%d'), jday=day.strftime('%j'))
    return cache.glob(os.path.join(cfg['files']['root'], pat))


def aeronet_runs(updates):
    if not os.path.isdir(updates):
        return []
    return sorted(d for d in os.listdir(updates)
                  if d[:8].isdigit() and os.path.exists(os.path.join(updates, d, 'changes.csv')))


def changed_days(updates, runs):
    days = set()
    for r in runs:
        for row in csv.DictReader(open(os.path.join(updates, r, 'changes.csv'))):
            days.add(datetime.strptime(row['date'], '%Y-%m-%d').date())
    return days


def save_state(path, state):
    with open(path + '.tmp', 'w') as f:
        json.dump(state, f, indent=1, sort_keys=True)
    os.replace(path + '.tmp', path)


def yearly_average(cfg, surface, pdir, year, args):
    """Average the monthly pixel files of one year into yearly/<SENSOR>_<surface>_<year>.avg.
    Written under a temporary name and renamed, file by file."""
    mdir, ydir = os.path.join(pdir, 'monthly'), os.path.join(pdir, 'yearly')
    os.makedirs(ydir, exist_ok=True)
    tmpdata = os.path.join(ydir, f'.{cfg["sensor"]}_{surface}_{year}.data.tmp')
    nrow = 0
    with open(tmpdata, 'w') as fo:
        for m in range(1, 13):
            f = os.path.join(mdir, f'{cfg["sensor"]}_{surface}_{year}{m:02d}.data')
            if os.path.exists(f):
                with open(f) as fi:
                    next(fi)                                   # header line
                    for line in fi:
                        fo.write(line)
                        nrow += 1
    final = os.path.join(ydir, f'{cfg["sensor"]}_{surface}_{year}.avg')
    tmp_out = os.path.join(ydir, f'.{cfg["sensor"]}_{surface}_{year}.avg.new')
    opt = rc.average_settings(cfg, surface, args)
    header = os.path.join(pdir, f'{cfg["sensor"]}_{surface}.header')
    ngrp, _ = avg.average(tmpdata, header, tmp_out, **opt)
    os.remove(tmpdata)
    for ext in ('', '.header', '.std', '.std.header', 'full', 'full.header', '.layout.txt'):
        if os.path.exists(tmp_out + ext):
            os.replace(tmp_out + ext, final + ext)
    return final, nrow, ngrp


def update_product(name, prod, server, a):
    cfg = rc.load_sensor(prod['sensor'])
    cfg['files']['root'] = prod['data_root']
    for k in ('day_glob', 'time_regex', 'time_format'):     # server-specific archive layout
        if k in prod:
            cfg['files'][k] = prod[k]
    cfg.setdefault('average', {})['site_names'] = server['aeronet']['site_list']
    presets = yaml.safe_load(open(rc.CRITERIA_FILE))
    crit_name = prod.get('criteria', cfg.get('criteria', 'leo'))
    crit = presets[crit_name]
    args = Namespace(criteria=crit_name, gap=None, max_km=None, max_deg=None, qa=None, ls=None)
    gap = crit['time_window_minutes']
    surfaces = prod.get('surfaces') or list(cfg['surfaces'])
    tb, updates = server['aeronet']['timebased'], server['aeronet']['updates']
    pdir = os.path.join(server['output_root'], name)
    os.makedirs(pdir, exist_ok=True)
    lock = open(os.path.join(pdir, '.lock'), 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print(f'{name}: another update is running, skipped')
        return 2
    logf = open(os.path.join(pdir, 'update.log'), 'a')
    log(f'== {name}: sensor {prod["sensor"]}, criteria {crit_name} (+-{gap} min, {crit.get("max_km")} km), '
        f'surfaces {surfaces}', logf)

    spath = os.path.join(pdir, 'state.json')
    state = json.load(open(spath)) if os.path.exists(spath) else None
    want = dict(criteria=crit_name, time_window_minutes=gap, max_km=crit.get('max_km'),
                sensor=prod['sensor'])
    if state and not a.rebuild and {k: state.get(k) for k in want} != want:
        log(f'{name}: criteria or sensor differ from the product ({ {k: state.get(k) for k in want} } vs '
            f'{want}); make a new product or use --rebuild', logf)
        return 2
    runs = aeronet_runs(updates)
    if state is None or a.rebuild:
        if a.rebuild and os.path.isdir(os.path.join(pdir, 'granules')) and not a.dry_run:
            shutil.rmtree(os.path.join(pdir, 'granules'))
        state = dict(want, applied_aeronet_runs=runs, dirty=[], created=datetime.now().isoformat())
        pending = []                       # a new product is collocated with the current database
        log(f'{name}: new product (first collocation of the whole period)', logf)
    else:
        pending = [r for r in runs if r not in state['applied_aeronet_runs']]
    d0 = datetime.strptime(str(prod['start']), '%Y-%m-%d').date()
    d1 = min(datetime.strptime(str(prod.get('end') or a.end), '%Y-%m-%d').date(),
             datetime.strptime(a.end, '%Y-%m-%d').date())
    cdays = {d for d in changed_days(updates, pending) if d0 <= d <= d1}

    # ---- find the work ----
    cache = DirCache()
    jobs = {s: [] for s in surfaces}       # (granule, aeronet file, time, redo)
    no_aer = 0
    day = d0
    while day <= d1:
        granules = day_granules(cfg, day, cache)
        if granules:
            afile = rc.aeronet_file(tb, day)
            if afile is None:
                no_aer += len(granules)
            else:
                for s in surfaces:
                    done = set(cache.list(os.path.join(pdir, 'granules', s, day.strftime('%Y%j'))))
                    for g in granules:
                        t = rc.granule_time(cfg, g)
                        if day in cdays:
                            jobs[s].append((g, afile, t, True))
                        elif os.path.basename(g) + '.data' not in done:
                            jobs[s].append((g, afile, t, False))
        day += timedelta(days=1)
    nnew = {s: sum(1 for j in jobs[s] if not j[3]) for s in surfaces}
    nchg = {s: sum(1 for j in jobs[s] if j[3]) for s in surfaces}
    log(f'{name}: {d0} to {d1}; AERONET runs not yet applied: {len(pending)} ({len(cdays)} changed days); '
        f'to collocate: ' + ', '.join(f'{s} {nnew[s]} new + {nchg[s]} recollocated' for s in surfaces)
        + (f'; {no_aer} granule(s) on days without an AERONET file' if no_aer else ''), logf)
    if a.dry_run:
        return 0

    # mark the months to rebuild before collocating, so an interrupted run is completed later
    dirty = set(state.get('dirty', []))
    for s in surfaces:
        dirty |= {f'{s}:{j[2]:%Y%m}' for j in jobs[s]}
    state['dirty'] = sorted(dirty)
    save_state(spath, state)

    status = 0
    for s in surfaces:
        sample = jobs[s][0][0] if jobs[s] else None
        if sample is None:
            continue
        rc.check_plan(rc.build_plan(cfg, s, sample), pdir, s, cfg, a.rebuild, gap)
        plan, _ = rc.write_plan(cfg, s, sample, pdir)
        with ThreadPoolExecutor(a.workers) as pool:
            res = list(pool.map(lambda j: rc.collocate_one(plan, j[0], j[1], j[2], gap, pdir, s, j[3]), jobs[s]))
        nfail = res.count('fail')
        status = max(status, 1 if nfail else 0)
        log(f'{name} {s}: {res.count("done")} granules collocated, {nfail} failed (retried next run)', logf)

    # ---- rebuild the products touched (monthly pixel files, yearly averages) ----
    for s in surfaces:
        months = sorted(d.split(':')[1] for d in dirty if d.startswith(s + ':'))
        if not months:
            continue
        if not os.path.exists(os.path.join(pdir, f'{cfg["sensor"]}_{s}.header')):
            continue
        fake = [(None, None, datetime.strptime(m + '01', '%Y%m%d')) for m in months]
        for path, n in rc.write_monthly(cfg, s, fake, pdir):
            log(f'{name} {s}: {os.path.relpath(path, pdir)}  {n} rows', logf)
        for y in sorted({m[:4] for m in months}):
            path, nrow, ngrp = yearly_average(cfg, s, pdir, y, args)
            log(f'{name} {s}: {os.path.relpath(path, pdir)}  {nrow} rows -> {ngrp} site/granule averages', logf)
        state['dirty'] = sorted(d for d in state['dirty'] if not d.startswith(s + ':'))
        save_state(spath, state)

    state['applied_aeronet_runs'] = sorted(set(state['applied_aeronet_runs']) | set(pending))
    state['last_update'] = datetime.now().isoformat()
    save_state(spath, state)
    log(f'{name}: done', logf)
    return status


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--server', required=True, help='server config (servers/<server>.yaml)')
    ap.add_argument('--product', nargs='*', help='only these products (default: all in the config)')
    ap.add_argument('--end', default=date.today().isoformat(), help='last day (default today)')
    ap.add_argument('--workers', type=int, help='parallel granules (default: server config)')
    ap.add_argument('--dry-run', action='store_true', help='only report the work')
    ap.add_argument('--rebuild', action='store_true',
                    help='start the product(s) again from nothing (e.g. after a criteria change)')
    a = ap.parse_args()
    server = yaml.safe_load(open(a.server))
    a.workers = a.workers or server.get('workers', 8)
    names = a.product or list(server['products'])
    status = 0
    for n in names:
        if n not in server['products']:
            print(f'{n}: not a product of {a.server}')
            status = 2
            continue
        try:
            status = max(status, update_product(n, server['products'][n], server, a))
        except Exception as e:                     # one product's failure does not stop the others
            log(f'{n}: ERROR {e}')
            status = 2
    sys.exit(status)


if __name__ == '__main__':
    main()
