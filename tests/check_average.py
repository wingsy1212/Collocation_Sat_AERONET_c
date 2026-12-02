#!/usr/bin/env python3
"""Check the average step two ways.

1. Against average_databasev6.pl, run with the same filters on the same .data file.
   average.py is run with plain means (no circular/mode columns) for this; every column must
   agree, except columns where a group mixes fill and valid values (the Perl script restarts
   its running mean after a fill, see average.py).  Those are counted and listed.
2. The .avg written by the run (with circular/mode columns) is recomputed here from the
   .data rows with numpy.

  python tests/check_average.py <sensor> <surface> <data> <header> <avg>
"""
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import average as avg                                      # noqa: E402
import run_collocation as rc                               # noqa: E402

PERL = os.environ.get('AVERAGE_PERL', os.path.join(HERE, '..', 'average_process', 'average_databasev6.pl'))
sensor, surface, data, header, avg_file = sys.argv[1:6]
cfg = rc.load_sensor(sensor)
opt = rc.average_settings(cfg, surface, None)
names = avg.read_header(header)
col = {n: i for i, n in enumerate(names)}
F = -9999.0
problems = []

# ---- rows of each group that pass the filters (independent of average.py) ----
# old fill strings count as fill, as in average.py and the Perl script
rows = [[F if x in avg.OLD_FILLS else float(x) for x in l.split()] for l in open(data) if l.strip()]


def keep(r):
    if opt['ls_codes'] and int(round(r[col['L_S_FLAG']])) not in opt['ls_codes']:
        return False
    if opt['qa_codes'] and int(round(r[col['L_O_QA']])) not in opt['qa_codes']:
        return False
    if opt['max_km']:
        la1, lo1, la2, lo2 = map(math.radians, (r[col['AERO-LAT']], r[col['AERO-LON']],
                                                r[col['MOD-LAT']], r[col['MOD-LON']]))
        d = 6373.0 * math.acos(min(1, math.cos(la1) * math.cos(la2) * math.cos(lo1 - lo2)
                                   + math.sin(la1) * math.sin(la2)))
        return d <= opt['max_km']
    return True


# one group per site and granule (average.py); the Perl script keys on site, AERONET jday and
# AOD870 only, so consecutive granules sharing the same AERONET window average are merged there
groups = {}
for r in rows:
    groups.setdefault((r[col['site_id']], r[col['jday']], r[col['mtime']]), []).append(r)
kept = {k: np.array([r for r in g if keep(r)]) for k, g in groups.items()}
kept = {k: a for k, a in kept.items() if len(a)}

# ---- 1. Perl comparison ----
with tempfile.TemporaryDirectory() as tmp:
    perl_out, py_out = os.path.join(tmp, 'perl.avg'), os.path.join(tmp, 'py.avg')
    cmd = ['perl', PERL, '--input_file', data, f'--{surface}_file', header,
           '--output_file', perl_out, '--output_error', os.path.join(tmp, 'perl.err'),
           '--site_id_file', opt['site_names']]
    if opt['qa_codes']:
        cmd += ['--QA_codes', ','.join(map(str, opt['qa_codes']))]
    if opt['ls_codes']:
        cmd += ['--LS_codes', ','.join(map(str, opt['ls_codes']))]
    if opt['max_km']:
        cmd += ['--latlon_km_diff', str(opt['max_km'] * 1000)]       # metres in the Perl script
    subprocess.run(cmd, check=True, capture_output=True)
    plain = dict(opt, circular=(), mode=(), layout=None)
    avg.average(data, header, py_out, **plain)
    perl = {(float(l.split()[col['site_id']]), float(l.split()[col['jday']])): l.split()
            for l in open(perl_out) if l.strip()}
    py = {}
    for l in open(py_out):
        if l.strip():
            f = l.split()
            py.setdefault((float(f[col['site_id']]), float(f[col['jday']])), []).append(f)

nmt = {}
for k in groups:                                         # granules per Perl key, from the input rows
    nmt[k[:2]] = nmt.get(k[:2], 0) + 1
merged = {k for k, n in nmt.items() if n > 1}            # granules merged by the Perl key
py = {k: v[0] for k, v in py.items() if k not in merged}
kept_pk = {}
for k, a in kept.items():
    kept_pk.setdefault(k[:2], []).append(a)
kept_pk = {k: v[0] for k, v in kept_pk.items() if len(v) == 1}
perl = {k: v for k, v in perl.items() if k not in merged}
if set(perl) != set(py):
    problems.append(f'perl groups != python groups: {len(set(perl) ^ set(py))} differ')
ncmp, fill_mixed = 0, []
for k in set(perl) & set(py):
    p, q = perl[k], py[k]
    if len(q) == len(p) + 1 and q[len(names)] == 'unknown':
        q = q[:len(names)] + q[len(names) + 1:]       # Perl prints nothing for an unknown site
    if len(p) != len(q):
        problems.append(f'{k}: perl {len(p)} fields, python {len(q)}')
        continue
    for j in range(len(names)):
        a = kept_pk[k][:, j]
        mixed = (a == F).any() and (a != F).any()
        pv, qv = float(p[j]), float(q[j])
        if mixed:
            if abs(pv - qv) > 1e-5 * max(1, abs(qv)):
                fill_mixed.append(names[j])
            continue
        ncmp += 1
        if abs(pv - qv) > 2e-6 * max(1, abs(qv)):
            problems.append(f'{k} {names[j]}: perl {pv} python {qv}')
    if p[len(names):] != q[len(names):]:                            # site name + 3 counts
        problems.append(f'{k}: tail perl {p[len(names):]} python {q[len(names):]}')
print(f'perl vs python: {len(py)} groups ({len(merged)} Perl groups merge 2+ granules, skipped), '
      f'{ncmp} values compared, '
      f'{len(fill_mixed)} differ only where a group mixes fill and valid values '
      f'({", ".join(sorted(set(fill_mixed))) or "none"})')

# ---- 2. recompute the .avg written by the run ----
layout_file = avg_file
if opt.get('layout'):                    # .avg is in the old layout; the full output is .avgfull
    avg_file = avg_file + 'full'
circ, mode = set(opt['circular']), set(opt['mode'])
out = {(float(l.split()[col['site_id']]), float(l.split()[col['jday']]), float(l.split()[col['mtime']])): l.split()
       for l in open(avg_file) if l.strip()}
if set(out) != set(kept):
    problems.append(f'.avg groups {sorted(out)} != expected {sorted(kept)}')
for k, a in kept.items():
    if k not in out:
        continue
    for j, n in enumerate(names):
        v = a[:, j][a[:, j] != F]
        if v.size == 0:
            e = F
        elif n in circ:
            e = math.degrees(math.atan2(np.sin(np.radians(v)).mean(), np.cos(np.radians(v)).mean())) % 360
            if (v < 0).any() and e > 180:
                e -= 360
        elif n in mode:
            vals, cnt = np.unique(v, return_counts=True)
            e = vals[cnt == cnt.max()].min()
        else:
            e = v.mean()
        if abs(float(out[k][j]) - e) > 2e-6 * max(1, abs(e)):
            problems.append(f'{k} {n}: .avg {out[k][j]} expected {e}')
    if int(out[k][-3]) != len(a):
        problems.append(f'{k}: n_used {out[k][-3]} expected {len(a)}')
# ---- 3. old-layout file: every column is the mapped column of the full output, or fill ----
if opt.get('layout'):
    lnames = avg.read_header(opt['layout'])
    full_names = avg.read_header(avg_file + '.header')
    lmap = avg.layout_map(lnames, full_names)
    full_rows = [l.split() for l in open(avg_file) if l.strip()]
    lay_rows = [l.split() for l in open(layout_file) if l.strip()]
    if len(full_rows) != len(lay_rows):
        problems.append(f'layout rows {len(lay_rows)} != full rows {len(full_rows)}')
    for fr, lr in zip(full_rows, lay_rows):
        if len(lr) != len(lnames):
            problems.append(f'layout row has {len(lr)} fields, header {len(lnames)}')
            break
        for j, (n, m) in enumerate(zip(lnames, lmap)):
            want = fr[m] if m is not None else '-9999.000000'
            if lr[j] != want:
                problems.append(f'layout column {j} {n}: {lr[j]} expected {want}')
                break
    print(f'layout {os.path.basename(opt["layout"])}: {len(lnames)} columns, '
          f'{sum(m is None for m in lmap)} filled with -9999')
print(f'.avg recomputed: {len(out)} groups, {len(problems)} problems')
for p in problems[:20]:
    print('  ', p)
sys.exit(1 if problems else 0)
