#!/usr/bin/env python3
"""Compare a new per-site average (.avg) with a reference collocation file, site by site.

For each AERONET site: scatter-density plot of satellite AOD vs AERONET AOD for the new
and the reference data, with N, RMSE, slope, % within EE and mean bias.  Records of the two
data sets are also matched one to one (same site, granule time within 1 minute) to show
how much the individual values differ.

  python tools/compare_reference.py --new X.avg --new-header X.avg.header \
      --ref MYD_land.avg --ref-header modis_land_2018.txt --year 2008 \
      --sat Corrected_Optical_Depth_Land_550 --ref-sat Corrected_Optical_Depth_Land2 \
      --aeronet AOD_554nm --out <dir> [--ee-abs 0.05 --ee-rel 0.15] [--min-n 5]

Outputs in <dir>: sites.pdf (overall page + one page per site), site_stats.csv,
matched_records.csv, summary.txt
"""
import argparse
import csv
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt                     # noqa: E402
import numpy as np                                  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from scipy.stats import gaussian_kde                # noqa: E402

FILL = -9999.0


def read_header(path):
    names = {}
    for line in open(path):
        p = line.rstrip('\n').split('\t')
        if len(p) >= 2 and p[0].strip().isdigit():
            names[int(p[0])] = p[1].strip()
    return [names.get(i, f'col{i}') for i in range(max(names) + 1)]


def read_avg(path, names, cols, year=None):
    """Return dict of numpy arrays for the requested column names.  Columns are taken by
    position; the site name (a word) is skipped so later numeric columns stay aligned."""
    idx = {c: names.index(c) for c in cols}
    out = {c: [] for c in cols}
    for line in open(path):
        f = line.split()
        if not f:
            continue
        if year is not None and int(float(f[names.index('year')])) != year:
            continue
        try:
            vals = {c: float(f[i]) for c, i in idx.items()}
        except (ValueError, IndexError):
            continue
        for c in cols:
            out[c].append(vals[c])
    return {c: np.array(v) for c, v in out.items()}


def stats(sat, aer, ee):
    """ee = (abs_up, rel_up, abs_down, rel_down): within EE if -(abs_down + rel_down*aer) <=
    sat - aer <= abs_up + rel_up*aer"""
    n = len(sat)
    if n == 0:
        return dict(N=0, RMSE=np.nan, slope=np.nan, intercept=np.nan, R=np.nan, EE=np.nan, bias=np.nan)
    d = sat - aer
    slope, icpt = (np.polyfit(aer, sat, 1) if n > 2 and np.ptp(aer) > 0 else (np.nan, np.nan))
    return dict(N=n, RMSE=float(np.sqrt(np.mean(d ** 2))), slope=float(slope), intercept=float(icpt),
                R=float(np.corrcoef(aer, sat)[0, 1]) if n > 2 and np.ptp(aer) > 0 and np.ptp(sat) > 0 else np.nan,
                EE=float(100 * np.mean((d <= ee[0] + ee[1] * aer) & (d >= -(ee[2] + ee[3] * aer)))), bias=float(np.mean(d)))


def density_panel(ax, aer, sat, st, title, ee, lim):
    if len(aer) >= 5 and np.ptp(aer) > 0 and np.ptp(sat) > 0:
        try:
            z = gaussian_kde(np.vstack([aer, sat]))(np.vstack([aer, sat]))
            o = np.argsort(z)
            ax.scatter(aer[o], sat[o], c=z[o], s=8, cmap='viridis', edgecolors='none')
        except np.linalg.LinAlgError:
            ax.scatter(aer, sat, s=8, color='tab:blue')
    elif len(aer):
        ax.scatter(aer, sat, s=12, color='tab:blue')
    x = np.array([0, lim])
    ax.plot(x, x, 'k-', lw=0.8)
    ax.plot(x, x + ee[0] + ee[1] * x, 'k--', lw=0.6)
    ax.plot(x, x - ee[2] - ee[3] * x, 'k--', lw=0.6)
    if np.isfinite(st['slope']):
        ax.plot(x, st['intercept'] + st['slope'] * x, 'r-', lw=0.8)
    ax.set_xlim(0, lim)
    ax.set_ylim(min(0, ax.get_ylim()[0]), lim)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel('AERONET AOD', fontsize=8)
    ax.set_ylabel('satellite AOD', fontsize=8)
    ax.tick_params(labelsize=7)
    ax.text(0.03, 0.97, f"N = {st['N']}\nRMSE = {st['RMSE']:.3f}\nslope = {st['slope']:.2f}\n"
            f"% in EE = {st['EE']:.1f}\nbias = {st['bias']:+.3f}",
            transform=ax.transAxes, va='top', fontsize=7.5, family='monospace',
            bbox=dict(boxstyle='round', fc='white', alpha=0.8, lw=0.3))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--new', required=True)
    ap.add_argument('--new-header', required=True)
    ap.add_argument('--ref', required=True)
    ap.add_argument('--ref-header', required=True)
    ap.add_argument('--year', type=int)
    ap.add_argument('--sat', required=True, help='satellite AOD column in the new file')
    ap.add_argument('--ref-sat', required=True, help='satellite AOD column in the reference file')
    ap.add_argument('--aeronet', default='AOD_554nm')
    ap.add_argument('--new-time', default='mtime')
    ap.add_argument('--ref-time', default='MODIS_TIME')
    ap.add_argument('--ee-abs', type=float, default=0.05)
    ap.add_argument('--ee-rel', type=float, default=0.15)
    ap.add_argument('--ee-abs-low', type=float, help='lower envelope if asymmetric (DT ocean: 0.02)')
    ap.add_argument('--ee-rel-low', type=float, help='lower envelope if asymmetric (DT ocean: 0.10)')
    ap.add_argument('--min-n', type=int, default=1, help='plot sites with at least this many pairs')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ee = (a.ee_abs, a.ee_rel, a.ee_abs if a.ee_abs_low is None else a.ee_abs_low,
          a.ee_rel if a.ee_rel_low is None else a.ee_rel_low)
    ee_text = (f'+-({a.ee_abs} + {a.ee_rel} tau)' if ee[:2] == ee[2:] else
               f'+({ee[0]} + {ee[1]} tau) / -({ee[2]} + {ee[3]} tau)')

    nh, rh = read_header(a.new_header), read_header(a.ref_header)
    new = read_avg(a.new, nh, ['year', 'site_id', a.new_time, a.aeronet, a.sat], a.year)
    ref = read_avg(a.ref, rh, ['year', 'site_id', a.ref_time, a.aeronet, a.ref_sat], a.year)
    new = dict(site=new['site_id'].astype(int), t=new[a.new_time], aer=new[a.aeronet], sat=new[a.sat])
    ref = dict(site=ref['site_id'].astype(int), t=ref[a.ref_time], aer=ref[a.aeronet], sat=ref[a.ref_sat])
    names = {}
    for path, hdr in ((a.new, nh), (a.ref, rh)):            # site names
        low = [h.lower() for h in hdr]
        if 'site_name' not in low:
            continue
        ic, isite = low.index('site_name'), hdr.index('site_id')
        for line in open(path):
            f = line.split()
            if len(f) > ic:
                try:
                    names.setdefault(int(float(f[isite])), f[ic])
                except ValueError:
                    pass

    def valid(d):
        return (d['aer'] > 0) & (d['sat'] > FILL)
    vn, vr = valid(new), valid(ref)

    # ---- one-to-one record matching (site, time within 1 minute) ----
    rkey = {}
    for i in np.where(vr)[0]:
        rkey.setdefault((ref['site'][i], round(ref['t'][i] * 1440)), i)
    matched, only_new = [], 0
    used_ref = set()
    for i in np.where(vn)[0]:
        k = None
        for dt in (0, -1, 1):
            kk = (new['site'][i], round(new['t'][i] * 1440) + dt)
            if kk in rkey and rkey[kk] not in used_ref:
                k = rkey[kk]
                break
        if k is None:
            only_new += 1
        else:
            used_ref.add(k)
            matched.append((i, k))
    only_ref = int(vr.sum()) - len(used_ref)
    mi = np.array([m[0] for m in matched], int)
    mk = np.array([m[1] for m in matched], int)
    with open(os.path.join(a.out, 'matched_records.csv'), 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['site_id', 'site_name', 'time', 'aeronet_new', 'aeronet_ref', 'sat_new', 'sat_ref'])
        for i, k in matched:
            w.writerow([new['site'][i], names.get(new['site'][i], ''), f"{new['t'][i]:.5f}",
                        f"{new['aer'][i]:.5f}", f"{ref['aer'][k]:.5f}", f"{new['sat'][i]:.5f}", f"{ref['sat'][k]:.5f}"])

    # ---- per-site statistics ----
    sites = sorted(set(new['site'][vn]) | set(ref['site'][vr]))
    rows = []
    for s in sites:
        n_ = vn & (new['site'] == s)
        r_ = vr & (ref['site'] == s)
        sn = stats(new['sat'][n_], new['aer'][n_], ee)
        sr = stats(ref['sat'][r_], ref['aer'][r_], ee)
        rows.append((s, sn, sr))
    keys = ['N', 'RMSE', 'slope', 'EE', 'bias', 'R']
    with open(os.path.join(a.out, 'site_stats.csv'), 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['site_id', 'site_name'] + [f'{k}_new' for k in keys] + [f'{k}_ref' for k in keys]
                   + [f'{k}_diff' for k in keys])
        for s, sn, sr in rows:
            w.writerow([s, names.get(s, '')] + [f'{sn[k]:.4f}' if k != 'N' else sn[k] for k in keys]
                       + [f'{sr[k]:.4f}' if k != 'N' else sr[k] for k in keys]
                       + [f'{sn[k] - sr[k]:.4f}' if k != 'N' else sn[k] - sr[k] for k in keys])

    alln = stats(new['sat'][vn], new['aer'][vn], ee)
    allr = stats(ref['sat'][vr], ref['aer'][vr], ee)
    lines = [f'new: {a.new}', f'ref: {a.ref} (year {a.year})',
             f'satellite AOD: new {a.sat}, ref {a.ref_sat}; AERONET {a.aeronet}; EE = {ee_text}',
             '', f'{"":10s}' + ''.join(f'{k:>10s}' for k in keys)]
    for lab, st in (('new', alln), ('reference', allr)):
        lines.append(f'{lab:10s}' + ''.join(f'{st[k]:10.0f}' if k == 'N' else f'{st[k]:10.4f}' for k in keys))
    lines += ['', f'sites: {len(sites)} (new {len(set(new["site"][vn]))}, reference {len(set(ref["site"][vr]))})',
              f'records matched one-to-one (site, time within 1 min): {len(matched)}',
              f'only in new: {only_new}, only in reference: {only_ref}']
    if len(matched):
        da = new['aer'][mi] - ref['aer'][mk]
        ds = new['sat'][mi] - ref['sat'][mk]
        lines += [f'matched AERONET AOD new-ref: mean {da.mean():+.4f}, mean |d| {np.abs(da).mean():.4f}, '
                  f'max |d| {np.abs(da).max():.4f}, identical (<1e-4): {100 * np.mean(np.abs(da) < 1e-4):.1f}%',
                  f'matched satellite AOD new-ref: mean {ds.mean():+.4f}, mean |d| {np.abs(ds).mean():.4f}, '
                  f'max |d| {np.abs(ds).max():.4f}, identical (<1e-4): {100 * np.mean(np.abs(ds) < 1e-4):.1f}%']
    open(os.path.join(a.out, 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    # ---- plots ----
    with PdfPages(os.path.join(a.out, 'sites.pdf')) as pdf:
        fig, ax = plt.subplots(2, 2, figsize=(10, 9.5))
        lim = max(1.0, np.percentile(np.r_[new['aer'][vn], ref['aer'][vr]], 99.5) * 1.1)
        density_panel(ax[0, 0], new['aer'][vn], new['sat'][vn], alln, 'All sites - new', ee, lim)
        density_panel(ax[0, 1], ref['aer'][vr], ref['sat'][vr], allr, 'All sites - reference', ee, lim)
        if len(matched):
            for axx, x, y, lab in ((ax[1, 0], ref['aer'][mk], new['aer'][mi], 'AERONET AOD'),
                                   (ax[1, 1], ref['sat'][mk], new['sat'][mi], 'satellite AOD')):
                axx.scatter(x, y, s=4, alpha=0.4)
                m = max(x.max(), y.max())
                axx.plot([0, m], [0, m], 'k-', lw=0.8)
                axx.set_xlabel(f'reference {lab}', fontsize=8)
                axx.set_ylabel(f'new {lab}', fontsize=8)
                axx.set_title(f'matched records ({len(matched)}): {lab}', fontsize=9)
                axx.tick_params(labelsize=7)
        fig.suptitle(f'{a.year} new vs reference collocation', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # overall: per-site statistics, new vs reference (sites with >= 10 pairs in both)
        both = [(sn, sr) for _, sn, sr in rows if sn['N'] >= 10 and sr['N'] >= 10]
        fig, ax = plt.subplots(2, 3, figsize=(13, 8.5))
        for axx, k, lab in zip(ax.ravel(), ['N', 'RMSE', 'slope', 'EE', 'bias', 'R'],
                               ['N pairs', 'RMSE', 'slope', '% within EE', 'mean bias', 'R']):
            x = np.array([sr[k] for sn, sr in both])
            y = np.array([sn[k] for sn, sr in both])
            ok = np.isfinite(x) & np.isfinite(y)
            axx.scatter(x[ok], y[ok], s=10, alpha=0.6)
            if ok.any():
                lo, hi = min(x[ok].min(), y[ok].min()), max(x[ok].max(), y[ok].max())
                axx.plot([lo, hi], [lo, hi], 'k-', lw=0.8)
                d = y[ok] - x[ok]
                axx.text(0.03, 0.97, f'sites {ok.sum()}\nmean diff {d.mean():+.3f}\nmedian |diff| '
                         f'{np.median(np.abs(d)):.3f}\nidentical {100 * np.mean(np.abs(d) < 1e-3):.0f}%',
                         transform=axx.transAxes, va='top', fontsize=7.5, family='monospace',
                         bbox=dict(boxstyle='round', fc='white', alpha=0.8, lw=0.3))
            axx.set_xlabel(f'reference {lab}', fontsize=8)
            axx.set_ylabel(f'new {lab}', fontsize=8)
            axx.set_title(f'per-site {lab}', fontsize=9)
            axx.tick_params(labelsize=7)
        fig.suptitle(f'{a.year} per-site statistics, new vs reference '
                     f'({len(both)} sites with >= 10 pairs in both)', fontsize=11)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        for s, sn, sr in rows:
            if max(sn['N'], sr['N']) < a.min_n:
                continue
            n_ = vn & (new['site'] == s)
            r_ = vr & (ref['site'] == s)
            lim = max(0.5, max(np.r_[new['aer'][n_], ref['aer'][r_], new['sat'][n_], ref['sat'][r_]]) * 1.05)
            fig, ax = plt.subplots(1, 2, figsize=(10, 4.8))
            density_panel(ax[0], new['aer'][n_], new['sat'][n_], sn, 'new', ee, lim)
            density_panel(ax[1], ref['aer'][r_], ref['sat'][r_], sr, 'reference', ee, lim)
            fig.suptitle(f'site {s} {names.get(s, "")}', fontsize=11)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == '__main__':
    main()
