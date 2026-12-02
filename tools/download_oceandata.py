#!/usr/bin/env python3
"""Download OB.DAAC files through the direct data access pages (no Earthdata login needed).

    https://oceandata.sci.gsfc.nasa.gov/directdataaccess/<level>/<mission>/<YYYY>/<DD-Mon-YYYY>/

For each day in the range, the day page is read, file names matching --pattern are picked, and
each file goes to <out>/YYYY/MM/DD/<name> (the layout the PACE sensor YAMLs use).  Files that are
already there are skipped; each download is written to <name>.part and renamed when complete.

Example (operational PACE OCI UAA V3.1, one month, the baseline for research comparisons):
    python tools/download_oceandata.py --start 2025-06-01 --end 2025-06-30 \
        --out /mnt/mfs/yshi1/PACE_OCI_L2_AER_UAA_V3.1
"""
import argparse
import os
import re
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta

BASE = 'https://oceandata.sci.gsfc.nasa.gov'


def fetch(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:                                  # network hiccup: retry with backoff
            if i == tries - 1:
                raise
            print(f'  retry {url}: {e}', file=sys.stderr)
            time.sleep(10 * (i + 1))


def day_files(level, mission, day, pattern):
    url = f'{BASE}/directdataaccess/{level}/{mission}/{day:%Y}/{day:%d-%b-%Y}/'
    try:
        html = fetch(url).decode('utf-8', 'replace')
    except urllib.error.HTTPError as e:
        if e.code == 404:                                       # no data that day
            return []
        raise
    names = set(re.findall(r'/getfile/([^"\'<>\s]+)', html))
    return sorted(n for n in names if re.fullmatch(pattern, n))


def download(name, dest):
    final = os.path.join(dest, name)
    if os.path.exists(final):
        return 'skip'
    part = final + '.part'
    data = fetch(f'{BASE}/getfile/{name}')
    if not data.startswith(b'\x89HDF') and not data.startswith(b'CDF'):
        raise RuntimeError(f'{name}: not a netCDF/HDF5 file ({data[:60]!r})')
    with open(part, 'wb') as f:
        f.write(data)
    os.replace(part, final)
    return 'new'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--start', required=True, help='YYYY-MM-DD')
    p.add_argument('--end', required=True, help='YYYY-MM-DD (inclusive)')
    p.add_argument('--out', required=True, help='root folder; files go to <out>/YYYY/MM/DD/')
    p.add_argument('--level', default='Level-2')
    p.add_argument('--mission', default='PACE-OCI')
    p.add_argument('--pattern', default=r'PACE_OCI\.\d{8}T\d{6}\.L2\.AER_UAA\.V3_1\.nc',
                   help='regex for the file name (default: operational AER_UAA V3.1)')
    p.add_argument('--workers', type=int, default=4, help='parallel downloads (be polite: <= 8)')
    a = p.parse_args()

    d0, d1 = (datetime.strptime(x, '%Y-%m-%d').date() for x in (a.start, a.end))
    day = d0
    total = {'new': 0, 'skip': 0, 'fail': 0}
    while day <= d1:
        names = day_files(a.level, a.mission, day, a.pattern)
        dest = os.path.join(a.out, f'{day:%Y}', f'{day:%m}', f'{day:%d}')
        os.makedirs(dest, exist_ok=True)
        n = {'new': 0, 'skip': 0, 'fail': 0}
        with ThreadPoolExecutor(a.workers) as ex:
            futs = {ex.submit(download, nm, dest): nm for nm in names}
            for f, nm in futs.items():
                try:
                    n[f.result()] += 1
                except Exception as e:
                    n['fail'] += 1
                    print(f'  FAILED {nm}: {e}', file=sys.stderr)
        print(f'{day}  {len(names)} files listed: {n["new"]} new, {n["skip"]} already there, {n["fail"]} failed',
              flush=True)
        for k in total:
            total[k] += n[k]
        day += timedelta(days=1)
    print(f'total: {total}')
    return 1 if total['fail'] else 0


if __name__ == '__main__':
    sys.exit(main())
