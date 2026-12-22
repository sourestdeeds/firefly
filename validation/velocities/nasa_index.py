"""
Makes firefly/data/Search/nasa_velocities.csv: which star, paper and instrument each velocity file of the NASA Exoplanet Archive belongs to (ADR 0067). No velocities are in it.

    python -I nasa_index.py <folder>            downloads the 1,071 files of the archive's own bulk list into <folder>, once and slowly (about 15 minutes), and writes the index

The archive lists the files (bulk_data_download/wget_RADIAL.bat) without the stars' names, which are only in the headers; the names of the hosts are from its table of planets. Run again if the archive adds files.
"""
import csv
import glob
import os
import re
import sys
import time
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
ARCHIVE = 'https://exoplanetarchive.ipac.caltech.edu'


def get(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.read()


def download(folder):
    os.makedirs(folder, exist_ok=True)
    failed = 0
    for path in sorted(set(re.findall(r':80(/\S+?\.tbl)', get(f'{ARCHIVE}/bulk_data_download/wget_RADIAL.bat').decode()))):
        out = os.path.join(folder, os.path.basename(path))
        if os.path.exists(out):
            continue
        try:
            content = get(ARCHIVE + path)
        except OSError as e:
            print(path, e)
            failed += 1
            if failed > 8:
                raise SystemExit('The archive refuses: stopped.')
            continue
        with open(out, 'wb') as f:
            f.write(content)
        time.sleep(0.4)


def main(folder):
    sys.path.insert(0, ROOT)
    from firefly.missions.targets import plain
    from firefly.radial.sources import read_nasa
    download(folder)
    names = csv.DictReader(get(f'{ARCHIVE}/TAP/sync?query=select+distinct+hostname,hd_name,hip_name+from+pscomppars&format=csv').decode().splitlines())
    hosts = {plain(row[key]): row['hostname'] for row in names for key in ('hip_name', 'hd_name', 'hostname') if row[key]}
    rows = []
    for path in sorted(glob.glob(os.path.join(folder, '*.tbl'))):
        with open(path, encoding='utf-8', errors='replace') as f:
            header, table = read_nasa(f.read())
        star, number = header['STAR_ID'], int(os.path.basename(path).split('_')[1])
        host = hosts.get(plain(star)) or hosts.get(f'HIP{number}') or ''
        rows.append([os.path.basename(path), star, host, header.get('INSTRUMENT', ''), header.get('REFERENCE', ''), header.get('TIME_REFERENCE_FRAME', ''), len(table)])
    out = os.path.join(ROOT, 'firefly', 'data', 'Search', 'nasa_velocities.csv')
    with open(out, 'w', newline='', encoding='utf-8') as f:
        csv.writer(f, lineterminator='\n').writerows([['file', 'star', 'host', 'instrument', 'reference', 'frame', 'velocities'], *rows])
    print(f'{len(rows)} files of {len({r[1] for r in rows})} stars, {len({r[2] for r in rows if r[2]})} of them hosts in the archive: {out}, {os.path.getsize(out) // 1000} kB')


if __name__ == '__main__':
    main(sys.argv[1])
