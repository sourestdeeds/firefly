"""
ADR 0079, the trial: what the check of the radii has named in finished runs, with their verdict.    python -I monitor.py <folder>...
Reads every zip and run folder under the folders, and counts what the ADR asks for: fits of two filters or more, their planets, and the filters named. A fit that is there as a folder and as a zip counts once.
"""
import json
import sys
import zipfile
from pathlib import Path


def runs(folder):
    '''(where, planet, atmosphere.json, verdict.json or {}) of each run under `folder` that has the first.'''
    for path in sorted(Path(folder).expanduser().rglob('atmosphere.json')):
        verdict = path.with_name('verdict.json')
        yield str(path.parent), path.parent.name, json.loads(path.read_text()), json.loads(verdict.read_text()) if verdict.exists() else {}
    for path in sorted(Path(folder).expanduser().rglob('*.zip')):
        try:
            with zipfile.ZipFile(path) as z:
                for name in (n for n in z.namelist() if n.endswith('atmosphere.json')):
                    verdict = name.replace('atmosphere.json', 'verdict.json')
                    yield str(path), name.split('/')[0], json.loads(z.read(name)), json.loads(z.read(verdict)) if verdict in z.namelist() else {}
        except zipfile.BadZipFile:
            continue


def main(folders):
    seen, planets, named = set(), set(), 0
    for folder in folders:
        for where, planet, found, verdict in runs(folder):
            key = json.dumps(found, sort_keys=True)
            if key in seen:
                continue
            seen.add(key)
            planets.add(planet)
            named += len(found['named'])
            most = max(found['filters'], key=lambda c: abs(c['heights']))
            print(f"{planet}: {len(found['filters']) + 1} filters, furthest {most['filter']} {most['heights']:+.1f} H ({most['errors']:+.1f} sigma, {most['share']:+.1%}); "
                  f"named: {', '.join(found['named']) or 'none'}; verdict: {verdict.get('grade', 'none')}\n    {where}")
    print(f'{len(seen)} fits of 30, {len(planets)} planets of 5, {named} filters named')


if __name__ == '__main__':
    main(sys.argv[1:])
