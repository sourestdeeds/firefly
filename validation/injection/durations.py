"""How right the duration measured from the data (ADR 0071) is on the injections of ADR 0050, as it was in the runs themselves.    python -I durations.py <arm folder>..."""
import glob, json, math, os, sys, zipfile
import pandas as pd


def whole(P, k, a, b):
    '''First to fourth contact in minutes.'''
    inc = math.acos(b / a)
    return P * 1440 / math.pi * math.asin(math.sqrt((1 + k) ** 2 - b ** 2) / (a * math.sin(inc)))


rows = []
for arm in sys.argv[1:]:
    for f in sorted(glob.glob(os.path.join(os.path.expanduser(arm), '[0-9]*'))):
        t = json.load(open(f + '/truth.json'))
        with zipfile.ZipFile(glob.glob(f + '/firefly/folded/*.zip')[0]) as z:
            read = lambda end: next((json.loads(z.read(n)) for n in z.namelist() if n.endswith(end)), None)
            pre, v = read('preflight.json'), read('verdict.json')
        m = (pre[0] if isinstance(pre, list) and pre else pre) or {}
        rows.append(dict(fit=v['facts'].get('duration', [None])[0] if v['facts'].get('duration') else None, arm=os.path.basename(arm.rstrip('/')), number=t['number'], star=t['star'], b=t['b'], true=whole(t['P'], t['k'], t['a'], t['b']), found=m.get('duration'), error=m.get('duration_error'), snr=m.get('snr'),
                         grade=v['grade'], flagged=any('transit lasts' in r for r in v['reasons'])))
d = pd.DataFrame(rows)
if __name__ == '__main__':
    d['off'] = d.found / d.true - 1
    d['z'] = (d.found - d.true) / d.error
    d['right'] = (d.off.abs() < .03) | (d.z.abs() < 3)
    d['fit_off'] = d.fit / d.true - 1            # of the fitted geometry
    one = d[d.arm == d.arm.iloc[0]]
    q = d[d.flagged]
    print('fits questioned for the duration, both arms:', len(q), '; the fitted geometry has the true duration within 5% in', int((q.fit_off.abs() < .05).sum()), ', of them with S/N under 20', int(((q.fit_off.abs() < .05) & (q.snr < 20)).sum()))
    print(one.groupby('star').agg(n=('off', 'size'), measured=('off', 'count'), off=('off', 'median'), right=('right', 'sum'), snr=('snr', 'median'), flagged=('flagged', 'sum')).round(3).to_string())
    clear = one[(one.snr >= 20) & (one.b < .8)]
    low = one[one.snr < 20]
    print(f'S/N under 20: {len(low)}, right within 3% or 3 errors {low.right.mean():.1%}; questioned for the duration {int(low.flagged.sum())}, of them with a right duration {int((low.flagged & low.right).sum())}')
    print(f'S/N of 20 or more and b under 0.8: {len(clear)}, right within 3% or 3 errors {clear.right.mean():.1%}')
    print(one[~one.right & one.found.notna()][['number', 'star', 'b', 'true', 'found', 'error', 'snr', 'flagged']].round(2).to_string())
