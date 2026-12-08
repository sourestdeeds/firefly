"""
Reads what each overnight run saved and applies the criteria that were written before run C (ADR 0014, roadmap):
  converged  =  every pair of folded batches agrees within 3 sigma (batch_consistency.csv, no flag)
                AND the joint a/R* is within 2 sigma of the paper's 12.51 +- 0.07 (combined error)
Reference runs are the first A, B and C (recorded in ADR 0014). One run each cannot separate a real effect from the
unseeded sampler: the repeats are what this is for.
"""
import csv, glob, io, json, math, re, zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOME = HERE.parent
PAPER = dict(a=(12.51, 0.07), inc=(87.82, 0.05))
FIRST = {'A (ecc fixed, data ephemeris off)': HOME / 'rerun_ecc0', 'B (ecc fixed, data ephemeris on)': HOME / 'rerun_ecc0_data',
         'C (ecc free, data ephemeris on)': HOME / 'rerun_default'}
REPEATS = {'A2': 'rerun_A2', 'B2': 'rerun_B2', 'C2': 'rerun_C2'}


def read_zip(folder):
    zs = sorted(glob.glob(str(folder / 'firefly' / '**' / '*.zip'), recursive=True))
    if not zs:
        return None
    z = zipfile.ZipFile(zs[-1])
    out = {'zip': Path(zs[-1]).name}
    for n in z.namelist():
        base = n.split('/')[-1]
        if base == 'Complete_results.csv':
            out['results'] = {r['Parameter']: r for r in csv.DictReader(io.StringIO(z.read(n).decode()))}
        elif base == 'batch_consistency.csv':
            out['batches'] = list(csv.DictReader(io.StringIO(z.read(n).decode())))
        elif base == 'fold_alignment.csv':
            out['alignment'] = list(csv.DictReader(io.StringIO(z.read(n).decode())))
    return out


def judge(run):
    if not run or 'results' not in run:
        return None
    r = run['results']
    f = lambda k, c: float(r[k][c])
    a, ae, inc, ie, ecc = f('a/r*', 'Best'), f('a/r*', 'Error'), f('inc', 'Best'), f('inc', 'Error'), f('ecc', 'Best')
    da = abs(a - PAPER['a'][0]) / math.hypot(ae, PAPER['a'][1])
    di = abs(inc - PAPER['inc'][0]) / math.hypot(ie, PAPER['inc'][1])
    flagged = [b for b in run.get('batches', []) if b['flagged'] == 'True']
    batches_agree = bool(run.get('batches')) and not flagged
    # a fit with a single batch has no batch table: then only the geometry can be judged
    if not run.get('batches'):
        batches_agree = None
    return dict(a=a, a_err=ae, inc=inc, inc_err=ie, ecc=ecc, a_sigma=da, inc_sigma=di, flagged=flagged,
                batches_agree=batches_agree, converged=(batches_agree is not False) and da < 2)


def line(name, run):
    j = judge(run)
    if j is None:
        return f'| {name} | no result saved | | | | | |'
    gaps = '; '.join(f"{b['parameter']} {float(b['value_a']):.4g} vs {float(b['value_b']):.4g} ({float(b['gap_sigma']):.1f} sigma)"
                     for b in j['flagged']) or ('none' if j['batches_agree'] else 'no batch table')
    return (f"| {name} | {j['a']:.2f} +- {j['a_err']:.2f} ({j['a_sigma']:.1f} sigma from the paper) | {j['inc']:.2f} ({j['inc_sigma']:.1f}) | "
            f"{j['ecc']:.3f} | {gaps} | {'YES' if j['converged'] else 'NO'} |")


def main():
    status = json.loads((HERE / 'status.json').read_text())
    out = ['# Overnight results', '', f"Code: {status['_meta'].get('night_worktree')}, started {status['_meta'].get('started')}.", '',
           '| run | a/R* | inclination | ecc | folded batches that disagree (3 sigma) | converged |', '|---|---|---|---|---|---|']
    for name, folder in FIRST.items():
        out.append(line(f'first {name}', read_zip(folder)))
    for tag, job in REPEATS.items():
        st = status.get(job, {})
        if st.get('state') in (None,) or str(st.get('state', '')).startswith('skipped'):
            out.append(f'| repeat {tag} | {st.get("state", "not run")} | | | | |')
        else:
            run = read_zip(HERE / job)
            out.append(line(f'repeat {tag} ({st.get("state")}, {st.get("minutes", "?")} min)', run))
    out += ['', 'Criteria written before run C: converged means every pair of folded batches agrees within 3 sigma AND the joint a/R* is',
            "within 2 sigma of the paper's 12.51 +- 0.07 (error combined with the fit's). One run each cannot separate a real effect from",
            'the unseeded sampler; the repeats are the evidence. Shifts of the filters against the folded ephemeris (fold_alignment.csv):', '']
    for tag, job in REPEATS.items():
        run = read_zip(HERE / job)
        if run and run.get('alignment'):
            big = [f"{r['label']} {float(r['shift_s']):+.0f} s ({float(r['shift_sigma']):+.1f} sigma)" for r in run['alignment']
                   if abs(float(r['shift_sigma'])) > 3]
            out.append(f'- {tag}: ' + ('; '.join(big) if big else 'no filter more than 3 sigma from the folded ephemeris'))
    for job in ('e2e_wasp39_pinned', 'generate_tess'):
        st = status.get(job, {})
        out.append(f"- {job}: {st.get('state', 'not run')} {st.get('minutes', '')}")
    (HERE / 'summary.md').write_text('\n'.join(out) + '\n')
    print('\n'.join(out))


if __name__ == '__main__':
    main()
