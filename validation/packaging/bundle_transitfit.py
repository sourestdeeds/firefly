"""Copy TransitFit from a clean checkout of the fork into firefly/transitfit (ADR 0083).
python -I bundle_transitfit.py <checkout of sourestdeeds/TransitFit-firefly>        (run from anywhere)
Only the lines in CHANGES are changed. SOURCE.json records the commit and the sha256 of every file as it is in the fork, which tests/test_bundled_transitfit.py checks."""
import hashlib, json, pathlib, shutil, subprocess, sys

CHANGES = {'find_ttv_priors.py': [('from transitfit.ttv_fitting import taylor_series', 'from .ttv_fitting import taylor_series')],
           'exotik_handler.py': [('import transitfit\n', 'from firefly import transitfit\n')]}

if __name__ == '__main__':
    fork = pathlib.Path(sys.argv[1]).resolve()
    out = pathlib.Path(__file__).resolve().parents[2] / 'firefly' / 'transitfit'
    git = lambda *a: subprocess.run(['git', '-C', str(fork), *a], capture_output=True, text=True, check=True).stdout.strip()
    if git('status', '--porcelain'):
        sys.exit('The checkout has changes that are not committed.')
    if out.exists():
        shutil.rmtree(out)
    out.mkdir()
    sums = {}
    for f in sorted((fork / 'transitfit').glob('*.py')):
        text = f.read_text()
        sums[f.name] = hashlib.sha256(text.encode()).hexdigest()
        for old, new in CHANGES.get(f.name, []):
            assert text.count(old) == 1, (f.name, old)
            text = text.replace(old, new)
        (out / f.name).write_text(text)
    for name in ('LICENSE', 'MODIFICATIONS.md'):
        shutil.copyfile(fork / name, out / name)
    (out / 'SOURCE.json').write_text(json.dumps({'repository': 'https://github.com/sourestdeeds/TransitFit-firefly', 'commit': git('rev-parse', 'HEAD'),
                                                 'original': 'https://github.com/SPEARNET/TransitFit', 'authors': 'Joshua Hayes and collaborators', 'files': sums}, indent=1) + '\n')
    print(len(sums), 'files of', git('rev-parse', '--short', 'HEAD'))
