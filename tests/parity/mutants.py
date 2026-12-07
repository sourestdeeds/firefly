"""
The harness must catch small deliberate changes to a copy of the legacy code.

    .venv/bin/python -I tests/parity/mutants.py
"""
import shutil, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from console_forms import canonical
from harness import LEGACY, RUNS, place_package, run_case, differences


def in_facts(files):
    return {k: canonical(v) if k == 'stdout' else v for k, v in files.items()}

MUTANTS = [
    ('prior width', 'tess', '_archive.py', "[a * 2e-1 if archive=='spearnet' else a * 2e-1][0]", "[a * 2e-1 if archive=='spearnet' else a * 2.0000001e-1][0]"),
    ('run kwarg', 'jwst', '_jwst.py', 'error_scaling_limits=[1e-7, 1e-2]', 'error_scaling_limits=[1e-7, 2e-2]'),
    ('sampling order', 'tess_sample_hard', '_utils.py', 'split_curve_in_dir = natsorted(split_curve_in_dir)\n', 'split_curve_in_dir = natsorted(split_curve_in_dir)[::-1]\n'),
    ('plot colour', 'tess', '_plot.py', "color='white', zorder=4, edgecolor='none')\n    res_ax.axhline", "color='ivory', zorder=4, edgecolor='none')\n    res_ax.axhline"),
    # what the console normaliser (ADR 0018) must NOT hide: a changed number in a reworded message
    ('printed cadence count', 'tess', '_utils.py', "print(f'Removed {len(_df)-len(df)} bad cadences.')\n        elif", "print(f'Removed {len(_df)-len(df)+1} bad cadences.')\n        elif"),
    ('printed target name', 'tess', 'auto_retrieval.py', "print(f'\\nTarget search chose {exoplanet}.')", "print(f'\\nTarget search chose {exoplanet}x.')"),
    ('summary column', 'tess', '_utils.py', "'Total Cadences':cadences\n        }\n        df", "'Total Cadence':cadences\n        }\n        df"),
]
for name, case, filename, old, new in MUTANTS:
    mutant = RUNS / '_mutant' / 'firefly'
    shutil.rmtree(mutant, ignore_errors=True)
    place_package(LEGACY, mutant)
    text = (mutant / filename).read_text()
    assert text.count(old) >= 1, name
    (mutant / filename).write_text(text.replace(old, new, 1))
    d = differences(in_facts(run_case(LEGACY, case, 'a')), in_facts(run_case(mutant, case, 'b')))
    print(f'{name}: {"CAUGHT" if d else "MISSED"} ({len(d)} diffs) {d[0].splitlines()[0] if d else ""}')
shutil.rmtree(RUNS / '_mutant')
