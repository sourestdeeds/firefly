"""
Run cases legacy against legacy and summarise what each one exercised. Any
difference means the harness is not deterministic.

    .venv/bin/python -I tests/parity/selftest.py [case ...]
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import LEGACY, RUNS, run_case, differences
from test_parity import CASES
for case in (sys.argv[1:] or CASES):
    t = time.time()
    try:
        a = run_case(LEGACY, case, 'a'); b = run_case(LEGACY, case, 'b')
    except Exception as e:
        print(f'{case}: HARNESS ERROR {str(e)[-1500:]}'); continue
    d = differences(a, b)
    result = (RUNS / case / 'a/work/result.txt').read_text().splitlines()
    print(f'{case}: {len(a)} items, {len(d)} diffs, {time.time()-t:.0f}s | {result[0][:150]} | {result[-1]}')
    for x in d[:3]: print('   ', x[:600])
