"""
Small things used all over the package and depending on none of it (ADR 0046): nothing here imports anything from Firefly, which
`tests/test_layout.py` checks. `paths` (the data shipped with the package), `text` (words and numbers for a sentence), `binning`
(binned curves and the red-noise beta), `constants` (lengths in metres) and `rng` (a seeded stretch of Python's global random).
"""
