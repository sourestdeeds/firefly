"""
Each scoreboard planet's radius against the mass-radius relation of its class (ADR 0036), from Table 1 of Chen & Kipping 2017
(arXiv:1603.08614, read 2026-12-17): R = C M^S in earth units, the segments joined at the transitions (their Eq. 5), the radius
scatter of each class. Masses and radii are the archive's and the fit's, as the figure uses them (see the 2026-12-17 render).
Run:  python -I class_relation.py     Output: class_relation_2026-12-17.txt
"""
import numpy as np
from firefly.plotting import system

# name: (mass in earth masses (archive), radius in earth radii (fit Rp/R* x archive R*))
planets = {'WASP-39 b': (89.3, 14.6), 'WASP-43 b': (565.7, 10.4), 'HAT-P-26 b': (22.2, 6.8), 'TrES-2 b': (473.6, 15.2), 'GJ 436 b': (22.1, 4.1),
           'TrES-3 b': (607.0, 14.9), 'Kepler-7 b': (140.2, 17.3), 'KOI-94 d': (106.0, 11.9), '55 Cnc e': (8.0, 2.4), 'GJ 3470 b': (13.9, 4.5),
           'WASP-18 b': (3241.8, 14.3), 'KELT-11 b': (65.2, 13.7), 'WASP-4 b': (381.4, 15.2), 'WASP-127 b': (52.3, 7.7)}
for name, (m, r) in planets.items():
    label = system.planet_class(mass_earth=m)[0]
    z = system.radius_offsets(r, m)
    look, note = system.radius_note(label, r, m)
    print(f'{name:11s} {label:27s} M {m:7.1f} R {r:5.1f}  offsets (Terran, Neptunian, Jovian) '
          + ' '.join(f'{z[c]:+6.1f}' for c in ('Terran', 'Neptunian', 'Jovian')) + f'   look {look:10s} {note}')
