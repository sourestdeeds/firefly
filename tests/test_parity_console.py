"""
The parity normaliser for ADR 0018 (tests/parity/console_forms.py): for every message family, the legacy wording and
the wording the package prints now must give the same facts. The current wording comes from the package's own
functions, so changing a message there fails here and not silently in the slow parity run.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent / 'parity'))
from console_forms import canonical  # noqa: E402

import firefly.archive as archive  # noqa: E402
from firefly import console  # noqa: E402
from firefly.missions.external import external_summary  # noqa: E402


def test_archives_agree_however_they_are_worded():
    legacy = ('Caching the EU Exoplanet Archive.\nCaching the KEP Exoplanet Archive.\n'
              'Could not download the KEP archive (TimeoutError) and no cached copy exists.\n'
              'Could not download the EU archive (TimeoutError) and no cached copy exists.\n'
              'NASA Archive is 30 days old. Updating.\n'
              'Could not update the NASA archive (OSError). Using the stale cached copy.\n'
              'EU archive unavailable (not cached and download failed). Continuing without it.\nnext\n')
    current = archive.archive_summary({'eu': ('missing', 'TimeoutError'), 'kep': ('missing', 'TimeoutError'),
                                       'nasa': ('stale', 'OSError'), 'oec': ('current', ''), 'org': ('current', '')})
    assert canonical(legacy) == canonical(current + '\nnext\n')
    assert canonical(current + '\n').count('archive ') == 3
    assert canonical('Caching the ORG Exoplanet Archive.\n') == canonical(
        archive.archive_summary({'org': ('downloaded', ''), 'eu': ('current', '')}) + '\n')
    assert canonical('ORG Archive is 9 days old. Updating.\n') == canonical(
        archive.archive_summary({'org': ('updated', '')}) + '\n')


def test_a_changed_archive_fact_is_still_a_difference():
    a = canonical(archive.archive_summary({'eu': ('missing', 'TimeoutError')}) + '\n')
    assert a != canonical(archive.archive_summary({'eu': ('missing', 'OSError')}) + '\n')
    assert a != canonical(archive.archive_summary({'oec': ('missing', 'TimeoutError')}) + '\n')


def test_target_lines_agree():
    ratios = [('WASP-39 b', 88), ('WASP-43 b', 75), ('WASP-18 b', 62), ('WASP-100 b', 59)]
    legacy = ("WARNING! Exact match not found. Using closest match: 'WASP-39 b' (similarity: 88%)\n"
              'Other alternatives: WASP-43 b (75%), WASP-18 b (62%), WASP-100 b (59%)\n\nTarget search chose WASP-39 b.\n')
    assert canonical(legacy) == canonical(console.match_line('wasp39b', ratios[0], ratios) + '\n')
    assert canonical('\nTarget search chose WASP-39 b.\n') == canonical(
        console.match_line('WASP-39 b', ('WASP-39 b', 100), [('WASP-39 b', 100)]) + '\n')
    assert canonical(legacy) != canonical(console.match_line('wasp39b', ('WASP-39 b', 87), ratios) + '\n')


def test_the_mast_helpers_own_closest_match_wording_agrees():
    ratios = [('WASP-39 b', 88), ('WASP-43 b', 75)]
    legacy = ("WARNING! Exoplanet 'wasp39b' not found. Using closest match: 'WASP-39 b' (similarity: 88%)\n"
              'Other alternatives: WASP-43 b (75%)\n')
    assert canonical(legacy) == canonical(console.match_line('wasp39b', ratios[0], ratios) + '\n')


def test_tess_mast_lines_agree_and_a_changed_fact_differs():
    table = ('+------------+-----------+-----------+--------+-----------+\n'
             '| Product    |    TIC ID |   Cadence | HLSP   | Mission   |\n'
             '|------------+-----------+-----------+--------+-----------|\n'
             '| tess-s0050 | 181949561 |       120 | SPOC   | TESS      |\n'
             '+------------+-----------+-----------+--------+-----------+\n')
    legacy = ('\nSearching MAST for WASP-39 b (TIC 181949561).\n\nQuery from MAST returned 1 data products for '
              f'WASP-39 b (TIC 181949561).\n\n{table}\n')
    current = console.tess_found_line('WASP-39 b', '181949561', 120, 'SPOC', [50]) + '\n'
    assert canonical(legacy) == canonical(current)
    assert canonical(legacy) != canonical(console.tess_found_line('WASP-39 b', '181949561', 20, 'SPOC', [50]) + '\n')
    assert canonical(legacy) != canonical(console.tess_found_line('WASP-39 b', '181949562', 120, 'SPOC', [50]) + '\n')


def test_jwst_mast_lines_agree():
    found = pd.DataFrame({'instrument_name': ['MIRI/SLITLESSPRISM'], 'filters': ['P750L'], 'proposal_id': [1224]})
    table = ('+-----+----------+--------------------+-----------+------------+-----------+\n'
             '| Product | Target   | Instrument         | Filters   |   Proposal | Mission   |\n'
             '|-----+----------+--------------------+-----------+------------+-----------|\n'
             '| jw1 | WASP-43  | MIRI/SLITLESSPRISM | P750L     |       1224 | JWST      |\n'
             '+-----+----------+--------------------+-----------+------------+-----------+\n')
    legacy = ('\nSearching MAST for JWST observations of WASP-43 b.\n\nQuery from MAST returned 1 JWST data products '
              f'for WASP-43 b.\n\n{table}')
    assert canonical(legacy) == canonical(console.jwst_found_line('WASP-43 b', found) + '\n')
    empty = ('\nSearching MAST for JWST observations of WASP-43 b.\n\nQuery from MAST returned 0 JWST data products '
             'for WASP-43 b.\n\n')
    assert canonical(empty) == canonical(console.jwst_found_line('WASP-43 b', found.iloc[0:0]) + '\n')
    assert canonical(legacy) != canonical(console.jwst_found_line('WASP-43 b', found.assign(proposal_id=1225)) + '\n')


def test_cadences_splitting_and_counts_agree():
    assert canonical('Removed 3696 bad cadences.\n') == canonical(
        console.quality_mask_line([('sector 5', 3696, 18000)], 'default') + '\n')
    assert canonical('Removed 3696 bad cadences.\n') != canonical(
        console.quality_mask_line([('sector 5', 3697, 18000)], 'default') + '\n')
    # several sectors: the legacy printed one line each, now one line gives the total
    many = canonical('Removed 827 bad cadences.\nRemoved 541 bad cadences.\nnext\n')
    assert many == canonical(console.quality_mask_line(
        [('sector 5', 827, 20105), ('sector 6', 541, 18312)], 'default') + '\nnext\n') == 'removed 1368 bad cadences in 2 files\nnext\n'
    # retry messages between the legacy lines: the total goes where the last file was
    assert canonical('Removed 13 bad cadences.\nDownload attempt 1/5 failed\nRemoved 13 bad cadences.\nnext\n') == \
        'Download attempt 1/5 failed\nremoved 26 bad cadences in 2 files\nnext\n'
    # two runs in one process: each gets its own total
    twice = ('Removed 13 bad cadences.\nRemoved 13 bad cadences.\n\nSplitting up the lightcurves into seperate epochs:\n\n'
             'Removed 5 bad cadences.\n\nSplitting up the lightcurves into seperate epochs:\n\n')
    assert canonical(twice).count('bad cadences in') == 2 and 'removed 26 bad cadences in 2 files' in canonical(twice)
    legacy = ('\nSplitting up the lightcurves into seperate epochs:\n\nLight curve 0 discarded\n'
              'Light curve 3 discarded\nLight curve 4 discarded\nnext\n')
    current = ('\nSplitting up the lightcurves into separate epochs:\n'
               'Cut 8 epochs: kept 5, discarded 3 with no data within 0.25 x T14 of a predicted transit (epochs 0, 3-4).\nnext\n')
    assert canonical(legacy) == canonical(current)
    # several files: the legacy lines, in order, equal the epochs of the one line
    assert canonical('\nSplitting up the lightcurves into seperate epochs:\n\nLight curve 4 discarded\nLight curve 3 discarded\n'
                     'Light curve 7 discarded\nnext\n') == canonical(
        '\nSplitting up the lightcurves into separate epochs:\nCut 17 epochs from 2 files: kept 14, discarded 3 with no data within '
        '0.25 x T14 of a predicted transit (sector 1: epochs 4; sector 2: epochs 3, 7).\nnext\n')
    assert canonical('\nSplitting up the lightcurves into seperate epochs:\n\nnext\n') == canonical(
        '\nSplitting up the lightcurves into separate epochs:\nnext\n')
    assert canonical('\nA total of 3 lightcurves were generated.\n\nA total of 2 lightcurves will be used.\n') == canonical(
        'Light curves: 3 generated, 2 used (curve_sample 0.5).\n\n')
    assert canonical('\nA total of 1 lightcurve was generated.\n\nA total of 1 lightcurve will be used.\n') == canonical(
        'Light curves: 1 generated, all used.\n\n')
    assert canonical("\nA total of 4 lightcurves across 2 filter(s): ['TESS',\n'JWST X']\n") == canonical(
        '\n'.join(console.curve_table([('TESS', 3, 90), ('JWST X', 1, 30)])) + '\n\n')
    # a filter without curves is still counted, as the legacy line counted it
    assert canonical("\nA total of 2 lightcurves across 2 filter(s): ['a', 'b']\n") == canonical(
        '\n'.join(console.curve_table([('a', 2, 60)], 2)) + '\n\n')
    assert console.curve_table([('a', 2, 60)], 3)[0] == 'Light curves: 2 in 1 of 3 filters.'


def test_ephemeris_and_passing_agree():
    legacy = ('Constrained the P prior to sigma = 1.50e-05 d (archive uncertainty).\n'
              'Moved the t0 prior from 2456901.0595 to 2458539.8187 (387 epochs) to sit on the \ndata.\n')
    current = 'Ephemeris priors: P sigma 1.50e-05 d (archive uncertainty); t0 moved 387 epochs from 2456901.0595 to 2458539.8187 to sit on the data.\n'
    assert canonical(legacy) == canonical(current)
    assert canonical(legacy) != canonical(current.replace('387', '388'))
    fixed = ('No archive period uncertainty; fixing P at the archive value.\n'
             'Moved the t0 prior from 1.0 to 2.0 (3 epochs) to sit on the data.\n')
    assert canonical(fixed) == canonical(
        'Ephemeris priors: P fixed at the archive value (it gives no uncertainty); t0 moved 3 epochs from 1.0 to 2.0 to sit on the data.\n')
    assert canonical('\nPassing all the data to TransitFit.\n\nnext') == canonical(
        'Passing 3 curves in 2 filters to TransitFit: nlive 800, 8 processes.\nnext') == 'next'


def test_priors_tables_agree_up_to_formatting_and_the_new_ratio_line_is_dropped():
    old = ('+-----+------+\n| t0  |   A  |\n|-----+------|\n| t0  | 2.45534e+06 |\n| a   | 0.04828 |\n+-----+------+\n')
    new = ('+-----+------+\n| t0  |   A  |\n|-----+------|\n| t0  | 2455340.1 |\n| a   | 0.04828 |\n+-----+------+\n'
           'a = 0.04828 AU is a/R* = 11.74 for a host radius of 0.939 solar radii.\n')
    assert canonical(old.replace('2.45534e+06', '2455340.1')) == canonical(new)
    assert canonical(old) != canonical(new.replace('0.04828 |', '0.04829 |'))


def test_external_lines_are_not_touched_by_the_normaliser():
    text = '\n'.join(external_summary([dict(name='f', label='I', epoch=1, points=3, scatter=1e-3, dropped=None)])) + '\n'
    assert canonical(text) == text
