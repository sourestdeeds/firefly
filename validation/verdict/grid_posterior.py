"""
ADR 0063: the posterior of a run's own curves and priors on a grid of a/R*, the inclination and Rp/R*, without a sampler, beside what the run returned.

    python -I grid_posterior.py <run.zip> [--as-reported]          # --as-reported: the errors as they came, as the sampler has them, instead of rescaled

P and t0 are the run's and the limb darkening is held at the run's; each curve's level and baseline are refitted at every point (a profile, not an integral). For shallow planets: the
grid is coarse beside the posterior of a deep transit. Read-only.
"""
import os
import sys
import tempfile
import zipfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from other_solution import WANTED  # noqa: E402
from scan_b import Refit, read_run, rescaling  # noqa: E402


def posterior(run, rescale=True, a=np.arange(1.3, 7.01, 0.1), inc=np.arange(35., 90.01, 0.5), radii=30):
    '''{a, a_sd, a_16, a_50, a_84, b, k, low (the share with a/R* under 3.5)} of the grid posterior of a run (`scan_b.read_run`).'''
    refit, priors = Refit(run), run['priors']
    if rescale:
        refit.scale = rescaling(refit, refit.fit(run['b'], (run['k'], run['a'], *run['u']), False))
    k = np.linspace(*priors['k'], radii)
    log = np.full((len(a), len(inc), len(k)), -np.inf)
    b = a[:, None] * np.cos(np.radians(inc))[None]
    for i, j in zip(*np.nonzero(b < 1 + priors['k'][1])):
        prior = sum(((value - priors[name][0]) / priors[name][1]) ** 2 for name, value in (('a', a[i]), ('inc', inc[j])))
        log[i, j] = [-0.5 * (np.sum((refit.residuals(r, a[i], b[i, j], run['u']) / refit.scale) ** 2) + prior) for r in k]
    weight = np.exp(log - log.max())
    weight /= weight.sum()
    of_a = weight.sum((1, 2))
    mean, at = float(of_a @ a), np.cumsum(of_a)
    return dict(a=mean, a_sd=float(np.sqrt(of_a @ (a - mean) ** 2)), **{f'a_{q}': float(a[at.searchsorted(q / 100)]) for q in (16, 50, 84)},
                b=float((weight.sum(2) * b).sum()), k=float(weight.sum((0, 1)) @ k), low=float(of_a[a < 3.5].sum()))


if __name__ == '__main__':
    with zipfile.ZipFile(sys.argv[1]) as z, tempfile.TemporaryDirectory() as scratch:
        members = [n for n in z.namelist() if WANTED.search(n) and 'mastDownload' not in n]
        z.extractall(scratch, members)
        run = read_run(os.path.join(scratch, [n for n in members if n.endswith('output_parameters/Complete_results.csv')][0].split('/output_parameters')[0]))
    p = posterior(run, '--as-reported' not in sys.argv)
    print(f"the run a/R* {run['a']:.2f} +- {run['a_err']:.2f}, b {run['b']:.2f}, Rp/R* {run['k']:.4f} | the grid a/R* {p['a']:.2f} +- {p['a_sd']:.2f} (16, 50, 84%: {p['a_16']:.2f} {p['a_50']:.2f} {p['a_84']:.2f}), "
          f"under 3.5: {p['low']:.0%}, b {p['b']:.2f}, Rp/R* {p['k']:.4f}")
