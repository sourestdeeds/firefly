# Citing Firefly

```bibtex
@misc{firefly,
  author = {Stephen Charles and Joshua Hayes and Eamonn Kerins},
  title = {Firefly - A target selector for use with TransitFit to fit TESS lightcurves.},
  year = {2020},
  publisher = {GitHub},
  journal = {GitHub repository},
  howpublished = {\url{https://github.com/sourestdeeds/firefly}},
}
```

Firefly is a layer on [TransitFit](https://github.com/SPEARNET/TransitFit), so cite it too: Hayes et al., "TransitFit: combined
multi-instrument exoplanet transit fitting for JWST, HST and ground-based transmission spectroscopy studies"
([arXiv:2103.12139](https://arxiv.org/abs/2103.12139), MNRAS 527, 4936).

## Data and archives

- **ExoClock ephemerides** (used by default for the period and mid-time priors): Kokori et al., "ExoClock Project IV: A homogeneous
  catalogue of 620 updated exoplanet ephemerides" ([arXiv:2511.14407](https://arxiv.org/abs/2511.14407)). ExoClock states no licence, and a
  run's output cites it.
- **NASA Exoplanet Archive** (the default source of the priors), the **MAST** archive (TESS, JWST, Kepler, K2 and HST data) and the **DACE**
  archive (CHEOPS) should be acknowledged as their own terms ask.
- **Radial velocities** (`velocities()`): each run names the references of the sets it used, to be cited. The HARPS RVBank is Trifonov et al. 2020
  ([arXiv:2001.05942](https://arxiv.org/abs/2001.05942), CC0), the HIRES velocities Butler et al. 2017 ([arXiv:1702.03571](https://arxiv.org/abs/1702.03571)).
  For files of the NASA Exoplanet Archive, and for the index of them that ships with Firefly, the archive asks for this sentence and for the paper each file is from:
  "This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space
  Administration under the Exoplanet Exploration Program."
- **Iraclis** (the HST WFC3 reduction): Tsiaras et al., [arXiv:1511.07796](https://arxiv.org/abs/1511.07796).

## Licence

Firefly is GPL-3.0.
