# Citing Firefly

If Firefly is used in published work, please cite it as follows:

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

As the fitting is performed by [TransitFit](https://github.com/SPEARNET/TransitFit), please also cite Hayes et al., "TransitFit: combined multi-instrument
exoplanet transit fitting for JWST, HST and ground-based transmission spectroscopy studies" ([arXiv:2103.12139](https://arxiv.org/abs/2103.12139), MNRAS 527,
4936).

## Data and archives

Firefly also relies on the work of several other groups, which should be cited where their data is used:

- ExoClock, which provides the period and t0 by default. Please cite Kokori et al., "ExoClock Project IV: A homogeneous catalogue of 620 updated exoplanet
  ephemerides" ([arXiv:2511.14407](https://arxiv.org/abs/2511.14407)). No licence is stated.
- The NASA Exoplanet Archive, which provides the other priors by default, MAST, which provides the data for TESS, JWST, Kepler, K2 and HST, and DACE, which
  provides that of CHEOPS. Each should be acknowledged as described in its own terms.
- Iraclis, which is used to reduce HST data. Please cite Tsiaras et al. ([arXiv:1511.07796](https://arxiv.org/abs/1511.07796)).

For the radial velocities found by `velocities()`, the papers to cite are listed in the output. The HARPS RVBank is from Trifonov et al. (2020,
[arXiv:2001.05942](https://arxiv.org/abs/2001.05942), CC0), and the HIRES velocities from Butler et al. (2017,
[arXiv:1702.03571](https://arxiv.org/abs/1702.03571)). For data from the NASA Exoplanet Archive, please cite the paper for each file, and include the following
statement:

> This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National
> Aeronautics and Space Administration under the Exoplanet Exploration Program.

## Licence

Firefly is released under GPL-3.0.
