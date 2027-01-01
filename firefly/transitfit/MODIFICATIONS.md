# Modifications to TransitFit

This is a fork of https://github.com/SPEARNET/TransitFit (GPLv3), from commit 6bb8ce9.

## 2026-12-11: folded mode combines P and t0 together

Folded mode averaged the filters' P values and, separately, their t0 values.
The two are strongly correlated in a filter whose data are far from t0, so the
folding ephemeris could miss a well-timed transit by minutes. They are now
combined jointly (each fit's 2D posterior, the shared prior counted once), and
Complete_results.csv reports the same P and t0 the curves were folded with.
TTV fits, fixed P or t0, and priors that are neither uniform nor Gaussian are
handled as before.

Changed: transitfit/_utils.py (`combine_ephemeris`), transitfit/retriever.py,
transitfit/output_handler.py. Tests: tests/test_joint_ephemeris.py.

## 2027-01-01: a faster check for a model without a transit

`np.isclose(model_flux, 1, atol=0, rtol=1e-7).all()` in the likelihood is replaced by the same comparison written out,
which gives the same answer and costs about a quarter as much. The line is that of SPEARNET pull request 12.

Changed: transitfit/_likelihood.py. Tests: tests/test_flat_model_check.py.

## 2027-01-01: the error of a/AU, and weighted medians

`full_output.csv` gave the median as the error of a/AU, and its medians and percentiles ignored the weights of the nested samples. SPEARNET pull request 16.

Changed: transitfit/_utils.py, transitfit/output_handler.py. Tests: tests/test_regressions.py.
