# Literature: every paper read, and what it gave us

The one index. **Look here before deciding anything about a feature** (a prior, a detrending model, an ephemeris, a
mission), then read the row's source for the detail. Add every paper you read, in the same session: one row, updated
in place, never a second row for the same paper. Created 2026-12-15 from the ADR reference table, the ADR source
lists, `docs/literature-notes-2026-12-13.md`, `docs/jwst-fitting-research.md` and `docs/priors-in-the-literature.md`.
Where those disagreed about what was read, the row follows the latest and best-evidenced one and says so.

## How to add or change a row
- **arXiv:** the ID, checked against the arXiv API (`export.arxiv.org/api/query?id_list=`) on the day it is added. 56 IDs
  were checked on 2026-12-15 (titles and first authors matched). Papers not on arXiv go in the last table.
- **Read:** say how and what. Use these words so the file can be searched:
  - **raw** = passages read by the person writing the row in the paper's own text (arXiv HTML, or PDF text extracted with
    `pypdf`), with the sections named. "Read" never means more than the passages named.
  - **agent** = from an agent's report, not re-read. Treat as a lead, never as a quote.
  - **register** = a number taken from `docs/reference-values.csv` (every row there is raw).
  - **id only** = the ID and title were checked; the text was not opened.
- **What it gave us:** the facts a decision can use, with their location (section, table, line of the extracted text).
  Say plainly when the paper contradicts one of our choices, or is silent.
- **Where recorded:** the ADR or document that uses it.
- Never quote a number from memory. If a row has no number you could check, it has none.

## TransitFit and the SPEARNET group
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 2103.12139 | Hayes et al. 2021, TransitFit (MNRAS 527, 4936) | **raw**, Sections 1 to 4 (2026-12-13); the TESS window passage of Section 4 (data more than 2.5 t14 from the predicted mid-transit discarded, t14 from Eq. 27, because trends outside transit cannot be modelled with a simple polynomial) and Section 2.2 re-read from the pypdf text (2026-12-18); the prior and limb-darkening passages, Appendix A and **Tables 3 to 7** (2026-12-15; Tables 4, 5, 7 added to the register, all 39 values checked against the extracted text) | Circular orbits and an LDC uncertainty multiplier of 10 "for all five systems" (TESS and ground included), from an ExoCTK grid comparison; Gaussian P, t0, a/R\*, uniform Rp/R\*, Gaussian i clipped at 90 deg; second-order depth-conserving polynomial; f_e error rescaling; TTV mode fixes P and uses t0 priors 0.007 d wide; Table 6 WASP-43 b HST a/R\* 4.951, i 82.44 against Kreidberg 4.872, 82.1; **TESS fits outside our tuning set**: WASP-91 b (Table 4, sectors 1, 27, 28: a/R\* 9.34 +0.12 -0.11, i 87.36, Rp/R\* 0.1198) and WASP-126 b (Table 5); WASP-96 b JWST and HST (Table 7: i 85.422 +- 0.019); the values of the discovery paper were the priors, widths not stated | ADR 0001, 0011, 0020, 0022; `literature-notes-2026-12-13.md` Sec. 1; `priors-in-the-literature.md` |
| 2604.05907 | A-thano et al. 2026, WASP-43 b timing and spectrum | **raw**, TransitFit set-up, Table 4 (priors), ephemeris paragraph (HTML); Section 2.4 (TESS data: PDC curves, 26/24/28/33 transits per sector) and the detrending paragraph (second-order polynomial per transit, no window stated) from the PDF text (2026-12-18) | Priors: P Gaussian 0.813474 +- 1e-6; t0 +- 0.002; i uniform 80 to 84; a/R\* uniform 4 to 6; Rp/R\* uniform 0.14 to 0.17; e fixed 0; "set to the values in Hellier". Weighted mean a/R\* 4.845 +- 0.003, i 82.12 +- 0.01; dP/dE = -3 (+1,-1) x 1e-11 d/orbit; fitted the four data sets separately | ADR 0001, 0004, 0009, 0011; `literature-notes` Sec. 2 |
| 2303.03610 | A-thano et al. 2023, HAT-P-26 b (AJ 166, 223) | **raw**, TransitFit set-up, Table 5 (HTML) | P fixed 4.234516; t0 +- 0.01; i 88.0 +- 0.5; a/R\* 13 +- 1; Rp/R\* uniform 0.06 to 0.08; e fixed 0; coupled LDTk limb darkening; 1000 live points; Table 4 is the SPEARNET photometry (downloaded) | ADR 0009, 0015, 0020, 0026 |
| 2604.05570 | A-thano et al. 2026, WASP-11 b | **raw**, Table 3 (priors) only | P Gaussian 3.722479 +- 1e-6; t0 +- 0.002; i uniform 86 to 90; a/R\* uniform 11 to 14; Rp/R\* uniform 0.11 to 0.15; e fixed 0 | ADR 0009, 0026; `literature-notes` Sec. 2 |
| 2409.07865 | Yang et al. 2024, K2-237 b timing | **raw**: method (2026-12-07), detrending and 30-minute cadence passages (2026-12-13) | Constant, quadratic and sinusoid compared by BIC (decay 11.1, constant 25.2); its own MCMC, not TransitFit; 30-minute exposures need smearing | ADR 0028; roadmap 2.1 |
| 2501.03019 | Ivashtenko and Zackay 2025, Kepler small-planet search | **id only**, found through the citation lists | Cites TransitFit once as an example of a polynomial trend fit; not a user | `literature-notes` Sec. 3 |

No independent published use of TransitFit was confirmed (`literature-notes` Sec. 3: OpenAlex lists 11 citing works, Semantic Scholar 6;
a lower bound).

## JWST: WASP-39 b and the benchmark
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 2211.10493 | Feinstein et al. 2022, NIRISS | **raw**, every passage that mentions priors (PDF text, 2026-12-15); earlier PMC text, truncated | Priors: a/R\* N(11.37, 0.5^2), b truncated N(0.447, 0.1^2), "variances large to account for the variation of these parameters in the literature", Rp/R\* uniform 0 to 0.2 or N(0.146, 0.05^2), e fixed 0, jitter log-uniform 10 to 1000 ppm, LD normal priors width 0.05 to 0.1 around ExoTiC-LD | `priors-in-the-literature.md`; ADR 0010 |
| 2211.10487 | Rustamkulov et al. 2022, NIRSpec PRISM | **raw**, every passage that mentions priors (PDF text, 2026-12-15) | FIREFLy: "uniform priors with extremely wide bounds ... no bias introduced by the prior"; spectral channels fixed to the broadband orbit | `priors-in-the-literature.md`; ADR 0010 |
| 2211.10489 | Ahrer et al. 2022, NIRCam | **raw**: limb-darkening passage and table captions (2026-12-15); **Extended Data Tables 1 and 2 (the priors) are not in the extracted text, so not read** | Fixing all LD coefficients at ExoTiC-LD values "could result in a biased planet spectrum"; they fit the quadratic law with one or both coefficients free and recommend it | `priors-in-the-literature.md` |
| 2211.10488 | Alderson et al. 2022, NIRSpec G395H | **raw**, every passage that mentions priors, nine pipelines (PDF text, 2026-12-15) | Mostly wide uniform priors, P and e fixed, a/R\* and b fixed to the broadband fit for the spectra, jitter log-uniform 10 to 1000 ppm in one; slope and "jump" regressors for the mirror tilt | `priors-in-the-literature.md` |
| 2407.13893 | Carter et al. 2024, benchmark spectrum | **raw**, the white-light joint fit in full (PDF text, 2026-12-15). *(`jwst-fitting-research.md` said the PDF was unreadable; it is readable with `pypdf`.)* | **A joint fit of seven JWST, six NGTS and one TESS light curve plus radial velocities with shared orbital parameters (84 free parameters, dynesty); Table 1 read: a/R\* 11.390 +- 0.012, b 0.4498 +- 0.0022, i 87.7369 +- 0.0024, density 1.6999 g/cm^3; the curves, priors and posteriors are public on Zenodo (below)**: a published precedent for a joint TESS and JWST fit, with another code. e fixed 0 (free e < 0.039 at 99%); P prior 1 minute wide on purpose; t0 +- 0.1 d; b TN(0.45, 0.1); stellar density log-uniform 0.1 to 10 g/cm^3; per-curve jitter log-uniform 0.1 to 10,000 ppm | CLAUDE.md; ADR 0001 (correction); `priors-in-the-literature.md` |
| 1102.1375 | Faedi et al. 2011, WASP-39 b discovery | **raw**: the one passage on priors (2026-12-15); **register** for values | "no main-sequence prior and circular orbit" after testing | `jwst-fitting-research.md`; register |
| 1603.03268 | Maciejewski et al. 2016, WASP-39 b and others | **register** | Reference values; Carter et al. centre their b and P priors on it | `jwst-fitting-research.md`; register |
| 1908.02358 | Kirk et al. 2019, LRG-BEASTS WASP-39 b | **register** | Reference values | `jwst-fitting-research.md`; register |

## HST WFC3 and WASP-43 b
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 1410.2255 | Kreidberg et al. 2014, WASP-43 b water | **raw**, spectroscopic fit set-up (HTML, 2026-12-15) | In the spectroscopic fits i = 82.1, a/R\* = 4.872, T0 = 2456601.02748 and P = 0.81347436 d are fixed from the white-light fit; circular because the eclipse time is consistent with it; free: Rp/Rs and a linear LD coefficient | register (`kreid14_*`); ADR 0011 |
| 1805.00029 | Kreidberg et al. 2018, WASP-103 b phase curve | **raw**, Sec. III.2.1 (2026-12-07) | The WFC3 systematics form Eq. 29 follows; first orbit and first exposure of each orbit dropped | ADR 0011; register |
| 1511.07796 | Tsiaras et al. 2015, spatial scans, HD 209458 b | **raw**, method section (2026-12-07) | The Iraclis method | ADR 0012, 0032 |
| 1104.2823 | Hellier et al. 2011, WASP-43 b discovery | **raw**, searched for priors: none stated (2026-12-15); values in `wasp43b-report.md` | The values SPEARNET centres its WASP-43 b priors on | `wasp43b-report.md` |
| 1201.2789 | Gillon et al. 2012, TRAPPIST WASP-43 b | **raw**, method passages and the limb-darkening table (2026-12-15) | Jump parameters dF, b', W, T0 (no a/R\* or i prior); LD normal priors from Claret tables, for example I+z u1 N(0.440, 0.035^2), u2 N(0.180, 0.025^2); P and e fixed at the discovery values in some analyses | `priors-in-the-literature.md` |
| 1702.03136 | Esposito et al. 2017, GAPS XIII (WASP-43, HAT-P-20, Qatar-1) | **raw**, searched for priors: none stated (2026-12-15) | Reference values only | `wasp43b-report.md` |
| 1010.1008 | Hartman et al. 2011, HAT-P-26 b discovery | **raw**: eccentricity (ADR 0020, 2026-12-10), the one passage on priors (2026-12-15) | Errors rescaled so that out-of-transit chi-squared per degree of freedom is 1; the values SPEARNET centres its HAT-P-26 b priors on | ADR 0020 |

## Eccentricity, parameterisation and priors in general
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 1704.00373 | Bonomo et al. 2017, GAPS XIV | **raw** (2026-12-10 and 2026-12-13) | "an eccentricity should be considered significant at a level of 95% if e >= 2.45 sigma_e"; a Bayes factor of 20 for 2 to 3.5 sigma cases; HAT-P-26 b not found in the text | ADR 0020, 0024 |
| 1203.5537 | Dawson and Johnson 2012, photoeccentric effect | **raw** (2026-12-10, 2026-12-13) | What it gave is recorded in ADR 0020 | ADR 0020 |
| 1904.02180 | Speagle 2020, dynesty: A Dynamic Nested Sampling Package for Estimating Bayesian Posteriors and Evidences (id, title and first author checked against the arXiv API 2026-12-20) | **id only** | Nothing: not read; cited in ADR 0045 only as a source not read | ADR 0045 |
| 1911.09131 | Yee et al. 2020, The Orbit of WASP-12b is Decaying | **raw**, the radial-velocity refit paragraph (e = 0.0317 +- 0.0087, omega -89.9, "Most likely, the orbit is circular, and the apparently nonzero eccentricity is due to an unmodeled systematic effect"; 2026-12-19) | The nonzero eccentricity of WASP-12 b from radial velocities is probably spurious (a tidal-bulge signal at half the orbital period, after Arras et al. 2012) | ADR 0039 |
| 1912.01360 | Maciejewski et al. 2020, An apparently eccentric orbit of WASP-12 b as a radial velocity signature of planetary-induced tides | **id only** (title and authors checked against the arXiv API, 2026-12-19; body not read) | Same conclusion as Yee et al., on new HARPS-N velocities: not read for numbers | ADR 0039 |
| 2501.02272 | Baliwal et al. 2025, TOI-6038 A b | **raw**, the passages that mention priors (2026-12-19) | EXOFASTv2 global fit with stellar-model constraints; eccentric and circular fits compared by BIC and AIC | docs/priors-in-the-literature.md (second pass) |
| 2501.03803 | Thomas et al. 2025, TOI-5108 b and TOI-5786 b | **raw**, the fit set-up and the parameter table's notes (2026-12-19) | Gaussian prior on the stellar density from M* and R* with their error as the variance; circular fit adopted | same |
| 2501.09795 | Vowell et al. 2025, 11 new transiting brown dwarfs and very low mass stars | **raw**, the prior passages (2026-12-19) | EXOFASTv2; Gaussian priors on parallax and metallicity | same |
| 2502.00576 | Vach et al. 2025, a 16 Myr super-Neptune | **raw**, the limb-darkening and free-parameter passages (2026-12-19) | Gaussian limb-darkening priors from Claret 2017; i and sqrt(e)cos w, sqrt(e)sin w free | same |
| 2502.01249 | Balsalobre-Ruza et al. 2025, KOBE-1 | **raw**, the prior passages (2026-12-19) | uniform inclination allowing non-transiting values; Gaussian prior on the stellar radius | same |
| 2502.14472 | Rodrigues et al. 2025, TOI-512 | **raw**, the prior passage (2026-12-19) | stellar radius prior from the stellar analysis; LD fixed to LDTk values with Kipping's parametrisation | same |
| 2502.16087 | Lee et al. 2025, TOI-6324 b | **raw**, the transit-model passage (2026-12-19) | Gaussian stellar radius and density priors; e = 0 for an ultra-short period; b free, i derived | same |
| 2502.19940 | Barkaoui et al. 2025, TOI-6508 b | **raw**, the prior and transit-parameter passages (2026-12-19) | Gaussian priors on LD, M*, R*, Teff; the stellar density, b, depth, duration free | same |
| 2501.14355 | Armstrong et al. 2025, The NCORES Program (a mass survey) | **id only** (title and first author checked against the arXiv API 2026-12-20; judged from the abstract in the 2026-12-19 selection and dropped: radial-velocity-led) | Nothing: not read | `priors-in-the-literature` (the selection) |
| 2501.17272 | Ramirez Reyes et al. 2025, A closer look at LTT 9779b (ESPRESSO) | **id only** (checked against the arXiv API 2026-12-20; dropped from the 2026-12-19 selection as an atmosphere paper) | Nothing: not read | `priors-in-the-literature` (the selection) |
| 2502.09267 | Fitzpatrick et al. 2025, The EBLM project XIV (TESS light curves of eclipsing binaries) | **id only** (checked against the arXiv API 2026-12-20; dropped from the 2026-12-19 selection as eclipsing binaries) | Nothing: not read | `priors-in-the-literature` (the selection) |
| (no arXiv id printed for it) | Priyadarshi 2025, PhD thesis, University of Manchester, "Exoplanet demographics and characterisation through atmospheric transmission spectroscopy" (https://pure.manchester.ac.uk/ws/portalfiles/portal/1764700766/FULL_TEXT.PDF); Chapter 4 reproduces the TransitFit paper (Hayes et al. 2023), Chapter 5 its statistics, Chapter 6 a TTV method, Chapter 3 a demography paper (arXiv:2509.24401) | **agent**: eight Haiku subagents read it in eight page ranges (2026-12-19) and reported quoted passages with page numbers; **I checked against the extracted text: the dimensionality sentence (p. 118), the normalisation-degeneracy sentence (p. 116), the "advocate using TransitFit in coupled mode whenever feasible" sentence (p. 110), the 2.5 t14 cut (pp. 129, 134), the PDC_SAPFLUX statement (p. 128), and Tables B.1 and C.1 (pp. 251 and 252) in full**; every other number below is the agents' and unchecked | **Priors in the TransitFit authors' own cases (checked):** WASP-127 b (ground-based, heterogeneous): P Gaussian width 1e-3 P (0.00417807015), t0 width 0.007 d, a (AU) 0.0507 +- 0.02014, **i 87.88 +- 17.576 (exactly 20% of the value), truncated at 90**, Rp/R\* uniform 0.055 to 0.20 per filter (Table B.1, "widths are chosen to be conservative"); WASP-126 b (TESS, TTV analysis): P width 1e-3 P, t0 0.007, a 0.0459 AU +- 0.00365 (8%), **i 88.53 +- 0.917 (1%)**, e fixed 0, omega fixed 90, error-inflation fe LogUniform 1e-10 to 1 (Table C.1). Firefly's widths (t0 0.007 d, inclination 20% of the value, P 1e-3 P before ADR 0004) are those of the WASP-127 b table; for a TESS-only planet the authors themselves used 1% on the inclination. **Other:** coupled limb darkening is advocated and changes Rp/R\* by up to 8% (17% in depth) against independent fits (pp. 110, 203); TESS flux is PDC_SAPFLUX at 120 s, cut at 2.5 t14 around predicted transits (pp. 128-129, 134); the normalisation constant is fitted next to a polynomial with no 0-th order term because of their degeneracy (p. 116); more dimensions make nested sampling unstable (p. 118); the thesis lists as a limitation that polynomial baselines may not capture long-memory systematics and that the model's uncertainties are larger than the literature's (p. 206); the TESS-only WASP-12 b period derivative is -40.5 (+17.1/-10.1) ms/yr against about -30 in the literature (p. 187); a reference t0 near the middle of the data is suggested as a future test (p. 206). **UltraNest in TransitFit (read raw 2026-12-19, pp. 79, 179 to 180):** added "as an alternative nested sampling model, which was designed for non-Gaussian and multimodal inference" for "degenerate, and sometimes multimodal" posteriors, but "not directly used in the analyses presented here"; in the Chapter 3 demography retrieval it was "consistent with but slower than Dynesty" (no numbers). **Said nothing about** bounds on the normalisation constant, limits on the detrending coefficients, a stellar-density prior for a/R\*, shallow transits or failed fits, eccentricity in TransitFit, nlive, or the TESS quality mask; Chapter 2 on nested sampling says nothing on plateaus or needle modes; Chapter 3 and Appendix A are population demography, not transit fits | ADR 0040, docs/priors-in-the-literature.md |
| 2101.09675 | Buchner 2023 (Physics Reports), Nested Sampling Methods (review; arXiv id and title checked against the API 2026-12-19) | **raw** (PDF text, 33 pages; 2026-12-19): 4.3 termination, 4.4 complexity, 4.5.2 diagnostics (plateaus), 5.1.4 number of steps, 5.2 and 5.3 region and hybrid sampling, 6.2 varying live points, 7 and 8 the numerical experiment and summary; the rest skimmed by heading | Plateaus with tied likelihoods are a known problem and Fowlie, Handley and Su (2021) give a fix; a narrow spike smaller than V_i/N is likely missed; cost grows as d^2 to d^3; UltraNest combines MLFriends and an ellipsoid (good in low dimensions and multimodal) and offers auto-tuned step samplers; its author warns that cost rankings may reverse in high dimensions; **no comparison with dynesty on a problem like ours** | ADR 0041, ADR 0040 |
| 1312.2954 | Knutson et al. 2014, Friends of Hot Jupiters | **raw**, Table 7 (2026-12-10) | Eccentricity values (register rows) | ADR 0020; register |
| 1908.00014 | Wallack et al. 2019, Spitzer eclipses | **raw** (2026-12-10) | What it gave is recorded in ADR 0020 and the register | ADR 0020; register |
| 1105.3179 | Anderson et al. 2011, WASP-44 b, 45 b, 46 b | **raw** (2026-12-10) | What it gave is recorded in ADR 0020 | ADR 0020 |
| 1505.02814 | Van Eylen and Albrecht 2015 | **raw**, introduction (2026-12-10) | Density priors about 6.7% precise | ADR 0020, 0027 |
| 1306.4982 | Kipping 2013, Beta distribution for e | **agent** (the notes cite it for e = 0 as the short-period expectation); ADR 0020 says downloaded, not used | e = 0 as a population expectation | `literature-notes` |
| 1206.5798, 1907.09480 | Eastman et al. 2012 (EXOFAST), 2019 (EXOFASTv2) | **raw**, one passage on parameterisation only (2026-12-10) | Parameterisation | ADR 0020 |
| 0805.0238 | Carter et al. 2008, analytic transit observables | **id only**, downloaded, not used | None yet | ADR 0020 |
| 1001.2010 | Winn 2010, Transits and Occultations | **raw**, through ar5iv (ADR 0026) and the PDF text, Eqs. 7, 14, 19 and 30 (2026-12-16); ADR 0003 (earlier) said not read | Eq. 14: T_tot = (P/pi) asin[(R*/a) sqrt((1+k)^2 - b^2) / sin i] for a circular orbit; Eq. 7: b = a cos i / R*; Eq. 30 the stellar density from a/R*, "derived from Kepler's third law"; no paper recommends a prior width on i or a/R\* | ADR 0003, 0026, 0027, 0035 |
| 1603.08614 | Chen & Kipping 2017, Probabilistic Forecasting of the Masses and Radii of Other Worlds | **raw** (PDF text), abstract and Table 1 (2026-12-17) | Terran/Neptunian transition 2.04 +0.66 -0.59 M_earth, Neptunian/Jovian 0.414 +0.057 -0.065 M_Jup: the planet classes of the density figure | ADR 0036 |
| 1703.10375 | Fulton et al. 2017, California-Kepler Survey III, a gap in the radius distribution | **raw** (PDF text), abstract (2026-12-17) | Deficit of close-in planets at 1.5 to 2.0 R_earth: the radius rule when no mass is known | ADR 0036 |
| 1407.4457 | Rogers 2015, Most 1.6 Earth-radius planets are not rocky | **raw** (PDF text downloaded; only the abstract was relied on) (2026-12-17) | Context only, no rule taken | ADR 0036 |
| 1811.06020 | Shporer et al. 2019, TESS full orbital phase curve of the WASP-18b system | **raw**: the abstract (the arXiv API text, 2026-12-17); Table 2, Section 3.5 and the discussion of the results from the PDF text (2026-12-18) | Table 2: eclipse 341 (+17, -18) ppm, beaming 21.0 +- 4.5, atmospheric -174.4, ellipsoidal -190.5 ppm; transit Rp/R* 0.09716 (+0.00014, -0.00013), b 0.318, a/R* 3.562 +- 0.023, i 84.88 +- 0.33, depth 9439 ppm, with e 0.0091, omega 269 and limb darkening fixed. The independent fit of the same data that WASP-18 b is compared with | ADR 0037, ADR 0031 |
| 1805.00096 | Parmentier et al. 2018, ultra hot Jupiters, WASP-121b in context | **raw** (PDF text), conclusions only (2026-12-17) | Ultra hot Jupiters: dayside temperature above 2200 K (the top of the glow ramp) | ADR 0036 |
| astro-ph/0210216 | Sudarsky, Burrows & Hubeny 2003, Theoretical spectra and atmospheres of extrasolar giant planets | **raw** (PDF text), Introduction and Section 5.5 (2026-12-17) | The five classes: Class IV (alkali lines dominate the visible) above about 900 K, Class V "roasters" (silicate and iron clouds) with equilibrium temperatures above about 1400 K: the thresholds of the planet's temperature tint | ADR 0036 |
| 1307.3239 | Evans et al. 2013, The deep blue colour of HD 189733b | **id only** (arXiv API; abstract seen through a web search: albedo 0.40 +- 0.12 at 290 to 450 nm, below 0.12 at 450 to 570 nm) | Why a Class IV planet is drawn dark and blue; a single planet, not a rule | ADR 0036 |
| astro-ph/0206228 | Seager and Mallen-Ornelas 2002 | **raw** (2026-12-13) | For noisy data b is underestimated and the density overestimated; the b-k-density degeneracy; density priors 10 to 20% | ADR 0003, 0027 |
| 1710.07293 | Sandford and Kipping 2017, stellar densities from Kepler | **raw** (2026-12-13) | b uniform on [0, 2], grazing included; density precision about 5% | ADR 0026, 0027 |

## Ephemeris and timing
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 2511.14407 | Kokori et al. 2025, ExoClock IV | **raw**, Sections 2 and 3.1 (2026-12-13). *(The ADR reference table says "not read"; it was read.)* | Light curves up to the end of 2023 with literature mid-times, errors scaled by the residual RMS; so a fit of a planet TESS saw before 2024 uses a prior that already contains those curves | ADR 0025; `literature-notes` Sec. 4 |
| 2110.13863 | Kokori et al. 2021, ExoClock II | **agent** | A standard deviation "double what is expected from gaussian uncertainties" | ADR 0025 |
| 2202.03401 | Ivshina and Winn 2022, TESS timing | **agent** | Noise terms added to timing errors; the t0 SPEARNET uses for WASP-43 b | ADR 0025 |
| 0804.4475 | Winn et al. 2008, XO-3 b | **raw**, Eq. 2 (2026-12-07) | Definition of beta (red-noise factor) | ADR 0013, 0015 |

## Kepler, K2, CHEOPS and exposure time
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 1001.0268 | Koch et al. 2010, Kepler design | **raw**, passbands and cadences (2026-12-13) | Response above 5% only from 423 to 897 nm; long cadence 1765.80 s | ADR 0028 |
| 1402.5163 | Howell et al. 2014, K2 | **raw**, cadences and pointing | 30-minute and 1-minute cadences; roll drift corrected every 12 h | ADR 0028 |
| 1408.3853 | Vanderburg and Johnson 2014, K2SFF | **raw**, arclength section | Transits preserved (tested on 6.5 days) | ADR 0028 |
| 1603.09167 | Aigrain et al. 2016, K2SC | **raw** (2026-12-13) | "the pdc correction alone is not sufficient for K2" | ADR 0028; `mission='k2'` warning |
| 1607.00524 | Luger et al. 2016, EVEREST | **agent** | Transits preserved | ADR 0028 |
| 1203.1382 | Stumpe et al. 2012, Kepler PDC I | **agent** (ADR 0028 said not opened) | "preserving planet transits" | ADR 0028 |
| 1203.1383 | Smith et al. 2012, Kepler PDC II | **raw** (2026-12-13) | PDC-MAP; an empirical prior from the sample of fitted coefficients is the closest thing to a published bound on detrending | ADR 0028, 0030 |
| 1006.5680 | Kipping and Bakos 2010, TrES-2 b short cadence | **raw** (2026-12-13) | "Not recommended for scientific use" refers to the 2010 DR5 release, not the PDC-MAP products now used (retracted misreading) | `literature-notes` |
| 1001.0258 | Jenkins et al. 2010, Kepler pipeline | **id only** | None yet | ADR 0028 |
| 1004.3741 | Kipping 2010, binning is sinning | **raw**, Sections 2 and 3 (2026-12-13). *(ADR 0028 and the ADR reference table say "not read"; it was read.)* | Include the integration time in the model; choose the sub-samples so the model error is below the observational error (Eq. 33); overturned ADR 0028's first rule | ADR 0028; `supersample.py` |
| 2009.11633 | Benz et al. 2020, CHEOPS mission | **raw**, partly, with the KELT-11 b analysis (2026-12-13) | 101 exposures in a narrow roll-angle range removed for moonlight; roll-angle terms n = 1, 2, 3; a Gaussian process for granulation | ADR 0028 |
| 2111.08828 | Maxted et al. 2021, pycheops | **raw**, Sections 2.1, 2.4, 2.5, 2.7, 2.9 | Roll-angle terms "can be ignored if the trends ... are weak"; glint spline; three apertures; mean wavelength 787 +- 126 nm | ADR 0028 |
| 2201.03328 | Barros et al. 2022, WASP-103 b CHEOPS | **agent** | Error underestimate 1.2 to 1.3; strong roll-angle trends for this planet | ADR 0028 |
| 2506.20432 | Garai et al. 2025, KELT-7 b | **agent** | Per-band Rp/R\* and LD with shared geometry in joint TESS and CHEOPS fits | ADR 0028 |
| 2301.08162 | Oddo et al. 2023, small planets TESS and CHEOPS | **agent** | Cited in ADR 0028; what it gave is recorded there | ADR 0028 |

## Limb darkening, systematics, noise
| arXiv | Paper | Read | What it gave us | Recorded in |
|---|---|---|---|---|
| 2203.05661 | Patel and Espinoza 2022, empirical LD from TESS | **raw** (2026-12-13) | Empirical minus PHOENIX offsets of about -0.1 (u1) and +0.2 (u2) in TESS; no paper justifies a multiplier of 10 | ADR 0031 (test H); `literature-notes` |
| 1503.07020 | Espinoza and Jordan 2015, LD biases | **agent** | Fixed LD can bias Rp/R\* by up to 3% | `literature-notes` |
| 1109.3251 | Gibson et al. 2012, Gaussian-process systematics | **agent** | No bound on detrending coefficients stated | ADR 0030 |

## Data and code records (not papers)
| Record | What it holds | Read | What it gave us |
|---|---|---|---|
| Zenodo 10.5281/zenodo.10161743 (Carter and May, CC-BY-4.0), companion to arXiv:2407.13893 | One 1.74 GB zip: `2_WHITE_LIGHT_CURVES/priors-and-posteriors/` holds `lc.dat` (12,189 points, 14 curves), `priors.dat`, `posteriors.dat`, `rvs.dat`, a README and the 1.3 GB dynesty samples | **raw**: the zip's member list by HTTP range requests, and the five small files (2026-12-15); the samples and the notebook not opened | Carter's exact priors and posteriors (register `carz_*`) and the curves themselves, so the fit engine can be tested on the same data (ADR 0031, test J1) |

## Not on arXiv, or not found
Lucy and Sweeney 1971 (the 2.45 sigma rule; **not read**, quoted through Bonomo and Hartman). Bakos et al. (HAT-P-10 b
discovery, the values SPEARNET centres its WASP-11 b priors on): **not read**. Bourque et al. (ExoCTK) and Grant and
Wakeford (ExoTiC-LD), the stated basis of the x10 of Hayes et al.: **not searched**. Espinoza 2018 (joint sampling of
impact parameters and limb darkening): **not found**. Any TESS PDCSAP paper giving the size of residual trends on hour
timescales: **not found**. The pycheops source and the CHEOPS Observers Manual: **not read**. The Eureka!, tshirt and dynesty
papers: **not read**. Firefly itself has no paper, and none citing it was found.
