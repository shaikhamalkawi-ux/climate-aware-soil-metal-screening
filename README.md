# R05 — Country-held-out soil assay portfolio audit

[Latest release R05](R05/README.md) · [Live explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/) · [R04 explorer](R04/index.html). Four withheld countries, 680 held-out source sites, 12 budgets, 324 chemical envelopes, 648 independently replayed witnesses and a separate pre-collection NOAA station wind audit. R05 provides both favorable and adverse results; it is not a pollution or exposure prediction. R01–R04 preserved.

---

# R04: All-optimal and near-optimal chemical retention bounds

[Latest release: R04](R04/README.md) — independent Yunfu and Louisiana workbooks, integer proxy thresholds, 120 primary target-budget cells, 480 witness extrema and 516,979 independently enumerated candidate sets. [Live explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/). All earlier releases preserved.

---

# Current release: R03 — independent GEMAS Portugal / three climate products

[Explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/) · [R03 methods, code and exact matched data](R03/README.md) · [R02 explorer](r02/index.html) · [R01 explorer](r01/index.html). R03 extends the Jordan case with documented WGS84 coordinates for 36 agricultural sites and 40,320 climate months; 24 sites share three products. Conference manuscript in author review.

---

# Current release: R02 — cross-product and geographic audit

[Open R02 explorer](r02/index.html) · [R02 code, inputs, results and attribution](R02/README.md) · [R01 explorer](r01/index.html). Two soil archives, two climate products, 900 chemical retention outcomes, 20 origin sensitivities. The new conference manuscript is under author review.

---

# Climate-Aware Soil-Metal Screening
Exploratory research software (R01, December 2026). This repository evaluates climate-informed **fixed-budget assay prioritization**, not the prediction of current soil concentrations. The regional daily climate series has 12,784 dates (1991–2025) and is linked to 32 historic Mafraq, Jordan soil records. Chemistry is used only for retrospective evaluation, never to choose records.

## Reproduce
```bash
python -m pip install -r requirements.txt
python fetch_soil.py
python fetch_climate.py
python analyze.py
python ablation.py
python build_app.py
```
Open `index.html` locally or use the GitHub Pages deployment (when available). Full raw API responses and climate source hashes are written to `data/`. The original soil workbook is fetched from its original public repository, rather than re-licensed here.

## Decision logic
- Fixed reference origin: mean of the five archived zero-distance coordinates; not a surveyed emission source.
- Directional exposure proxy: daily wind speed squared × (1 − regional surface soil wetness) × positive cosine of downwind alignment, averaged by climate regime, then divided by 1 + distance / median nonzero distance. Zero-distance rows use isotropic average alignment.
- Midrank normalization; hybrid proxy = equal magnetic and climate-exposure ranks. Climate periods 1991–2005 and 2011–2025, each with four seasonal scenarios; 2006–2010 retained in the downloaded archive.
- A binary cardinality-constrained maximin solver selects a single set maximizing the smallest scenario-normalized proxy utility. Numerical optimizer tolerance, not exact rational certification.
- Compare against XLF, proximity, equal-weight XLF + proximity ablation, climate-only and annual hybrids for budgets 4,8,12,16; same-budget uniform expected chemical retention. Fixed canonical tie-break by record identifier for simple rankings; report cutoff envelopes separately. Robust selection is the returned optimizer solution only.
- 756 principal element-target-budget-rule comparisons plus 108 matched non-climate ablation comparisons, 27 chemistry targets, 8 climate scenarios. Cd and Cr have archival flags; report unflagged 7-element summaries alongside complete results. No climate-chemistry causal or predictive claim, no fresh soil samples, no temporal field validation.

## Source attribution
Al-Momani et al., *Quantifying Chemical-Target-Dependent Reversals in Magnetic Versus Proximity Soil-Metal Screening*, Environments 13(11), 627 (2026), [DOI](https://doi.org/10.3390/environments13110627). Authorized public dataset: [original repository](https://github.com/shaikhamalkawi-ux/iron-factory-copper-screening); workbook SHA-256 1f403f49d399643455cffaad47d4445dee8acfba40ca14b6452283bd9e7e6b8b. Original source rights apply.

Meteorology: [NASA POWER Daily API](https://power.larc.nasa.gov/docs/services/api/temporal/daily/), POWER Data Access Viewer/API, underlying MERRA-2. Parameters and exact URLs are recorded by the fetch script. Regional meteorology is reanalysis, not local station or new soil measurements.

New code is available under CC0 1.0; third-party data and prior study materials retain original rights and attribution. The draft conference manuscript is not distributed in this repository.

