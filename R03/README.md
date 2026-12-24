# R03 — independent coordinate-verified Portuguese soil-metal screening

**Research release 2026-12-25.** Conference draft under author review, not yet published/submitted. Parent article: [Al-Momani et al., Environments 13(11), 627 (2026)](https://doi.org/10.3390/environments13110627). [Live explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/). Earlier R02 Jordan analysis remains in the same repository.

## Reproduce
From the R03 directory:
```sh
python -m pip install -r requirements.txt
python -m zipfile -e data/portugal_monthly.zip data
python analyze_r03.py
python verify_r03.py
python build_app_r03.py
python build_figures_r03.py
```
Create a `figures/` directory first if needed. The portal uses the generated `index_r03.html`. The data ZIP contains exact harmonized monthly inputs. The optional raw provenance route is `extract_gemas.py` (after downloading the GSI ZIP into data/gemas_source.zip), `fetch_monthly_climate.py`, `harmonize_climate.py`, `fetch_terraclimate.py`, `add_terraclimate.py`. Rate limits/provider revisions may prevent identical fresh acquisition; the frozen monthly file is the reproducible input. No false completeness claim. The raw GSI and provider snapshots are archived with the authors' supplement, not re-licensed by this release.

## Cohorts and results
- All 36 agricultural samples in the official GSI GEMAS AR/XRF Portugal layer, WGS84 point coordinates cross-checked against source DBF, 36 unique IDs, 9 shared elements plus secondary As. Primary magnetic field SUSCEPTIBI and secondary SUSCEPTI_1 are used as archived; units/frequency calibration are not inferred. Negative magnetic value and repeat Cd values retained.
- 1991–2025: POWER 36×420 and TerraClimate 36×420 months; ERA5-Seamless 24×420 months (=306,816 source daily records). Three batches unavailable (12 sites). Union 40,320 unique site–product months. Full 36-site two-product and shared 24-site three-product frames overlap; no missing value imputation. TerraClimate v1.1 includes ERA5 anomalies, so three products are not independent physical observations.
- Climate index: calendar-day-weighted monthly wind²/(1 + precipitation rate/1 mm per day). Equal-weight midranks with magnetic field, chemistry-blind; no asserted emissions origin, directional transport, or proximity. Early 1991–2005 and recent 2011–2025, four seasonal month groups, 16 or 24 scenarios. Temperature is contextual only.
- At 25% budget: 36-site magnetic vs joint proxy = 89.90% vs 98.45%; mean nine-element historical retention = 83.92% vs 74.88%. 24-site magnetic vs joint proxy = 93.42% vs 97.81%; chemical = 72.49% vs 61.20%. ALL nine common elemental targets favor magnetic at these budgets. At matched k=9, seven favor returned joint and two magnetic. No claim of chemical superiority, causal attribution, current contamination, or validated dispersion.
- 920 chemical outcomes (including As), 92 proxy outcomes, 40 sensitivity optimizations, two exhaustive cross-checks (379,016 sets). `results_r03/independent_replay.json` verifies the fixed result ledger. Solver certification limited to numeric tolerance; returned joint solution only for chemistry, all magnetic cutoff ties evaluated.

## Data attribution and licenses
- Geological Survey Ireland / GEMAS project, [GEMAS European geochemical data](https://data.gov.ie/dataset/gsi-gemas-european-geochemical-data), CC BY 4.0. Derived Portuguese subset; unaltered archived chemistry and magnetic columns, added WGS84 coordinates read from geometry. Full source ZIP URL: https://gsi.geodata.gov.ie/downloads/Geochemistry/Data/IE_GSI_GEMAS_Geochemistry_Agricultural_Grazing_Land_Soil_EU_WGS84.zip ; frozen SHA-256 5d12bc896f2899ed405d1f41bec7a6648febb5d5ffc5de9ab9da8db14786f9b4. Official file was temporarily unavailable; this is the identical previously archived public ZIP. Cite Négrel et al. (2015), DOI 10.1016/j.chemgeo.2014.12.004.
- NASA POWER monthly API / MERRA-2: https://power.larc.nasa.gov/ ; source request parameters and hashes recorded in data/climate_provenance.json. Cite Gelaro et al. (2017), DOI 10.1175/JCLI-D-16-0758.1.
- Open-Meteo historical weather API, ERA5-Seamless (ERA5 wind/precipitation, ERA5-Land temperature), https://open-meteo.com/en/docs/historical-weather-api ; attribution to Open-Meteo and ECMWF/Copernicus; source terms apply. Hersbach et al. (2020), DOI 10.1002/qj.3803; Muñoz-Sabater et al. (2021), DOI 10.5194/essd-13-4349-2021.
- TerraClimate v1.1, https://www.climatologylab.org/terraclimate.html ; Abatzoglou et al. (2018), DOI 10.1038/sdata.2017.191; version-specific metadata and exact subset URLs/hashes at data/terra/provenance.json. Monthly tmean midpoint of tmax/tmin, ppt divided by days, packed scale/offset decoded, nearest grid centre.
- Newly written code CC0 1.0. Data retain original license/attribution; no claim of CC0 over third-party data. No private research archive is included.

## Output dictionary
`portugal_sites.csv`: documented sample IDs, coordinates, archived chemical/magnetic fields. `climate_site_ledger.csv`: grid coordinates and raw file hashes. `portugal_monthly.csv`: normalized temperature C, wind m/s, rainfall mm/day, month length. `scenario_scores.csv`: rank proxy and physical heuristic by site and scenario. `selections.csv`: complete selected site lists. `proxy_transfer.csv`: worst scenario utility and per-product minima. `chemical_retention.csv`: fixed-list retention, tie envelopes and uniform expectation. `chemical_summary.csv`: nine-element aggregation. `joint_vs_magnetic.csv`: signed target outcomes and cutoff comparison. `set_overlap.csv`, `sensitivity.csv`, `climate_site_windows.csv`, `exhaustive_checks.csv`, `qa.json`, `independent_replay.json`: audit evidence.
