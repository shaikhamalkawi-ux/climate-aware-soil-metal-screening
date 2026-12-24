# Climate-aware soil-metal screening — R02

Public reproducibility release (2026-12-25). [Explorer](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/) · [Published parent](https://doi.org/10.3390/environments13110627) · [R01 explorer](../r01/index.html).

## Evidence and result scope
Two geographical archives: 32 Mafraq point-source soil measurements and 43 complete paired magnetic records from 44 Amman–Airport roadside samples. Distinct chemistry operational targets are not pooled. The latter is an external policy benchmark, not independent directional climate validation: archive coordinate strings and side orientation do not establish usable bearings. The two archives share some investigators. Cadmium and chromium flags in Mafraq and cadmium in Amman remain visible, excluded only from primary chemical averages.

Two regional climate products (12,784 daily dates each, 1991–2025): NASA POWER/MERRA-2 and Open-Meteo ERA5-Seamless (ERA5 winds/precipitation, ERA5-Land land variables). 16 wind-only product/season/window scenarios, matched equal-rank magnetic/proximity ablation, joint and single-product optimizers, wetness-rank sensitivity, 20 origin sensitivities, and 900 historical retention outcomes. Reanalysis models are not independent local measurements. Precipitation change differs in sign across products; robust proxy utility is not chemical recovery. No concentration history or climate attribution.

## Reproduce
Python 3 with requirements.txt. From R02:
```sh
python -m pip install -r requirements.txt
python fetch_soil.py
python -c "import zipfile; [zipfile.ZipFile(x).extractall('.') for x in ('POWER_data.zip','ERA5_data.zip')]"
python analyze_r02.py
python verify_r02.py
python build_app_r02.py
python build_figures_r02.py
```
The two ZIPs hold both complete daily CSVs and original JSON snapshots with request metadata and hashes. The source code retains original R01 functions. For a fresh acquisition (provider revisions may differ), use fetch_climate.py and fetch_era.py. Exact Amman archive is included with its original CC BY 4.0 attribution, not relicensed; original Mafraq workbook is fetched from its public source. R02 outputs are in results_r02/. No private manuscript or restricted source material is included.
Independent arithmetic replay checks 900 chemical retention rows, 28 proxy comparisons and 144 preference intervals: 2,316 numeric checks. See results_r02/independent_verification.json. This is not independent MILP optimization or field validation.

## Attribution and licensing
- Mafraq: Al-Momani et al., Environments 13, 627 (2026), DOI 10.3390/environments13110627. Public original workbook, SHA-256 1f403f49d399643455cffaad47d4445dee8acfba40ca14b6452283bd9e7e6b8b; see fetch_soil.py.
- Amman: Al-Momani, Lataifeh, Al-Gharram, [campaign paper](https://jjp.yu.edu.jo/index.php/jjp/article/view/520); [public reproducibility archive](https://doi.org/10.5281/zenodo.22973207), source table [Source_Reconstructed_Master_44.csv](https://github.com/shaikhamalkawi-ux/amman-airport-magnetic-screening/blob/main/endpoint_extension/Source_Reconstructed_Master_44.csv); preserved bytes SHA-256 e1804049d7e2819e8b1228eb55db81524caaa18cb6d4745000c20d3ce609d105. Authors' original public data CC BY 4.0 under source terms.
- NASA POWER/MERRA-2: NASA POWER Project, NASA Langley Research Center; [Daily API](https://power.larc.nasa.gov/docs/services/api/temporal/daily/); Gelaro et al., DOI 10.1175/JCLI-D-16-0758.1.
- ECMWF/Copernicus Climate Change Service (C3S), ERA5 DOI 10.1002/qj.3803 and ERA5-Land DOI 10.5194/essd-13-4349-2021, via [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api), CC BY 4.0; source terms apply.
- Project-created code is CC0; source data retain their original ownership and license. Derived outputs retain source attribution. No blanket relicensing.
