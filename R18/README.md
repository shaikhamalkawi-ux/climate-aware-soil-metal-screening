# 131p2 Env — R18 practitioner workflow
**Ghassan Malkawi** | Robust and sequential decision certificates for multi-metal soil assay selection.

- [Open the local-input planner](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/R18/).
- `index.html` is self-contained (no input uploads); use a value-only CSV or first XLSX sheet, or the synthetic and real magnetic-only examples.
- `examples.json`: independent replay of German (GEMAS) and Hatch Point (USGS, Utah) aggregate results. Forecast box scores are separate from measured hindsight scores.
- `hatch_magnetic_demo.csv`: 20 public-domain numeric susceptibility measurements, filtered from the source, with new pseudonymous IDs and no chemistry or coordinates. Source: USGS Open-File Report 2009-1219, https://doi.org/10.3133/ofr20091219. GEMAS aggregate source: Geological Survey Ireland, https://data.gov.ie/dataset/gsi-gemas-european-geochemical-data (CC BY 4.0). No raw GEMAS or WorldClim data included.
- `synthetic_demo.csv`: fictional interval inputs illustrating a conditional switch.
- `closure_summary.json`: frozen R17 numeric closure summary; 648/648 within 0.001 percentage points, not a claim of symbolic global optimum.
- `reproduction/`: unchanged original R15–R17 numerical refinement/verification algorithms and R18 replay script. Preserve relative paths and supply the controlled archives to run the historical computations; this code-only release does not recreate the private inputs. See the R17 controlled START_HERE for exact commands. The browser planner runs immediately with user inputs, is not the exact optimizer, and cannot validate interval calibration. No chemistry, forecast records, original specimen IDs, or restricted-source workbook is included.

Previous R14 sequential audit remains at [R14](../R14/). No claims of prospective cost savings, regulatory classification, or justified field stops.
