# Soil assay decision audit — versioned releases

## Latest: R18 practitioner workflow
- [Interactive CSV/Excel planner](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/R18/) (local input processing).
- [R18 code, real worked-example aggregates and R17 numerical closure summary](R18/README.md). All 648 robust concentration objectives close within the numerical tolerance of 0.001 pp; no new R18 optimization claims. Restricted data are excluded.
- [R14 sequential audit](R14/): finite-inventory randomized stopping and assay selection.

## Earlier R10 release (historical metrics)
Research audit, 26 December 2026. The 20 USGS specimens remain in the analysis, but 3 of 6 source location groups lack any chemically complete surface specimen. No population representativeness is claimed.

* Same-threshold refinement: 187/648 robust closures versus 161 previously; 163 improved, 461 still open. Mean gap 6.0772 → 5.7082 pp; maximum 45.4158 pp unchanged. Nominal 648/648 retained; all 1,296 witnesses independently checked.
* Serial fixed elapsed horizon 1.00 s, 24 jobs/method: cut-only 7.26 pp, hybrid 8.75 pp, compact 13.78 pp. Late outputs retain initial bracket. This is not a universal solver ranking.
* Pilot-scaled coverage sensitivity: 504 comparison rows, 126 leakage checks, no certified strict switch and no uniform coverage improvement. The original global score remains baseline.
* Original code and permission-cleared aggregates only. Raw controlled source files, specimen IDs/lists, and raw WorldClim layers or values are not publicly redistributed. GEMAS and USGS source links and source attribution are in the manuscript and author-review reproduction ledger.

The versioned application is an interpretation dashboard, not regulatory or field-safety certification. R09 remains archived. The R10 Python code uses the prior source modules and frozen author-review evidence; the independent data-free proof checks need numpy/scipy and earlier worst-target module. `node R10/code/test_app.js R10/index.html` checks interaction states.
