# R08 — Soil assay decision audit
Ghassan Malkawi | Author-review research software, 26 December 2026.
R08 freezes the R07 benchmark and adds independent-source field evidence, exact submodular permutation-cut tightening, and an exact formulation of the conditional worst-target retention difference. Numerical gaps remain; the app does not certify soil safety, future coverage, or superior deployment decisions.

[Interactive application](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/) • [Preserved R07 app](https://shaikhamalkawi-ux.github.io/climate-aware-soil-metal-screening/R07/) 

New public aggregate sources (CC BY 4.0; attribution required):
- Sudarningsih et al. (2025), *Application of Magnetic Measurements for the Characterization of Topsoil Pollution in Industrial Environments*, DOI 10.48084/etasr.13459; Table I. 30 points, six groups, 5–15 cm.
- Orosun et al. (2020), *Magnetic susceptibility measurement and heavy metal pollution at an automobile station in Ilorin, North-Central Nigeria*, DOI 10.1088/2515-7620/ab636a. 31 paired topsoil samples, numerical depth unreported; 26 station-only is an overlapping subset.
- Jabłońska-Czapla et al. (2024), *Application of soil magnetometry and geochemical methods to investigate soil contamination with antimony*, DOI 10.1007/s10653-024-02086-0. 24 selected data points, stress only.
No controlled raw chemistry, record-level predictions, witnesses, private source files or sample coordinates are published. Prior public aggregates are inherited unchanged except tighter family brackets. The public mathematical test script uses only synthetic examples. Full replay requires the authorized private archive; it is not publicly distributed. Original code is CC0; third-party data and source publications retain their respective licenses.

## Reproduce
Install the R06/R07 environment requirements, then run `python R08/code/tighten.py --math-only` and `python R08/code/worst_target.py --math-only`. `node R08/code/test_app.js R08/index.html` exercises public dashboard selections. Full numerical replay requires R06/R07/R08 author-review package; prior release is retained and not silently rewritten. The app contains only source-level aggregate values. R08 factual results are retrospective, not prospective validation.
