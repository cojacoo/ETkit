# Science notes

Running record of the science behind ETkit: which sources each module draws on, which
choices we made, and what was checked against what. BibTeX entries live in
`docs/references.bib`. Keys are given in [brackets].

## Sources surveyed (2026-11-27)

- **pyet 1.5.0** [vremec_pyet_2024]: 21 PET methods (combination, radiation, temperature); the fork base.
- **PyETo** (woodcrafty/PyETo): FAO-56 PM, Hargreaves, Thornthwaite. Only Thornthwaite is missing from pyet.
- **MARRMoT flux files** [knoben_modular_2019, trotter_marrmot_2022]: 23 conceptual soil-moisture stress
  functions `evap_1..23` for actual ET.
- **Burns et al. 2026** (HESS 30, 4509–4528, doi:10.5194/hess-30-4509-2026): 15 of the 23 MARRMoT AET
  functions tested in GR4J, SIMHYD and VIC at 7 OzFlux catchments. `evap_19` performs best overall.
  Their taxonomy: linear / threshold / non-linear / multi-component / rate-limited.
- **GERICS "Vergleichendes Lexikon Verdunstung"** (Climate Service Center Germany, as of 31.07.2012):
  descriptions, validity notes and coefficient tables for PET, special cases, ETact and soil
  evaporation. The formulas on the site are images, so implementations follow the original papers.
