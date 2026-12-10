# Checks: what has been tested against what

Run the tests with `pip install -e .[test]` and `pytest`. Details of every check are in the [scientific log](science.md).

| what | against | result |
|:--|:--|:--|
| PET methods of pyet | FAO-56, McMahon et al. (2013), Schrödter (1985), R package Evapotranspiration | pyet's own tests (`test_fao56`, `test_alternative`, `test_rpackage`) pass |
| Morton CRAE | worked example of McMahon et al. (2013) | reproduced; the CRWE example is not reproducible |
| Haude (daily) | DWD's operational Haude PET | +2 % (KGE 0.95) in years not used for the fit |
| FAO-56, buckets | DWD AMBAV (model output) | notebook 11 |
| scPDSI, PDSI | R package scPDSI 0.1.3 | r = 0.996; PDSI identical to 1e-6 |
| two-source model TSEB-PT | pyTSEB, version of Renner et al. | r ≥ 0.985 |
| STIC | result table of STIC-JPL | r = 0.85 |
| Feature importance, mutual information, gate, phase lag | synthetic data with a known answer | tests |
| Daily methods, vegetation and thermal models | eddy-covariance ET at up to five stations | notebooks 11–14; they are *evaluated*, not confirmed |

## Not checked

- The combined drought indicator (`compute_cdi`) follows the factsheet; it has not been compared with the European Drought
  Observatory's maps.
- The region of the original calibration in the registry is from review papers, not from each original paper.
- Coefficients from secondary sources: Feddes (as in SWAP), Granger-Gray (1989), Kuzmin (wind height), `shokri_or` (prefactor read from
  a figure). The docstrings say so.
- PT-JPL, MOD16 and the optimality model have been run at one station only.
