# Example notebooks

They run from a copy of the repository without installing ETkit itself (`pip install -e .[examples]` gets the other packages). Each has one
**"Your choices"** cell for station, period, methods and parameters, interactive figures, and most have exercises.

| notebook | topic |
|:--|:--|
| [00](00_explore.ipynb) | **interactive:** choose station, methods and soil state from menus |
| [01](01_example_zamg.ipynb) | first PET: one station, three method families, driver sensitivity |
| [02](02_example_zamg_netcdf.ipynb) | PET on a grid (INCA NetCDF), maps and point check |
| [03](03_example_knmi.ipynb) | reproducing KNMI's Makkink |
| [04](04_example_coagmet.ipynb) | FAO-56 vs an operational network (CoAgMET) |
| [05](05_example_calibration.ipynb) | calibration by hand and with `et.PET.fit`, split-sample test |
| [06](06_worked_examples_McMahon_etal_2013.ipynb) | step-by-step worked examples (McMahon et al. 2013, incl. Morton CRAE) |
| [07](07_example_climate_change.ipynb) | warming and the CO₂ effect on PET |
| [08](08_crop_coefficient.ipynb) | crop coefficients, dual Kc with irrigation and water stress |
| [09](09_CMIP6_data.ipynb) | PET from a climate projection: which methods are possible |
| [10](10_example_paper.ipynb) | reproducing the pyet paper (benchmark, Europe grid, hindcast, projections) |
| [11](11_etkit_demo_dwd.ipynb) | all ETkit methods at a DWD station; evaluation at daily and annual scale and their integration; driver importance; ICOS DE-Tha; driver importance and interactions per time scale for all models; scale transition from half-hours to seasons at ICOS DE-Tha and DE-RuS |
| [12](12_drought_indices_and_et.ipynb) | drought indices and the ET model inside them: SPEI/scPDSI with 9 PET methods (DWD Dresden-Klotzsche 1991–2026), Palmer's internal ET and storage, ESI, combined indicators (CDI, MSDI); checked against measured soil water and eddy-covariance ET at ICOS DE-Tha |
| [13](13_ecophysiological_et_icos.ipynb) | ET from vegetation physiology and surface temperature at ICOS DE-Tha: PT-JPL, PT-JPL-SM, MOD16, Tan et al. (2023), STIC, TSEB-PT; fAPAR from PAR sensors, half-hourly models aggregated, calibrated vs uncalibrated |
| [14](14_comparing_methods.ipynb) | which methods and data say the same, what each uses, what they know about measured ET; then: does it depend on the station? |

01–10 started from pyet's examples and were rewritten; the others are new. 11 and 13 use ICOS files that you download yourself after accepting the licence, see
[Data](../data.md#licences-and-citations).
