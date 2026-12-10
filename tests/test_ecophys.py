"""PT-JPL, PT-JPL-SM and the optimality ET model of Tan et al. (2023)."""

import numpy as np
import pandas as pd
import pytest

import etkit as et
from etkit.aet import optimality as opt

IDX = pd.date_range("2022-01-01", "2022-12-31")
DOY = IDX.dayofyear.values


def summer_forcing():
    s = np.sin(2 * np.pi * (DOY - 110) / 365)
    return pd.DataFrame(dict(tmean=10 + 9 * s, tmax=15 + 10 * s, rh=78 - 8 * s, rn=6 + 7 * s, g=0.0,
                             fapar=0.85 + 0.05 * s, swc=15 + 5 * np.cos(2 * np.pi * DOY / 365),
                             wind=2.0, ppfd=22 + 18 * s, co2=420.0), index=IDX)


def test_chi_hand_value_at_25c():
    # at 25 °C the Arrhenius terms equal their 25 °C values (Tan et al. 2023, A1–A3)
    chi, gstar, ca = opt.pmodel_chi(25.0, 1.0, 400.0, 101.325)
    k = 40.41 * (1 + 0.20946 * 101325 / 27480)
    eta = np.exp(580 * (1 / (298.15 - 138) - 1 / 160))
    xi = np.sqrt(146 * (k + 4.22) / (1.6 * eta))
    assert gstar == pytest.approx(4.22) and ca == pytest.approx(40.53)
    assert chi == pytest.approx(4.22 / 40.53 + (1 - 4.22 / 40.53) * xi / (xi + np.sqrt(1000)))
    assert 0.6 < chi < 0.8


def test_soil_beta():
    assert opt.soil_beta(0.0, et_pet=1.0) == pytest.approx(0.733)
    assert opt.soil_beta(0.6) == 1 and opt.soil_beta(0.9) == 1


def test_pt_jpl_components_and_bounds():
    X = summer_forcing()
    r = et.aet.pt_jpl(X.tmean, X.rh, X.rn, X.fapar, tmax=X.tmax, full=True)
    assert np.allclose(r.ET, r[["T", "Es", "Ei"]].sum(axis=1))
    assert (r.ET <= r.PET.clip(lower=0) + 1e-9).all()        # all constraints are <= 1
    assert np.allclose(et.aet.pt_jpl(X.tmean, X.rh, X.rn, X.fapar, tmax=X.tmax, alpha=0.63),
                       r.ET / 2)                                 # alpha scales all terms


def test_pt_jpl_sm_dry_soil_reduces_et():
    X = summer_forcing()
    wet = et.aet.pt_jpl_sm(X.tmean, X.rh, X.rn, X.fapar, X.swc, field_capacity=25, wilting_point=5)
    dry = et.aet.pt_jpl_sm(X.tmean, X.rh, X.rn, X.fapar, X.swc * 0 + 6, field_capacity=25, wilting_point=5)
    assert dry.sum() < wet.sum()


def test_tan2023_runs_and_is_plausible():
    X = summer_forcing().resample("W").mean()
    r = et.aet.tan2023(X.tmean, X.rh, X.rn, X.wind, X.fapar, X.ppfd, X.co2, X.swc, full=True)
    assert r.ET.notna().all() and (r.ET >= r["T"] - 1e-12).all()
    summer = r[r.index.month.isin([6, 7])]
    assert 4 < summer.GPP.mean() < 15 and 1 < summer.ET.mean() < 5
    assert et.registry.get("tan2023").timestep == "weekly"


def test_pm_jpl_components_and_ramps():
    X = summer_forcing()
    r = et.aet.pm_jpl(X.tmean, X.tmean - 5, X.rh, X.rn, X.fapar, full=True)
    assert (r.ET <= r[["T", "Ei", "Es"]].sum(axis=1) + 1e-9).all()   # capped at Rn
    cold = et.aet.pm_jpl(X.tmean, X.tmean * 0 - 10, X.rh, X.rn, X.fapar, full=True)
    assert cold["T"].sum() < 0.2 * r["T"].sum()             # stomata shut, cuticular flux remains
    assert set(et.aet.mod16.BIOMES) >= {"ENF", "DBF", "GRA", "CRO"}


def test_surface_temperature_inverts_stefan_boltzmann():
    ts = 25.0
    lw_in = 350.0
    lw_out = 0.98 * 5.67e-8 * (ts + 273.15) ** 4 + 0.02 * lw_in
    assert et.aet.surface_temperature(lw_out, lw_in) == pytest.approx(ts)


def test_stic_wet_vs_dry_surface():
    idx = pd.date_range("2022-07-01 12:00", periods=2, freq="30min")
    ta, rh, rn = pd.Series(25.0, idx), pd.Series(50.0, idx), pd.Series(500 * 0.0864, idx)
    wet = et.aet.stic(pd.Series(24.0, idx), ta, rh, rn, full=True)   # cool surface: wet
    dry = et.aet.stic(pd.Series(35.0, idx), ta, rh, rn, full=True)   # hot surface: dry
    assert (wet.M > dry.M).all() and (wet.ET > dry.ET).all()
    assert (dry.EF < wet.EF).all()


def test_tseb_pt_closes_energy_and_responds_to_tsurf():
    idx = pd.date_range("2022-07-01 12:00", periods=3, freq="30min")
    ta, rh, u, rn = (pd.Series(v, idx) for v in (25.0, 50.0, 3.0, 500 * 0.0864))
    r = [et.aet.tseb_pt(pd.Series(t, idx), ta, rh, u, rn, 3.0, canopy_height=1.0, wind_height=3.0, full=True)
         for t in (26.0, 32.0)]
    assert (r[0].ET > r[1].ET).all()                             # hotter surface -> less ET
    assert ((r[1]["T"] + r[1].Es) <= 500 * 0.0864 / 2.44 + 1e-9).all()


def test_tseb_pt_against_reference_code():
    # pyTSEB fork of Renner et al. (2019), github.com/ClaireBrenner/pyTSEB_Renner_et_al2018, same net radiation [W m-2]
    idx = pd.date_range("2022-07-01 10:00", periods=5, freq="30min")
    c = lambda v: pd.Series(v, idx, dtype=float)
    out = et.aet.tseb_pt(c([26, 30, 34, 38, 28]), c(25), c(50), c([3, 3, 3, 3, 1]), c(500 * 0.0864), 2.0, 0.5, 3.0, pressure=c(100))
    le = out * (2.501 - 2.361e-3 * 25) / 0.0864
    assert np.allclose(le, [402.4, 327.3, 195.8, 0.0, 385.5], atol=8)


def test_catalogue_and_info(capsys):
    cat = et.catalogue()
    assert {"inputs", "timestep", "params", "returns"} <= set(cat.columns)
    assert "tsurf" in cat.loc["stic", "inputs"] and "half-hourly" in cat.loc["stic", "timestep"]
    assert "stic" in et.catalogue(timestep="half-hourly").index
    assert "pm_fao56" in et.catalogue(needs={"tmean", "wind", "rs", "rh", "elevation", "lat"}).index
    et.info("pt_jpl")
    assert "fapar" in capsys.readouterr().out
