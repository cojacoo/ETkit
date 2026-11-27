# %% [markdown]
# # 05 Calibrating simple PET methods against a reference
#
# **Data:** KNMI De Bilt, daily, 1980–2019 (as in notebook 03).
#
# **Question.** Simple methods (Romanenko, Abtew, Hargreaves, …) need few inputs but were calibrated
# somewhere else. Can one fitted coefficient make them reproduce FAO-56 here, and does that fit
# hold in years it has not seen?
#
# **You will learn to**
# - understand calibration as minimising an error (least squares), first by hand for one coefficient,
# - calibrate many methods at once with the ETkit estimators (`et.PET(...).fit`),
# - test the calibration on independent years (split-sample test).

# %% INCLUDE _setup

# %%
from scipy.optimize import least_squares

# %% [markdown]
# ## 1 Your choices

# %%
METHODS = ["romanenko", "abtew", "hargreaves", "makkink", "priestley_taylor", "oudin"]
REFERENCE = "pm_fao56"                 # the "truth": "pm_fao56" or "knmi" (KNMI Makkink EV24)
CALIBRATION = ("2001", "2010")         # years used to fit
VALIDATION = ("2011", "2019")          # independent years used to test
LAT_DEG, ELEVATION = 52.10, 2

# %% [markdown]
# ## 2 Data and reference

# %%
raw = pd.read_csv(DATA / "example_3" / "etmgeg_260.txt", skiprows=46, skipinitialspace=True,
                  index_col="YYYYMMDD", parse_dates=True).loc[CALIBRATION[0]:VALIDATION[1]]
X = pd.DataFrame({"tmean": raw.TG / 10, "tmax": raw.TX / 10, "tmin": raw.TN / 10, "rh": raw.UG,
                  "wind": et.forcing.wind_2m(raw.FG / 10, 10), "rs": raw.Q / 100})
X.attrs = {"lat": np.deg2rad(LAT_DEG), "elevation": ELEVATION}

y = et.forcing.call(et.pm_fao56, X) if REFERENCE == "pm_fao56" else raw.EV24 / 10
cal = slice(*CALIBRATION)
val = slice(*VALIDATION)
print(f"reference: {REFERENCE}, mean {y.mean():.2f} mm/d")

# %% [markdown]
# ## 3 Calibration by hand: one method, one coefficient
#
# Romanenko: PET = k · (1 + T/25)² · (1 − RH/100), with k = 4.5 in the original. We look for the k
# that makes the **sum of squared differences** to the reference smallest. First we look at the
# error for many values of k: the minimum of this curve is the calibrated value.

# %%
def rmse_for(k):
    sim = et.romanenko(X.tmean, X.rh, k=k).loc[cal]
    return np.sqrt(((sim - y.loc[cal]) ** 2).mean())

ks = np.linspace(2, 7, 51)
fig = px.line(x=ks, y=[rmse_for(k) for k in ks], markers=True,
              labels={"x": "Romanenko coefficient k", "y": "RMSE [mm/d] (calibration years)"},
              title="Error as a function of the coefficient")
fig.add_vline(x=4.5, line_dash="dot", annotation_text="published k = 4.5")
fig.show()

# %% [markdown]
# An optimiser finds that minimum without scanning: `least_squares` adjusts k until the residuals
# are as small as possible.

# %%
fit = least_squares(lambda k: et.romanenko(X.tmean, X.rh, k=k[0]).loc[cal] - y.loc[cal], x0=[4.5])
k_cal = fit.x[0]
print(f"calibrated k = {k_cal:.2f}; RMSE {rmse_for(4.5):.2f} -> {rmse_for(k_cal):.2f} mm/d")

# %% [markdown]
# ## 4 All methods at once with the ETkit estimators
#
# `et.PET(name)` wraps a method. `.fit(X, y)` calibrates its free coefficients (listed in the
# registry) by the same least squares, `.predict(X)` runs it. Days outside the calibration period
# are masked in `y`, so they do not influence the fit.

# %%
et.registry.query(kind="PET").loc[METHODS, ["params"]]

# %%
y_cal_only = y.where(y.index.isin(y.loc[cal].index))
default = {m: et.PET(m) for m in METHODS}
fitted = {m: et.PET(m).fit(X, y_cal_only) for m in METHODS}
pd.DataFrame({m: fitted[m].params_ for m in METHODS}).T.round(4)

# %% [markdown]
# ## 5 Split-sample test: does the calibration hold in other years?
#
# We score every method on the **validation** years only, before and after calibration, with the
# Kling-Gupta efficiency (KGE: 1 is perfect; it combines correlation, variability and bias).

# %%
def score(est):
    return et.inspection.metrics(pd.Series(est.predict(X), index=X.index).loc[val], y.loc[val])

table = pd.concat({"default": pd.DataFrame({m: score(e) for m, e in default.items()}).T,
                   "calibrated": pd.DataFrame({m: score(e) for m, e in fitted.items()}).T}, axis=1)
table[[("default", "KGE"), ("calibrated", "KGE"), ("default", "pbias"), ("calibrated", "pbias")]].round(2)

# %%
kge = table.xs("KGE", axis=1, level=1).reset_index(names="method").melt(id_vars="method", var_name="version")
fig = px.bar(kge, x="method", y="value", color="version", barmode="group",
             labels={"value": "KGE in validation years"}, title="Calibration helps most where the bias is large")
fig.show()

# %% [markdown]
# **What to look for**
# - Methods with a large default bias (Romanenko, Abtew) gain most: one coefficient mostly
#   removes a bias.
# - The correlation r hardly changes with calibration. A method that misses the day-to-day
#   dynamics cannot be "calibrated into" FAO-56.
# - Calibration can even make the validation years *worse* (look at Priestley-Taylor and Oudin):
#   the coefficient fitted to 2001–2010 compensates errors of those years, which do not repeat.
#   This is why a split-sample test is essential.
#
# ## 6 Seasonal check of the calibrated methods

# %%
sim = pd.DataFrame({m: fitted[m].predict(X) for m in METHODS}, index=X.index).loc[val]
sim["reference"] = y.loc[val]
season = sim.groupby(sim.index.month).mean()
fig = px.line(season, markers=True, labels={"value": "mean PET [mm/d]", "index": "month", "variable": ""},
              title="Seasonal cycle in the validation years (calibrated)")
fig.show()

# %% [markdown]
# ## Try it yourself
# 1. Swap `CALIBRATION` and `VALIDATION`. Do you get the same coefficients?
# 2. Use `REFERENCE = "knmi"`. Which methods now need the largest correction?
# 3. Calibrate on summer months only (mask `y` outside June–August). What happens in winter?
