# %% [markdown]
# # 06 Step by step: the worked examples of McMahon et al. (2013)
#
# McMahon et al. (2013, HESS 17, 1331–1363; Supplement S19 and S21) computed PET for **one day**
# by hand, every intermediate variable printed. Here we redo each step with ETkit and compare.
#
# **You will learn to**
# - follow the FAO-56 chain from temperatures and sunshine to net radiation and ET₀,
# - see where each intermediate variable comes from (one formula, one line of code),
# - find the reason when a result differs from a published value (constants, conventions).
#
# **Site and day:** Alice Springs Airport (Australia, station 015590), 20 July 1980 (winter, dry).

# %% INCLUDE _setup

# %% [markdown]
# ## 1 Inputs of the worked example
#
# These are the published inputs. Change one (e.g. `n`, sunshine hours) and re-run to see how
# it propagates through the chain.

# %%
DAY = pd.DatetimeIndex(["1980-07-20"])
LAT = np.deg2rad(-23.7951)      # [rad]
ELEVATION = 546                 # [m]

tmax = pd.Series([21.0], index=DAY)     # [°C]
tmin = pd.Series([2.0], index=DAY)      # [°C]
rhmax = pd.Series([71.0], index=DAY)    # [%]
rhmin = pd.Series([25.0], index=DAY)    # [%]
n = pd.Series([10.7], index=DAY)        # sunshine duration [h]
wind = pd.Series([0.5903], index=DAY)   # wind speed at 2 m [m/s]

# %% [markdown]
# Every step is recorded with `check(...)`: our value, the published value and the difference.

# %%
rows = []

def check(step, ours, published, unit):
    ours = float(np.asarray(ours).ravel()[0])
    rows.append(dict(step=step, ETkit=ours, McMahon=published, unit=unit,
                     diff_percent=100 * (ours - published) / published))
    print(f"{step:42s} ETkit {ours:10.4f}   McMahon {published:10.4f} {unit}")

# %% [markdown]
# ## 2 Temperature and vapour pressure
#
# Mean temperature: $T = (T_{max} + T_{min}) / 2$

# %%
tmean = (tmax + tmin) / 2
check("mean temperature", tmean, 11.5, "°C")

# %% [markdown]
# Saturation vapour pressure (S19.3–S19.6): $e^\circ(T) = 0.6108\,\exp\left(\frac{17.27\,T}{T + 237.3}\right)$,
# and its daily mean from Tmax and Tmin (S19.8), because $e^\circ$ is non-linear:
# $e_s = \frac{e^\circ(T_{max}) + e^\circ(T_{min})}{2}$

# %%
check("e° at Tmax", et.calc_e0(tmax), 2.4870, "kPa")
check("e° at Tmin", et.calc_e0(tmin), 0.7056, "kPa")
check("mean saturation vapour pressure es", et.calc_es(tmean, tmax, tmin), 1.5963, "kPa")

# %% [markdown]
# Slope of the vapour pressure curve (S19.10): $\Delta = \frac{4098\,e^\circ(T)}{(T + 237.3)^2}$

# %%
check("slope Δ", et.calc_vpc(tmean), 0.0898, "kPa/°C")

# %% [markdown]
# ## 3 Pressure and psychrometric constant
#
# $p = 101.3 \left(\frac{293 - 0.0065\,z}{293}\right)^{5.26}$ (S19.12) and
# $\gamma = 0.00163\,p/\lambda$ (S19.14)

# %%
pressure = et.calc_press(ELEVATION)
check("air pressure p", pressure, 95.01027, "kPa")
check("psychrometric constant γ", et.calc_psy(pressure), 0.0632, "kPa/°C")

# %% [markdown]
# ## 4 The sun: from the calendar to extraterrestrial radiation

# %%
doy = et.day_of_year(DAY).iloc[0]
check("day of year", doy, 202, "-")
check("inverse relative distance dr", et.relative_distance(doy), 0.9688, "-")
sd = et.solar_declination(doy)
check("solar declination δ", sd, 0.3557, "rad")
check("sunset hour angle ωs", et.sunset_angle(sd, LAT), 1.4063, "rad")
check("maximum daylight hours N", et.daylight_hours(DAY, LAT), 10.7431, "h")
ra = et.extraterrestrial_r(DAY, LAT)
check("extraterrestrial radiation Ra", ra, 23.6182, "MJ m⁻² d⁻¹")

# %% [markdown]
# ## 5 Radiation balance
#
# - clear-sky radiation $R_{so} = (0.75 + 2\cdot 10^{-5} z)\,R_a$ (S19.28)
# - global radiation from sunshine (Ångström): $R_s = (a_s + b_s\,n/N)\,R_a$, with $a_s = 0.23$,
#   $b_s = 0.5$ as in McMahon (S19.30)
# - net shortwave $R_{ns} = (1 - 0.23)\,R_s$ (S19.34)
# - net longwave $R_{nl}$ from temperature, humidity and cloudiness $R_s/R_{so}$ (S19.32)
# - net radiation $R_n = R_{ns} - R_{nl}$ (S19.37)

# %%
check("clear-sky radiation Rso", et.calc_rso(ra, ELEVATION), 17.9716, "MJ m⁻² d⁻¹")
rs = et.calc_rad_sol_in(n, LAT, as1=0.23)
check("global radiation Rs", rs, 17.1940, "MJ m⁻² d⁻¹")
check("net shortwave Rns", et.calc_rad_short(rs), 13.2393, "MJ m⁻² d⁻¹")
check("net longwave Rnl", et.calc_rad_long(rs, DAY, tmin=tmin, tmax=tmax, rhmax=rhmax, rhmin=rhmin,
                                           lat=LAT, elevation=ELEVATION), 7.1784, "MJ m⁻² d⁻¹")
rn = et.calc_rad_net(tmean, tmin=tmin, tmax=tmax, n=n, lat=LAT, rhmax=rhmax, rhmin=rhmin,
                     elevation=ELEVATION, as1=0.23)
check("net radiation Rn", rn, 6.0610, "MJ m⁻² d⁻¹")

# %% [markdown]
# ## 6 PET methods
#
# **A convention to know.** McMahon et al. use a constant latent heat λ = 2.45 MJ kg⁻¹. ETkit (like
# pyet) computes λ from the temperature, λ = 2.501 − 0.002361 T. For the radiation-based methods we
# rescale ETkit's result to λ = 2.45 to compare like with like:

# %%
lambda_ratio = (et.calc_lambda(tmean) / 2.45).iloc[0]
print(f"λ(T) / 2.45 = {lambda_ratio:.4f}")

# %% [markdown]
# **FAO-56 reference crop** (S19.46). Uses net radiation, humidity, wind and λ(T) consistently,
# so no rescaling is needed.

# %%
check("FAO-56 ET0", et.pm_fao56(tmean, wind, rn=rn, tmax=tmax, tmin=tmin, lat=LAT, elevation=ELEVATION,
                                rhmax=rhmax, rhmin=rhmin, n=n), 2.0775, "mm/d")

# %% [markdown]
# **Penman open water** (S19.40–45): albedo 0.08 and Penman's (1956) wind function 1.313 + 1.381 u₂
# (`et.penman_open_water`). λ applies only to the radiation term, so a small difference remains.

# %%
pow_ = et.penman_open_water(tmean, wind, tmax=tmax, tmin=tmin, lat=LAT, elevation=ELEVATION,
                            rhmax=rhmax, rhmin=rhmin, n=n)
check("Penman open water", pow_ / lambda_ratio, 2.9797, "mm/d")

# %% [markdown]
# **Makkink** (S19.91, McMahon's version with C = 0.61 and an offset of −0.12 mm/d),
# **Priestley-Taylor** (S19.109, α = 1.26, with McMahon's Rn = 8.6401 MJ m⁻² d⁻¹ for this example),
# **Turc** (S19.99), **Hargreaves-Samani** (S19.101) and **Blaney-Criddle** (S19.93, FAO-24 version).

# %%
check("Makkink", et.makkink(tmean, rs, elevation=ELEVATION, k=0.61) * lambda_ratio - 0.12, 2.3928, "mm/d")
check("Priestley-Taylor", et.priestley_taylor(tmean, rn=8.6401, elevation=ELEVATION) * lambda_ratio, 2.6083, "mm/d")
check("Turc", et.turc(tmean, rs, (rhmax + rhmin) / 2), 2.6727, "mm/d")
check("Hargreaves-Samani", et.hargreaves(tmean, tmax, tmin, LAT, method=1) * lambda_ratio, 4.1129, "mm/d")
check("Blaney-Criddle (FAO-24)", et.blaney_criddle(tmean, LAT, wind=wind, n=n, rhmin=rhmin, py=0.2436, method=2),
      3.1426, "mm/d")

# %% [markdown]
# ## 7 Morton's CRAE (Supplement S21: Alice Springs, July 1980, monthly means)
#
# Morton's complementary relationship model computes **point potential**, **wet-environment** and
# **actual** areal ET from monthly temperature, humidity and sunshine. ETkit's implementation is
# tested against this worked example.

# %%
july = pd.Series([11.8], index=pd.DatetimeIndex(["1980-07-01"]))
morton = et.aet.morton_crae(july, rh=55.5, n=8.34, lat=np.deg2rad(-23.7951), elevation=546,
                            precip_annual=285.8, full=True).iloc[0]
check("Morton CRAE potential ET (ETP)", morton.ETP, 3.0543, "mm/d")
check("Morton CRAE wet-environment ET (ETW)", morton.ETW, 1.7083, "mm/d")
check("Morton CRAE actual ET", morton.ET, 0.3624, "mm/d")

# %% [markdown]
# ## 8 All steps at a glance

# %%
summary = pd.DataFrame(rows)
fig = px.bar(summary, x="diff_percent", y="step", orientation="h",
             labels={"diff_percent": "ETkit − McMahon [% of published value]", "step": ""},
             title="How close is every step?", hover_data=["ETkit", "McMahon", "unit"])
fig.update_layout(yaxis=dict(autorange="reversed"), height=750)
fig.add_vrect(x0=-0.5, x1=0.5, fillcolor="grey", opacity=0.15, line_width=0)
fig.show()
summary.round(4)

# %% [markdown]
# **What to look for:** nearly all steps agree within ±0.5 % (grey band). Larger deviations are
# explained above (λ convention, a different radiation input in the publication), not errors.
#
# ## 9 Two examples from Schrödter (1985)
#
# German textbook examples (Schrödter: *Verdunstung*, 1985): Blaney-Criddle at 50° N with
# T = 17.3 °C (published 3.9 mm/d), and Haude with T = 21.5 °C, e = 1.19 kPa and Haude
# factor 0.26 mm/hPa for July (published 3.6 mm/d). ETkit's Haude uses a factor of 0.35, so
# k = 0.26 / 0.35 rescales it.

# %%
d = pd.DatetimeIndex(["1980-07-20"])
bc = et.blaney_criddle(pd.Series([17.3], index=d), np.deg2rad(50), method=0)
t = pd.Series([21.5], index=d)
haude = et.haude(t, 1.19 / et.calc_e0(t) * 100, k=0.26 / 0.35)
print(f"Blaney-Criddle {bc.iloc[0]:.2f} vs 3.9 mm/d; Haude {haude.iloc[0]:.2f} vs 3.6 mm/d")

# %% [markdown]
# ## Try it yourself
# 1. Change `n` (sunshine) from 10.7 to 5 h. Which steps change, and by how much does FAO-56 ET₀ change?
# 2. Replace `rhmax`/`rhmin` by a single `rh` = 48 %. How much does `es − ea` change, and ET₀?
# 3. Why does Hargreaves give almost twice the FAO-56 value on this dry winter day?
#    (Hint: it sees only the large temperature range.)
