"""Two-strain dengue model (DENV-1/DENV-2, DF/DHF) with temperature-forced vector traits.

Same compartments as the manuscript and geo_stego_py, plus incubation in host and vector.
Time unit: day. t = 0 is Sunday 2010-07-04, the start of epidemiological week 27.
The data are weekly INCIDENCE, not prevalence.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit

HERE = Path(__file__).parent
START, WEEK0, NWEEKS = pd.Timestamp("2010-07-04"), 27, 26
DAYS = 7 * NWEEKS
N_HOST = 648861.0       # 2010 census population of the 273 AGEBs with at least one case; only p * N_HOST is identifiable
SIGMA = 1.0              # DENV-2 susceptibility of DENV-1 immunes (not identifiable here)
F_IMMUNE = 0.10          # share with past DENV-1 (as in geo_stego_py: 3766/37409)
GAMMA, IIP = 1 / 5.0, 1 / 5.9   # per day: recovery, end of host latency
T_REF, T_INDOOR = 27.0, 26.0
MIN_LIFESPAN = 3.0       # days; the quadratic fit reaches 0 at 37.7 C

# ---- Ae. aegypti thermal responses (Table 3, doi 10.1038/s41467-021-21496-7) ----
def briere(T, c, T0, Tm):
    T = np.asarray(T, float)
    return np.where((T > T0) & (T < Tm), c * T * (T - T0) * np.sqrt(np.clip(Tm - T, 0, None)), 0.0)

def traits(T):
    """Columns: biting rate a, a*b (host inf.), a*c (vector inf.), mortality mu, EIP rate."""
    T = np.asarray(T, float)
    a = briere(T, 2.02e-4, 13.35, 40.08)
    b = np.minimum(briere(T, 8.49e-4, 17.05, 35.83), 1)
    c = np.minimum(briere(T, 4.91e-4, 12.22, 37.46), 1)
    life = np.maximum(-0.148 * (T - 9.16) * (T - 37.73), MIN_LIFESPAN)
    return np.stack([a, a * b, a * c, 1 / life, briere(T, 6.56e-5, 10.68, 45.90)], -1)

def recruitment(T):
    """Relative adult recruitment: fecundity x egg-to-adult survival x development rate."""
    pea = np.clip(-5.99e-3 * (np.asarray(T, float) - 13.56) * (T - 38.29), 0, 1)
    return briere(T, 8.56e-3, 14.58, 34.61) * pea * briere(T, 7.86e-5, 11.36, 39.17)

def hourly_temperature(lead=0):
    """(lead + DAYS, 24) outdoor air temperature, starting `lead` days before t = 0."""
    d = pd.read_csv(HERE / "data/hermosillo_era5_hourly_2010.csv", parse_dates=["time"]).set_index("time")
    x = d.temp_c.loc[START - pd.Timedelta(days=lead):START + pd.Timedelta(days=DAYS) - pd.Timedelta(hours=1)].to_numpy()
    return x.reshape(lead + DAYS, 24)

HOURLY = hourly_temperature()
DAILY = HOURLY.mean(1)
# Traits averaged over the diurnal cycle (Jensen), for microclimate coupling w in [0, 1].
W_GRID = np.linspace(0, 1, 41)
TRAIT_GRID = np.stack([traits(T_INDOOR + w * (HOURLY - T_INDOOR)).mean(1) for w in W_GRID])
TRAIT_REF = np.append(traits(T_REF), 1.0)      # 6th column: recruitment relative to T_REF
MU_REF = TRAIT_REF[3]
TRAIT_GRID = np.concatenate([TRAIT_GRID, np.ones(TRAIT_GRID.shape[:2] + (1,))], -1)
LAG = 14                                       # days: aquatic stages integrate past temperature
_g = recruitment(hourly_temperature(LAG)).mean(1) / recruitment(T_REF)
RECRUIT = np.array([_g[d:d + LAG].mean() for d in range(DAYS)])
KNOTS = np.linspace(0, DAYS, 7)
HAT = np.stack([np.interp(np.arange(DAYS), KNOTS, np.eye(7)[k]) for k in range(7)], 1)

# ---- parameters: (name, prior mean, prior sd) on the unconstrained scale ----
COMMON = [("log_m", np.log(1.5), 1.0), ("log_I0", np.log(20), 1.5), ("log_p", np.log(0.04), 1.0),
          ("logit_theta", -1.0, 1.5), ("log_k", np.log(5), 1.0)]
VARIANTS = {
    "constant": [],                                             # decline by depletion only
    "thermal": [],                                              # published traits, outdoor air
    "abundance": [],                                            # thermal + recruitment(T)
    "microclimate": [("logit_w", 0.0, 1.5)],                    # traits at a damped temperature
    "gaussian": [("Topt", 28.0, 3.0), ("log_width", np.log(4), 0.5)],  # phenomenological
    "free": [(f"b{k}", 0.0, 1.0) for k in range(1, 7)],         # beta(t), as geo_stego_py
}
# "<variant>_1s": the DENV-2-free null. One serotype infects the naive hosts (past DENV-1 cases
# are immune) and a constant share theta of the reported cases is DHF.
NULLS = tuple(f"{v}_1s" for v in VARIANTS)
VARIANTS.update({v: VARIANTS[v[:-3]] for v in NULLS})
# "<variant>_2f": two strains with the prior-immune share and the DENV-2 share of the seeding free.
FREE2 = ("constant_2f", "thermal_2f")
VARIANTS.update({v: [("logit_f", -1.0, 1.5), ("logit_share2", 0.0, 1.5)] for v in FREE2})
def immune_share(variant, x):
    """(share with past DENV-1, DENV-2 share of the initial infections)"""
    return tuple(1 / (1 + np.exp(-x[5:7]))) if variant in FREE2 else (F_IMMUNE, 0.0 if variant in NULLS else 0.5)
def spec(variant):
    return COMMON + VARIANTS[variant]

def daily_traits(variant, x):
    """(DAYS, 6) trait table for extra parameters x."""
    variant = variant.removesuffix("_1s").removesuffix("_2f")
    if variant == "thermal":
        return TRAIT_GRID[-1]
    if variant == "abundance":
        return np.column_stack([TRAIT_GRID[-1][:, :5], RECRUIT])
    if variant == "microclimate":
        s = (len(W_GRID) - 1) / (1 + np.exp(-x[0])); i = min(int(s), len(W_GRID) - 2)
        return TRAIT_GRID[i] + (s - i) * (TRAIT_GRID[i + 1] - TRAIT_GRID[i])
    out = np.tile(TRAIT_REF, (DAYS, 1))
    if variant == "gaussian":
        out[:, 1] *= np.exp(-0.5 * ((DAILY - x[0]) / np.exp(x[1])) ** 2)
    elif variant == "free":
        out[:, 1] *= np.exp(HAT @ np.concatenate([[0.0], np.cumsum(x)]))   # random walk
    return out

# State: 0 Ms | 1-3 E1v | 4-6 E2v | 7 M1 | 8 M2 | 9 S | 10 E1 | 11 E2 | 12 I1 | 13 I2 |
#        14 S-1 | 15 E-1 | 16 Yc | 17 Yh | 18 R_C + R_H | 19 cum. DF inf. onset | 20 cum. DHF onset
# The non-infectious DHF class R_H of the manuscript is lumped with R_C: it affects neither transmission nor incidence.
@njit(cache=True)
def rhs(y, tr, m, theta, d):
    a, ab, ac, mu, pdr, rec = tr
    N = N_HOST
    v1, v2 = ac * y[12] / N, ac * (y[13] + y[16] + y[17]) / N
    d[0] = m * N * MU_REF * rec - (v1 + v2 + mu) * y[0]
    q = 3 * pdr
    d[1] = v1 * y[0] - (q + mu) * y[1]; d[2] = q * y[1] - (q + mu) * y[2]; d[3] = q * y[2] - (q + mu) * y[3]
    d[4] = v2 * y[0] - (q + mu) * y[4]; d[5] = q * y[4] - (q + mu) * y[5]; d[6] = q * y[5] - (q + mu) * y[6]
    d[7] = q * y[3] - mu * y[7]; d[8] = q * y[6] - mu * y[8]
    h1, h2 = ab * y[7] / N, ab * y[8] / N
    d[9] = -(h1 + h2) * y[9]
    d[10] = h1 * y[9] - IIP * y[10]; d[11] = h2 * y[9] - IIP * y[11]
    d[12] = IIP * y[10] - GAMMA * y[12]; d[13] = IIP * y[11] - GAMMA * y[13]
    d[14] = -SIGMA * h2 * y[14]
    d[15] = SIGMA * h2 * y[14] - IIP * y[15]
    d[16] = (1 - theta) * IIP * y[15] - GAMMA * y[16]; d[17] = theta * IIP * y[15] - GAMMA * y[17]
    d[18] = GAMMA * (y[12] + y[13] + y[16] + y[17])
    d[19] = IIP * (y[10] + y[11]) + (1 - theta) * IIP * y[15]
    d[20] = theta * IIP * y[15]

@njit(cache=True)
def solve(trt, m, I0, theta, h=0.25, share2=0.5, f=F_IMMUNE):
    """RK4; returns the state at the end of each week, (NWEEKS + 1, 21)."""
    y = np.zeros(21); out = np.zeros((NWEEKS + 1, 21)); z = np.zeros(21); s = np.zeros(21); k = np.zeros(21)
    y[0] = m * N_HOST * MU_REF * trt[0, 5] / trt[0, 3]
    y[12] = I0 * (1 - share2); y[13] = I0 * share2
    y[14] = f * N_HOST; y[9] = N_HOST - y[14] - I0
    out[0] = y; n = int(round(1 / h))
    for day in range(DAYS):
        tr = trt[day]
        for _ in range(n):
            rhs(y, tr, m, theta, k)
            for i in range(21): s[i] = k[i]; z[i] = y[i] + h / 2 * k[i]
            rhs(z, tr, m, theta, k)
            for i in range(21): s[i] += 2 * k[i]; z[i] = y[i] + h / 2 * k[i]
            rhs(z, tr, m, theta, k)
            for i in range(21): s[i] += 2 * k[i]; z[i] = y[i] + h * k[i]
            rhs(z, tr, m, theta, k)
            for i in range(21): y[i] += h / 6 * (s[i] + k[i])
        if (day + 1) % 7 == 0:
            out[(day + 1) // 7] = y
    return out

def unpack(variant, x):
    m, I0, p = np.exp(x[:3]); theta = 1 / (1 + np.exp(-x[3])); k = np.exp(x[4])
    return m, I0, p, theta, k, daily_traits(variant, x[5:])

def expected(variant, x):
    """Expected weekly reported (DF, DHF): p times weekly incidence. theta is the DHF share
    of secondary DENV-2 infections TIMES the DHF/DF reporting ratio (only that is identifiable)."""
    m, I0, p, theta, k, trt = unpack(variant, x)
    if variant in NULLS:
        out = solve(trt, m, I0, 0.0, 0.25, 0.0); inc = p * np.diff(out[:, 19])[:, None]
        return inc * np.array([1 - theta, theta]) + 1e-6, out
    f, share2 = immune_share(variant, x)
    out = solve(trt, m, I0, theta, 0.25, share2, f)
    return p * np.diff(out[:, 19:21], axis=0) + 1e-6, out

def reproduction_numbers(variant, x):
    """Daily R0 per strain (next-generation matrix, square-root convention), at the disease-free state.
    The strains decouple there, so R0 = max(R1, R2); DF/DHF parts are not thresholds."""
    m, I0, p, theta, k, trt = unpack(variant, x)
    a, ab, ac, mu, pdr, rec = trt.T; f = immune_share(variant, x)[0]
    M = np.empty(DAYS); v = m * MU_REF * rec[0] / mu[0]
    for t in range(DAYS):                       # mosquitoes per host, transient
        e = m * MU_REF * rec[t] / mu[t]; v = e + (v - e) * np.exp(-mu[t]); M[t] = v
    base = M * ab * ac * (3 * pdr / (3 * pdr + mu)) ** 3 / (mu * GAMMA)
    return np.sqrt(base * (1 - f)), np.sqrt(base * (1 - f + SIGMA * f))
