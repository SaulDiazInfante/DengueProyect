"""Manuscript figures from the saved one-serotype fits.  python plot.py"""
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import model as M

SHOW = [("constant_1s", "No forcing", "#257de0"), ("thermal_1s", "Thermal traits", "#f47230"),
        ("free_1s", "Free β(t)", "#00b894")]
INK, MUTE = "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#cccccc", "axes.labelcolor": MUTE, "xtick.color": MUTE,
                     "ytick.color": MUTE, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False})
wk = np.arange(27, 53); day = 27 + np.arange(M.DAYS) / 7
for d, S in (("repo", "A"),):  # series B ("r") is not analysed in the manuscript
    fig, ax = plt.subplots(2, 2, figsize=(9.5, 6.2), sharex=True, constrained_layout=True)
    for a, q, name in ((ax[0, 0], "vague", "(a) DCF cases per week, reporting free"),
                       (ax[0, 1], "fixed", "(b) DCF cases per week, 3% reported")):
        z = np.load(M.HERE / f"results/fits_{d}_{q}.npz"); y = z["y"][:, 0]
        for v, lab, col in SHOW:
            mu = z[f"{v}_26_mu"][:, :, 0]
            a.fill_between(wk, mu[1], mu[2], color=col, alpha=.15, lw=0); a.plot(wk, mu[0], color=col, lw=2, label=lab)
        a.plot(wk, y, "o", ms=5, color=INK, mec="white", mew=1, label="Observed")
        a.set_title(name, loc="left", fontsize=10); a.set_ylim(0, y.max() * 2.2)
    ax[0, 0].legend(frameon=False, fontsize=8, loc="upper left")
    a = ax[1, 0]
    a.fill_between(day, M.HOURLY.min(1), M.HOURLY.max(1), color="#cccccc", alpha=.6, lw=0); a.plot(day, M.DAILY, color=INK, lw=1.5)
    a.set_title("(c) Air temperature, °C: daily mean and range", loc="left", fontsize=10)
    a = ax[1, 1]
    for v, lab, col in SHOW:
        R = z[f"{v}_26_R1"].reshape(3, -1, 7).mean(2)
        a.fill_between(wk + .5, R[1], R[2], color=col, alpha=.15, lw=0); a.plot(wk + .5, R[0], color=col, lw=2)
    a.axhline(1, color=MUTE, lw=1, ls=":"); a.set_ylim(0, 6)
    a.set_title("(d) Transmission index R(t), weekly mean, 3% reported", loc="left", fontsize=10)
    for a in ax[1]: a.set_xlabel("Epidemiological week, 2010")
    for a in ax.flat: a.grid(axis="y", color="#eeeeee", lw=.8); a.set_axisbelow(True)
    fig.savefig(M.HERE.parent / f"figures/model_fit_series{S}.pdf"); fig.savefig(M.HERE / f"results/fit_series{S}.png", dpi=130); plt.close(fig)
