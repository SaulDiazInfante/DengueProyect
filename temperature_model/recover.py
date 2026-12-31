"""Simulation check: simulate counts from known parameters, refit, and count how often the
95% intervals contain the truth.  python recover.py"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import numpy as np
import fit, model as M

V, NSIM = sys.argv[1] if len(sys.argv) > 1 else "thermal_1s", 20
if __name__ == "__main__":
    s = [q for q in json.load(open(M.HERE / "results/summary_repo_vague.json")) if q["variant"] == V and q["weeks_fitted"] == 26][0]
    names = [k for k, *_ in M.spec(V)]; x = np.array([s["params"][k][0] for k in names])
    mu, _ = M.expected(V, x); k = np.exp(x[4]); rng = np.random.default_rng(7)
    with ProcessPoolExecutor(5) as ex:
        ys = [rng.negative_binomial(k, k / (k + mu)).astype(float) for _ in range(NSIM)]
        res = list(ex.map(fit.chain, [(V, y, 26, "vague", 900 + i) for i, y in enumerate(ys)]))
    lo, hi = np.array([np.quantile(r[0], [.025, .975], axis=0) for r in res]).transpose(1, 0, 2)
    med = np.array([np.median(r[0], 0) for r in res])
    for i, n in enumerate(names):
        print(f"{n:12s} true {x[i]:6.2f}  mean of medians {med[:, i].mean():6.2f}  covered {((lo[:, i] <= x[i]) & (x[i] <= hi[:, i])).sum()}/{NSIM}")
