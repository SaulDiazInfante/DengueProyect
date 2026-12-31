"""Bayesian fit of every forcing variant.

python fit.py [--data repo|r] [--reporting vague|informed|fixed]
informed: p ~ 3% of infections reported (log-sd 0.25); the data can still override it.
fixed:    p = 3% (log-sd 0.02), so the attack rate is set by the reported cases, not by the fit.
"""
import argparse, json, math
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numba import njit
import pandas as pd
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp
import model as M

CHAINS, CUT = 4, 17      # CUT: train on weeks 27-43 for the forecast test

def load(which):
    d = pd.read_csv(M.HERE / "data/weekly_cases.csv").query("week >= @M.WEEK0")
    return d[[f"df_{which}", f"dhf_{which}"]].to_numpy(float)

def nb_logpmf(y, mu, k):
    return gammaln(y + k) - gammaln(k) - gammaln(y + 1) + k * np.log(k / (k + mu)) + y * np.log(mu / (k + mu))

ITERS = {"microclimate": 48000, "microclimate_1s": 48000, "gaussian_1s": 80000, "free_1s": 80000, "constant_2f": 32000, "thermal_2f": 32000}   # slow mixing
BETAS = np.array([1, .55, .3, .15, .05])    # parallel-tempering ladder (power of the likelihood)

@njit(cache=True)
def loglik(y, mu, k):
    s = 0.0
    for i in range(y.shape[0]):
        for j in range(2):
            m = mu[i, j]
            s += (math.lgamma(y[i, j] + k) - math.lgamma(k) - math.lgamma(y[i, j] + 1)
                  + k * math.log(k / (k + m)) + y[i, j] * math.log(m / (k + m)))
    return s

def make_logpost(variant, y, n, reporting):
    """x -> (log-likelihood, log-prior)"""
    pr = np.array([s[1:] for s in M.spec(variant)], float)
    if reporting != "vague": pr[2] = np.log(0.03), {"informed": 0.25, "fixed": 0.02}[reporting]
    bad = (-np.inf, -np.inf)
    def f(x):
        z = (x - pr[:, 0]) / pr[:, 1]
        if np.abs(z).max() > 6 or x[2] > 0: return bad
        mu, out = M.expected(variant, x)
        if not np.isfinite(out).all() or out.min() < -1e-3 or mu.min() <= 0: return bad
        return loglik(y[:n], mu[:n], math.exp(x[4])), -0.5 * z @ z
    return f, pr

def chain(args):
    """Adaptive Metropolis with parallel tempering; every rung has its own dispersed start."""
    variant, y, n, reporting, seed = args
    rng = np.random.default_rng(seed); f, pr = make_logpost(variant, y, n, reporting)
    d, K = len(pr), len(BETAS); ITER = ITERS.get(variant, 16000)
    neg = lambda x: min(-sum(f(x)), 1e9)
    X = np.empty((K, d)); LL = np.empty(K); LP = np.empty(K)
    for r in range(K):
        x = min(pr[:, 0] + pr[:, 1] * rng.normal(size=(40, d)), key=neg)
        X[r] = minimize(neg, x, method="Nelder-Mead", options=dict(maxiter=600, adaptive=True)).x
        LL[r], LP[r] = f(X[r])
    L = [np.diag(0.1 * pr[:, 1]) for _ in range(K)]; ls = np.full(K, math.log(2.38 / d ** .5))
    H = np.empty((ITER, K, d)); acc = 0
    for i in range(ITER):
        E = rng.normal(size=(K, d)); U = np.log(rng.random(K))
        for r in range(K):
            new = X[r] + math.exp(ls[r]) * L[r] @ E[r]; a, b = f(new)
            ok = U[r] < BETAS[r] * (a - LL[r]) + b - LP[r]
            if ok: X[r], LL[r], LP[r] = new, a, b
            if i < ITER // 2: ls[r] += (i + 1) ** -0.6 * (ok - 0.25)
            elif r == 0: acc += ok
        r = rng.integers(K - 1)
        if math.log(rng.random()) < (BETAS[r] - BETAS[r + 1]) * (LL[r + 1] - LL[r]):
            for A in (X, LL, LP): A[[r, r + 1]] = A[[r + 1, r]]
        H[i] = X
        if 500 <= i < ITER // 2 and i % 500 == 0:
            for r in range(K): L[r] = np.linalg.cholesky(np.cov(H[i // 2:i, r].T) + 1e-8 * np.eye(d))
    return H[ITER // 2::8, 0], None, acc / (ITER - ITER // 2)

def rhat_ess(c):
    """Split R-hat and ESS (Geyer) for draws (chains, draws)."""
    h = c.shape[1] // 2; s = np.concatenate([c[:, :h], c[:, h:2 * h]]); m, n = s.shape
    W = s.var(1, ddof=1).mean(); V = (n - 1) / n * W + s.mean(1).var(ddof=1)
    z = s - s.mean(1, keepdims=True); fz = np.fft.rfft(z, 2 * n, axis=1)
    ac = np.fft.irfft(np.abs(fz) ** 2, axis=1)[:, :n].mean(0) / n; rho = 1 - (W - ac) / V
    t = 0.0
    for i in range(1, n - 1, 2):
        g = rho[i] + rho[i + 1]
        if g < 0: break
        t += g
    return math.sqrt(V / W), m * n / (1 + 2 * t)

def summarise(variant, y, res, n):
    ch = np.stack([r[0] for r in res]); names = [s[0] for s in M.spec(variant)]
    diag = {k: rhat_ess(ch[:, :, i]) for i, k in enumerate(names)}
    X = ch.reshape(-1, ch.shape[2]); X = X[np.linspace(0, len(X) - 1, 1000).astype(int)]
    rng = np.random.default_rng(1); mus, reps, R1, R2, att, LL = [], [], [], [], [], []
    for x in X:
        mu, out = M.expected(variant, x); k = np.exp(x[4]); mus.append(mu)
        reps.append(rng.negative_binomial(k, k / (k + mu))); LL.append(nb_logpmf(y, mu, k))
        a, b = M.reproduction_numbers(variant, x); R1.append(a); R2.append(b)
        att.append(1 - (out[-1, 9] + out[-1, 14]) / M.N_HOST)
    LL = np.array(LL); tr = LL[:, :n].reshape(len(X), -1)
    lppd = logsumexp(tr, axis=0) - math.log(len(X)); pw = tr.var(0, ddof=1)
    test = LL[:, n:].reshape(len(X), -1).sum(1) if n < M.NWEEKS else None
    q = lambda v: np.quantile(v, [.5, .025, .975], axis=0)
    dic = dict(variant=variant, waic=-2 * (lppd - pw).sum(), p_waic=pw.sum(), n_pw_gt_0p4=int((pw > .4).sum()),
        rhat_max=max(v[0] for v in diag.values()), ess_min=min(v[1] for v in diag.values()),
        acc=float(np.mean([r[2] for r in res])), attack=q(np.array(att)).tolist(),
        params={k: q(X[:, i]).tolist() for i, k in enumerate(names)},
        elpd_forecast=None if test is None else float(logsumexp(test) - math.log(len(X))))
    arr = dict(mu=q(np.array(mus)), rep=q(np.array(reps)), R1=q(np.array(R1)), R2=q(np.array(R2)),
               pointwise=lppd - pw, draws=X)
    return dic, arr

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", choices=["repo", "r"], default="repo")
    ap.add_argument("--reporting", choices=["vague", "informed", "fixed"], default="vague")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--variants", nargs="+", default=list(M.VARIANTS), help="refit only these; the rest are kept")
    a_ = ap.parse_args(); which, rep = a_.data, a_.reporting; y = load(which); tag = f"{which}_{rep}"
    jobs = [(v, n) for v in a_.variants for n in (M.NWEEKS, CUT)]
    fj, fz = M.HERE / f"results/summary_{tag}.json", M.HERE / f"results/fits_{tag}.npz"
    out, arrs = [], {}
    if set(a_.variants) != set(M.VARIANTS) and fj.exists():
        out = [s for s in json.loads(fj.read_text()) if s["variant"] not in a_.variants]
        arrs = {k: z for k, z in np.load(fz).items() if k != "y"}
    with ProcessPoolExecutor(a_.workers) as ex:
        fs = {(v, n): [ex.submit(chain, (v, y, n, rep, 100 * i + c)) for c in range(CHAINS)] for i, (v, n) in enumerate(jobs)}
        for (v, n), f in fs.items():
            s, a = summarise(v, y, [g.result() for g in f], n); s["weeks_fitted"] = n; out.append(s)
            arrs.update({f"{v}_{n}_{k}": z for k, z in a.items()})
            print(f"{v:13s} n={n:2d} WAIC {s['waic']:7.1f} (p {s['p_waic']:.1f}) forecast {s['elpd_forecast'] and round(s['elpd_forecast'],1)} "
                  f"Rhat {s['rhat_max']:.3f} ESS {s['ess_min']:.0f} acc {s['acc']:.2f} attack {np.round(s['attack'],3)}", flush=True)
    fj.write_text(json.dumps(out, indent=1)); np.savez_compressed(fz, y=y, **arrs)
