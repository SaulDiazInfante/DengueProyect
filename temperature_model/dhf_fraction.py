"""Is the DHF share of reported cases constant over the outbreak? (chi-squared homogeneity)"""
import numpy as np
from scipy.stats import chi2_contingency
import fit
for d in ("repo", "r"):
    y = fit.load(d)
    for a, b in ((35, 50), (36, 47), (35, 42)):
        q = y[a - 27:b - 26]; s = chi2_contingency(q.T)
        print(f"{d:5s} weeks {a}-{b}: DHF share {q[:, 1].sum() / q.sum():.3f}  chi2 {s[0]:.1f}  df {s[2]}  p {s[1]:.3g}")
