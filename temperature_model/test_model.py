import numpy as np
from scipy.integrate import solve_ivp
import model as M

X = {v: np.array([s[1] for s in M.spec(v)]) for v in M.VARIANTS}

def test_solver_matches_scipy():
    m, I0, p, th, k, tr = M.unpack("thermal", X["thermal"])
    out = M.solve(tr, m, I0, th); y = out[0]
    for d in range(M.DAYS):
        def f(t, y): r = np.zeros(21); M.rhs(y, tr[d], m, th, r); return r
        y = solve_ivp(f, (0, 1), y, rtol=1e-9, atol=1e-9).y[:, -1]
    assert np.allclose(out[-1], y, rtol=2e-3, atol=1e-3)

def test_hosts_conserved_and_nonnegative():
    for v in M.VARIANTS:
        _, o = M.expected(v, X[v])
        assert np.allclose(o[:, 9:19].sum(1), M.N_HOST); assert o.min() > -1e-6

def test_r0_is_the_epidemic_threshold():
    """Constant traits: infections grow iff R0 > 1."""
    x = X["constant"].copy(); r = M.reproduction_numbers("constant", x)[1][0]
    for target in (0.9, 1.1):
        z = x.copy(); z[0] += 2 * np.log(target / r); z[1] = 0
        _, o = M.expected("constant", z); inf = o[:, 10:14].sum(1) + o[:, 15:18].sum(1)
        assert (inf[-1] > inf[12]) == (target > 1)

def test_traits_peak_where_published():
    T = np.linspace(15, 37, 400); a, ab, ac, mu, e = M.traits(T).T
    s = ab * ac / mu ** 2 * np.exp(-mu / np.maximum(e, 1e-9))
    assert 27 < T[s.argmax()] < 31

def test_expected_reports_scale_with_p():
    x = X["thermal"]; z = x.copy(); z[2] += np.log(2)
    assert np.allclose(M.expected("thermal", z)[0], 2 * M.expected("thermal", x)[0], rtol=1e-6, atol=5e-6)  # 1e-6 floor

def test_one_strain_null_has_no_denv2():
    for v in M.NULLS:
        mu, o = M.expected(v, X[v])
        assert o[:, [4, 5, 6, 8, 11, 13, 15, 16, 17]].max() == 0
        r = mu[:, 1] / mu.sum(1); assert np.ptp(r[mu.sum(1) > 1e-2]) < 1e-3
