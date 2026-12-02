"""Scale choice for GDD: the Box-Cox profile, the claim rule (smallest bound
over the family), the minimum proportional effect, and the reference
multiple R(lambda).

Reference: Ryu (2026c), "GDD under Box-Cox Transformations".
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .core import make_cells, fit_cells, ratio, iut_lower_bound

DEFAULT_LAMBDAS = np.round(np.arange(0, 1.0001, 0.1), 1)


def boxcox(y, lam):
    y = np.asarray(y, float)
    if np.any(y <= 0):
        raise ValueError("Box-Cox needs a positive outcome")
    return np.log(y) if abs(lam) < 1e-12 else (y ** lam - 1) / lam


def boxcox_inv(x, lam):
    return np.exp(x) if abs(lam) < 1e-12 else (1 + lam * np.asarray(x)) ** (1 / lam)


def _cells(df, y, group, period, base_group, treated_group, base_period, post_period,
           placebo_groups, far_periods):
    d, R, C = make_cells(df, group, period, base_group, treated_group, base_period,
                         post_period, placebo_groups, far_periods)
    d = d.dropna(subset=[y])
    return d, R, C


def boxcox_profile(df, y, group, period, cluster, base_group, treated_group,
                   base_period, post_period, placebo_groups=(), far_periods=(),
                   sign=None, lambdas=DEFAULT_LAMBDAS, min_effect=None, xi=0.05,
                   reference=True):
    """M_B and its normal lower bound at each lambda.

    min_effect : factor d for a minimum proportional effect.  The treated
        post-treatment outcomes are divided by d before transforming; the claim
        "the effect is at least a (d-1) proportional change" has sign +1 if
        d > 1 and -1 if d < 1.  E.g. d = 0.95 claims a fall of at least 5%.

    Returns (table, claim) where claim holds the smallest bound over the
    family (the claim rule: compare it to your benchmark M0).
    """
    d, R, C = _cells(df, y, group, period, base_group, treated_group, base_period,
                     post_period, placebo_groups, far_periods)
    yy = d[y].to_numpy(float)
    g = d['_g'].to_numpy(); t = d['_t'].to_numpy(); cl = d[cluster].to_numpy()
    if min_effect is not None:
        yy = yy.copy()
        tr = (g == R) & (t == C)
        yy[tr] = yy[tr] / min_effect
        s = 1.0 if min_effect > 1 else -1.0
        if sign is not None and sign != s:
            raise ValueError("sign conflicts with min_effect")
    else:
        s = sign
    rows = []
    for lam in lambdas:
        o = fit_cells(boxcox(yy, lam), g, t, cl, R, C)
        ti = len(o['cells']) - 1
        ss = np.sign(o['gam'][ti]) if s is None else s
        MB = ratio(o['gam'], ti)
        L = iut_lower_bound(o['gam'], o['V'], ti, ss, xi)[0]
        row = dict(lam=lam, right_sign=bool(np.sign(o['gam'][ti]) == ss), gamma_T=o['gam'][ti], se_T=np.sqrt(o['V'][ti, ti]),
                   MB=MB, MB_L=L)
        if reference and min_effect is None:
            row['R_ref'] = reference_multiple(yy, g, t, R, C, lam, lambdas)[0]
        rows.append(row)
    tab = pd.DataFrame(rows)
    k = tab.MB_L.idxmin()
    claim = dict(smallest_bound=float(tab.MB_L[k]), at_lambda=float(tab.lam[k]),
                 sign=s, min_effect=min_effect)
    return tab, claim


def reference_multiple(y, g, t, R, C, lam, candidates=DEFAULT_LAMBDAS):
    """R(lambda) = max over lambda0 != lambda of kappa * m.

    m: |da_R db_C| / max over placebo cells |da_a db_b|, with da, db taken from
       the base row and column of the cell means of h_{lambda0}(y) and the
       treated untreated mean imputed as mu_R0 + mu_0C - mu_00 (m = rho_a in
       a 3-by-2 design).
    kappa = (L_max / L_min) ** |lambda - 2 lambda0|, L the cell means mapped
       back to levels.
    Gives the multiplier that a pure change of scale can manufacture: an M_B
    below R(lambda) is within what the wrong scale alone could produce.
    """
    y = np.asarray(y, float)
    best, detail = -np.inf, None
    for l0 in candidates:
        if abs(l0 - lam) < 1e-9:
            continue
        z = boxcox(y, l0)
        mu = np.array([[z[(g == a) & (t == b)].mean() for b in range(C + 1)]
                       for a in range(R + 1)])
        mu[R, C] = mu[R, 0] + mu[0, C] - mu[0, 0]
        da = mu[:, 0] - mu[0, 0]; db = mu[0, :] - mu[0, 0]
        A = {(a, b): abs(da[a] * db[b]) for a in range(1, R + 1) for b in range(1, C + 1)}
        pl = [v for k, v in A.items() if k != (R, C)]
        m = A[(R, C)] / max(pl) if pl and max(pl) > 0 else np.inf
        L = boxcox_inv(mu, l0)
        kap = (L.max() / L.min()) ** abs(lam - 2 * l0)
        if kap * m > best:
            best, detail = kap * m, dict(lambda0=l0, kappa=kap, m=m)
    return best, detail
