"""GDD with a synthetic control group as the base control group.

Reference: Ryu (2026d), "GDD with a Synthetic Control Group".

Steps (Section 8 of the paper)
  1. split the donor pool into parts by a rule fixed before looking at outcomes;
  2. split the pre-treatment years into a far pre-period and a base period;
  3. fit simplex weights on one part by (2.3), using base-period deviations
     only; the other parts are plain-mean placebo control groups;
  4. interactions from the cell means; report M_B with the RMS treated gap in
     the base period (fitted) and the far pre-period (not fitted);
  5. bound M_B holding the synthetic control fixed, with the variance from the
     gaps of the cells the fit does not use (out-of-sample), optionally AR(1);
  6. adverse reading over the codings.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy.optimize import nnls, minimize
from .core import ratio, iut_lower_bound


def simplex_weights(target, donors):
    """argmin ||target - donors @ w||^2  s.t. w >= 0, sum w = 1.
    target: (T,), donors: (T, J)."""
    T, J = donors.shape
    big = 1e3 * (1 + np.abs(donors).max() + np.abs(target).max())
    A = np.vstack([donors, big * np.ones((1, J))])
    b = np.concatenate([target, [big]])
    w, _ = nnls(A, b, maxiter=50 * J + 5000)
    w = np.maximum(w, 0); w /= w.sum()
    # polish on the exact simplex
    f = lambda v: np.sum((target - donors @ v) ** 2)
    r = minimize(f, w, method='SLSQP', bounds=[(0, 1)] * J,
                 constraints=[{'type': 'eq', 'fun': lambda v: v.sum() - 1}],
                 options={'ftol': 1e-14, 'maxiter': 1000})
    if r.success and f(r.x) <= f(w):
        w = np.maximum(r.x, 0); w /= w.sum()
    return w


def _ar1_corr(n, rho):
    i = np.arange(n)
    return rho ** np.abs(i[:, None] - i[None, :])


def gdd_synth(df, y, unit, time, period, treated, sc_donors, placebo_groups,
              base_period, post_period, far_periods, sign=None, xi=0.05,
              variance=('in_sample_only', 'with_in_sample', 'out_of_sample', 'ar1'),
              label=""):
    """Estimate one coding of GDD with a synthetic control group.

    df : long panel (unit, time, y, period label for each time)
    treated : list of treated units (averaged with equal weights)
    sc_donors : units of the part that builds the synthetic control group
    placebo_groups : list of lists of units; each a plain-mean placebo group
    variance : which variance estimates to compute (see module docstring).

    Returns a dict with weights, cells, interactions, M_B, RMS gaps,
    and for each variance option sigma2, (rho) and the normal lower bound.
    """
    Y = df.pivot(index=unit, columns=time, values=y).sort_index(axis=1)
    per_of = df.drop_duplicates(time).set_index(time)[period]
    times = Y.columns.values
    plab = per_of.loc[times].values
    tmap = {base_period: 0}
    for j, p in enumerate(far_periods, 1):
        tmap[p] = j
    C = len(far_periods) + 1
    tmap[post_period] = C
    keep = np.array([p in tmap for p in plab])
    Y = Y.loc[:, keep]; times = times[keep]
    tper = np.array([tmap[p] for p in plab[keep]])
    R = len(placebo_groups) + 1
    groups = [list(sc_donors)] + [list(p) for p in placebo_groups] + [list(treated)]
    if Y.loc[sum(groups, [])].isna().any().any():
        raise ValueError("balanced panel required for the units used")
    base = tper == 0
    # (2.3): treated deviations in base period vs donors' deviations
    tr_path = Y.loc[treated].mean().values
    D0 = Y.loc[sc_donors].values.T                     # (T, J)
    tdev = tr_path[base] - tr_path[base].mean()
    ddev = D0[base] - D0[base].mean(axis=0)
    w = simplex_weights(tdev, ddev)
    paths = [D0 @ w] + [Y.loc[g].mean().values for g in groups[1:]]
    pm = np.array([[p[tper == t].mean() for t in range(C + 1)] for p in paths])
    cells = [(a, b) for a in range(1, R + 1) for b in range(1, C + 1)]
    gam = np.array([(pm[a, b] - pm[a, 0]) - (pm[0, b] - pm[0, 0]) for a, b in cells])
    ti = len(cells) - 1
    s = np.sign(gam[ti]) if sign is None else float(sign)
    # differences and gaps (deviation of the difference from its period mean)
    Dg = {a: paths[a] - paths[0] for a in range(1, R + 1)}
    gap = {}
    for a in range(1, R + 1):
        for b in range(C + 1):
            m = tper == b
            gap[(a, b)] = Dg[a][m] - Dg[a][m].mean()
    w2 = float(w @ w)
    Ng = [None] + [len(g) for g in groups[1:]]
    f = {a: 1.0 / Ng[a] + w2 for a in range(1, R + 1)}
    rms_fit = float(np.sqrt(np.mean(gap[(R, 0)] ** 2)))
    rms_far = [float(np.sqrt(np.mean(gap[(R, b)] ** 2))) for b in range(1, C)]
    # Table 2 of Ryu (2026d): use the gaps of the cells the fit does not use and
    # that hold no treatment: treated far pre-periods, placebo far pre-periods
    # and placebo post-period.  Base-period gaps (treated or placebo) are out.
    out_cells = [(a, b) for a in range(1, R + 1) for b in range(1, C + 1) if (a, b) != (R, C)]
    res = dict(label=label, weights=pd.Series(w, index=sc_donors), cells=cells, gamma=gam,
               MB=ratio(gam, ti), sign=s, rms_gap_base=rms_fit, rms_gap_far=rms_far,
               norm_w2=w2, bounds={}, sigma2={}, rho=None)
    T_t = np.array([(tper == b).sum() for b in range(C + 1)])

    def cov_matrix(sig2, Rm):
        # Cov(gam_gt, gam_hu) = sig2 * c_gh * a_gt' R a_hu
        def avec(b):
            return (tper == b) / T_t[b] - (tper == 0) / T_t[0]
        V = np.zeros((len(cells), len(cells)))
        for i, (a, b) in enumerate(cells):
            for j, (c, d) in enumerate(cells):
                cgh = f[a] if a == c else w2
                V[i, j] = sig2 * cgh * avec(b) @ Rm @ avec(d)
        return V

    def pooled(cellset):
        num = sum(np.sum(gap[k] ** 2) / f[k[0]] for k in cellset)
        dfree = sum(len(gap[k]) - 1 for k in cellset)
        return num / dfree

    I = np.eye(len(tper))
    opts = {'in_sample_only': [(R, 0)], 'out_of_sample': out_cells,
            'with_in_sample': out_cells + [(R, 0)]}
    for v in variance:
        if v in opts:
            sig2 = pooled(opts[v]); Rm = I
        elif v == 'ar1':
            # pooled no-intercept AR(1) on the scaled out-of-sample gaps
            xs, ys = [], []
            for k in out_cells:
                z = gap[k] / np.sqrt(f[k[0]])
                xs.append(z[:-1]); ys.append(z[1:])
            xs = np.concatenate(xs); ys = np.concatenate(ys)
            rho = float(xs @ ys / (xs @ xs))
            rho = min(max(rho, -0.99), 0.99)
            res['rho'] = rho
            num = sum(np.sum(gap[k] ** 2) / f[k[0]] for k in out_cells)
            den = 0.0
            for k in out_cells:
                n = len(gap[k]); Rk = _ar1_corr(n, rho)
                den += n - Rk.sum() / n          # E sum of squared demeaned AR(1) noise / sig2
            sig2 = num / den
            # correlation over the full calendar (blocks adjacent in time)
            Rm = _ar1_corr(len(tper), rho)
        else:
            raise ValueError(v)
        V = cov_matrix(sig2, Rm)
        res['sigma2'][v] = sig2
        res['bounds'][v] = iut_lower_bound(gam, V, ti, s, xi)[0]
        res.setdefault('V', {})[v] = V
    return res


def gdd_synth_adverse(df, y, unit, time, period, treated, parts, base_period,
                      post_period, far_periods, **kw):
    """Run every coding: each part in turn builds the synthetic control group,
    the others are placebo groups.  parts: dict name -> list of units.
    Returns (results by coding, adverse bound by variance option)."""
    results = {}
    for name, units in parts.items():
        others = [u for n, u in parts.items() if n != name]
        results[name] = gdd_synth(df, y, unit, time, period, treated, units, others,
                                  base_period, post_period, far_periods,
                                  label=f"SC from {name}", **kw)
    keys = next(iter(results.values()))['bounds'].keys()
    adverse = {k: min(r['bounds'][k] for r in results.values()) for k in keys}
    return results, adverse
