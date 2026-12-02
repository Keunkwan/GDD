"""Core GDD: the R-by-C design, the long and short regressions, the two
multipliers M_B and M_H, and their one-sided lower confidence bounds
(normal, cluster bootstrap-t and Conley-Taber type).

Reference: Ryu (2026a), "Generalized Difference-in-Differences: Extending
Honest DiD through an Asymmetric LASSO Penalty"; inference details as in
Ryu (2026b).

Cell convention
---------------
Groups g = 0..R and periods t = 0..C.
  g = 0      base control group (the untreated group nearest the treated one)
  g = 1..R-1 placebo control groups
  g = R      treated group
  t = 0      base period (the pre-treatment period just before treatment)
  t = 1..C-1 far pre-periods
  t = C      post-treatment period
Every interaction is measured from the base cell (0, 0); the treated cell is
(R, C).  A 3-by-2 design (e.g. Card-Krueger) has C = 1; a 2-by-3 design
(Honest DiD) has R = 1.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from dataclasses import dataclass, field
from scipy.stats import norm

__all__ = ["GDDResult", "fit_cells", "gdd", "gdd_adverse", "first_failure",
           "iut_lower_bound", "make_cells"]


# --------------------------------------------------------------------------
# design and regressions
# --------------------------------------------------------------------------
def _design(g, t, R, C, X=None):
    n = len(g)
    cols = [np.ones(n)]
    cols += [(g == a).astype(float) for a in range(1, R + 1)]
    cols += [(t == b).astype(float) for b in range(1, C + 1)]
    if X is not None:
        cols += [np.asarray(X, float).reshape(n, -1)[:, j]
                 for j in range(np.asarray(X).reshape(n, -1).shape[1])]
    W = np.column_stack(cols)
    cells = [(a, b) for a in range(1, R + 1) for b in range(1, C + 1)]
    Z = np.column_stack([((g == a) & (t == b)).astype(float) for a, b in cells])
    return W, Z, cells


def _cluster_meat(scores, cl):
    u, inv = np.unique(cl, return_inverse=True)
    S = np.zeros((len(u), scores.shape[1]))
    np.add.at(S, inv, scores)
    return S.T @ S, len(u)


def fit_cells(y, g, t, cl, R, C, X=None, w=None):
    """Long regression (all interactions together) and the short-regression
    coefficients b = Omega gamma, with CR1 cluster-robust covariances.

    Returns dict with gam, V (long), b, Vb (short), cells, G (Gram matrix of
    residualized interactions), n_cells, n_clusters.
    """
    y = np.asarray(y, float); g = np.asarray(g, int); t = np.asarray(t, int)
    cl = np.asarray(cl)
    W, Z, cells = _design(g, t, R, C, X)
    sw = np.ones(len(y)) if w is None else np.sqrt(np.asarray(w, float))
    Xf = np.column_stack([W, Z])
    Xw, yw = Xf * sw[:, None], y * sw
    XtX_inv = np.linalg.pinv(Xw.T @ Xw)
    beta = XtX_inv @ Xw.T @ yw
    e = yw - Xw @ beta
    k = W.shape[1]
    gam = beta[k:]
    Ww, Zw = W * sw[:, None], Z * sw[:, None]
    Zt = Zw - Ww @ np.linalg.lstsq(Ww, Zw, rcond=None)[0]
    G = Zt.T @ Zt
    Om = G / np.diag(G)[:, None]          # b = Om @ gam (omitted-variable identity)
    b = Om @ gam
    meat, nG = _cluster_meat(Xw * e[:, None], cl)
    N, K = len(y), Xf.shape[1]
    fac = nG / (nG - 1) * (N - 1) / (N - K) if nG > 1 else 1.0
    Vfull = fac * XtX_inv @ meat @ XtX_inv
    V = Vfull[k:, k:]
    n_cells = {(a, bb): int(((g == a) & (t == bb)).sum())
               for a in range(R + 1) for bb in range(C + 1)}
    return dict(gam=gam, V=V, b=b, Vb=Om @ V @ Om.T, cells=cells, G=G, Om=Om,
                n_cells=n_cells, n_clusters=nG)


def ratio(v, ti):
    v = np.asarray(v, float)
    pl = np.abs(np.delete(v, ti))
    P = pl.max() if pl.size else 0.0
    if P == 0:
        return np.inf if v[ti] != 0 else np.nan
    return abs(v[ti]) / P


# --------------------------------------------------------------------------
# inequalities and the first multiplier at which a test fails
# --------------------------------------------------------------------------
def _inequalities(n, ti, s):
    """(A, B) pairs: claim  A.v + M * B.v > 0, i.e. s v_T + a M v_P > 0."""
    out = []
    for p in range(n):
        if p == ti:
            continue
        for a in (-1.0, 1.0):
            A = np.zeros(n); A[ti] = s
            B = np.zeros(n); B[p] = a
            out.append((A, B, (p, a)))
    return out


def first_failure(a, b, p, q, r, z):
    """Smallest M >= 0 at which  (a + b M) / sqrt(p + 2 q M + r M^2) < z.

    Exact: f(M) = a + bM - z sqrt(var(M)) changes sign only at a root of the
    squared equation with a + bM >= 0.  Returns np.inf if the test never fails.
    """
    var0 = max(p, 0.0)
    if a - z * np.sqrt(var0) <= 0:          # fails (or ties) already at M = 0
        return 0.0
    A2 = b * b - z * z * r
    B2 = 2 * (a * b - z * z * q)
    C2 = a * a - z * z * p
    roots = []
    if abs(A2) < 1e-14:
        if abs(B2) > 1e-14:
            roots = [-C2 / B2]
    else:
        disc = B2 * B2 - 4 * A2 * C2
        if disc >= 0:
            sq = np.sqrt(disc)
            roots = [(-B2 - sq) / (2 * A2), (-B2 + sq) / (2 * A2)]
    cand = sorted(m for m in roots if m > 0 and a + b * m >= -1e-12)
    for m in cand:
        # confirm a genuine sign change just after m
        eps = 1e-9 * max(1.0, m)
        vm = p + 2 * q * (m + eps) + r * (m + eps) ** 2
        if a + b * (m + eps) - z * np.sqrt(max(vm, 0)) < 0:
            return float(m)
    # f may also fail where the variance vanishes; otherwise never fails
    return np.inf


def iut_lower_bound(v, V, ti, sign=None, xi=0.05, z=None, ineqs=None):
    """Normal lower confidence bound: smallest M at which some one-sided
    t-test of  s v_T +- M v_P > 0  fails to reject (intersection-union)."""
    v = np.asarray(v, float); V = np.asarray(V, float)
    s = np.sign(v[ti]) if sign is None else float(sign)
    if s == 0:
        return 0.0, None
    z = norm.ppf(1 - xi) if z is None else z
    ineqs = _inequalities(len(v), ti, s) if ineqs is None else ineqs
    best, arg = np.inf, None
    for A, B, lab in ineqs:
        m = first_failure(A @ v, B @ v, A @ V @ A, A @ V @ B, B @ V @ B, z)
        if m < best:
            best, arg = m, lab
    return best, arg


def _grid_first_failure(f, crit, Mmax=200.0):
    grid = np.concatenate([np.linspace(0, 10, 501), np.linspace(10, Mmax, 191)[1:]])
    fv, cv = f(grid), crit(grid)
    bad = np.where(fv <= cv)[0]
    if len(bad) == 0:
        return np.inf
    i = bad[0]
    if i == 0:
        return 0.0
    lo, hi = grid[i - 1], grid[i]
    for _ in range(40):
        mid = (lo + hi) / 2
        if f(np.array([mid]))[0] <= crit(np.array([mid]))[0]:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


# --------------------------------------------------------------------------
# resampling bounds
# --------------------------------------------------------------------------
def _boot_t_bound(v, V, draws_v, draws_V, ti, s, xi):
    """Bootstrap-t: critical value of each test = (1-xi) quantile of the
    recentred studentized statistic (c* - c_hat) / se*(M)."""
    best = np.inf
    for A, B, _ in _inequalities(len(v), ti, s):
        a, b = A @ v, B @ v
        va, vb = draws_v @ A, draws_v @ B
        pa = np.einsum('i,kij,j->k', A, draws_V, A)
        pq = np.einsum('i,kij,j->k', A, draws_V, B)
        pr = np.einsum('i,kij,j->k', B, draws_V, B)
        se0 = lambda M: np.sqrt(A @ V @ A + 2 * M * (A @ V @ B) + M * M * (B @ V @ B))

        def f(M):
            return (a + b * M) / se0(M)

        def crit(M):
            M = np.atleast_1d(M)
            cs = va[:, None] + vb[:, None] * M[None, :]
            ch = a + b * M
            se = np.sqrt(np.maximum(pa[:, None] + 2 * pq[:, None] * M + pr[:, None] * M ** 2, 1e-300))
            return np.quantile((cs - ch[None, :]) / se, 1 - xi, axis=0)
        best = min(best, _grid_first_failure(f, crit))
    return best


def _percentile_bound(v, draws_v, ti, s, xi):
    """Conley-Taber type: reject when the observed combination exceeds the
    (1-xi) quantile of its simulated errors (draw minus original)."""
    best = np.inf
    err = draws_v - v[None, :]
    for A, B, _ in _inequalities(len(v), ti, s):
        a, b = A @ v, B @ v
        ea, eb = err @ A, err @ B

        def f(M):
            return a + b * np.atleast_1d(M)

        def crit(M):
            M = np.atleast_1d(M)
            return np.quantile(ea[:, None] + eb[:, None] * M[None, :], 1 - xi, axis=0)
        best = min(best, _grid_first_failure(f, crit))
    return best


def _cluster_bootstrap(y, g, t, cl, R, C, X, w, B, rng):
    u = np.unique(cl)
    idx = {c: np.where(cl == c)[0] for c in u}
    strata = {}
    for c in u:
        strata.setdefault(int(g[idx[c][0]]), []).append(c)
    out_v, out_V, out_b, out_Vb = [], [], [], []
    for _ in range(B):
        pick = []
        for cs in strata.values():
            pick += list(rng.choice(cs, size=len(cs), replace=True))
        rows = np.concatenate([idx[c] for c in pick])
        newcl = np.concatenate([np.full(len(idx[c]), j) for j, c in enumerate(pick)])
        o = fit_cells(y[rows], g[rows], t[rows], newcl, R, C,
                      None if X is None else np.asarray(X)[rows],
                      None if w is None else np.asarray(w)[rows])
        out_v.append(o['gam']); out_V.append(o['V']); out_b.append(o['b']); out_Vb.append(o['Vb'])
    return (np.array(out_v), np.array(out_V), np.array(out_b), np.array(out_Vb))


def _conley_taber(y, g, t, cl, R, C, B, rng, w=None):
    """Conley-Taber-type draws on unit-period means (Ryu 2026b).

    Untreated clusters are resampled within their group; every treated
    cluster is held fixed and borrows the noise of a random donor: the donor's
    period means as deviations from its own group's means, scaled by
    sqrt(G_h/(G_h-1)), taken as changes from the base period.  Returns the
    original interactions and the B simulated ones."""
    df = pd.DataFrame({'y': y, 'g': g, 't': t, 'cl': cl, 'w': 1.0 if w is None else w})
    df['yw'] = df.y * df.w
    m = df.groupby(['cl', 't']).agg(yw=('yw', 'sum'), w=('w', 'sum'), g=('g', 'first'))
    wide = (m.yw / m.w).unstack('t').reindex(columns=range(C + 1))
    if wide.isna().any().any():
        raise ValueError("every cluster must be observed in every period")
    grp = m.g.groupby('cl').first().loc[wide.index].to_numpy()
    W = wide.to_numpy()
    gmean = {a: W[grp == a].mean(axis=0) for a in range(R + 1)}

    def contrasts(gm):
        return np.array([(gm[a][..., b] - gm[a][..., 0]) - (gm[0][..., b] - gm[0][..., 0])
                         for a in range(1, R + 1) for b in range(1, C + 1)]).T
    v0 = contrasts(gmean)
    devs = []
    for a in range(R):
        Wa = W[grp == a]; Gh = len(Wa)
        devs.append((Wa - Wa.mean(axis=0)) * (np.sqrt(Gh / (Gh - 1)) if Gh > 1 else 0.0))
    dev = np.vstack(devs)
    dchg = dev - dev[:, [0]]                       # changes from the base period
    draws_gm = {}
    for a in range(R):
        Wa = W[grp == a]
        idx = rng.integers(len(Wa), size=(B, len(Wa)))
        draws_gm[a] = Wa[idx].mean(axis=1)
    Wt = W[grp == R]
    pick = rng.integers(len(dev), size=(B, len(Wt)))
    draws_gm[R] = (Wt[None, :, :] + dchg[pick]).mean(axis=1)
    return v0, contrasts(draws_gm)


# --------------------------------------------------------------------------
# user-facing
# --------------------------------------------------------------------------
@dataclass
class GDDResult:
    cells: list
    gamma: np.ndarray
    se_gamma: np.ndarray
    b: np.ndarray
    se_b: np.ndarray
    MB: float
    MH: float
    sign: float
    bounds: dict = field(default_factory=dict)
    binding: dict = field(default_factory=dict)
    n_cells: dict = field(default_factory=dict)
    n_clusters: int = 0
    V: np.ndarray = None
    Vb: np.ndarray = None
    label: str = ""

    def table(self):
        rows = []
        R = max(a for a, _ in self.cells); C = max(b for _, b in self.cells)
        for k, (a, b) in enumerate(self.cells):
            kind = 'treatment' if (a, b) == (R, C) else (
                'time placebo' if a == R else 'group placebo' if b == C else 'corner placebo')
            rows.append(dict(cell=f"({a},{b})", kind=kind, gamma=self.gamma[k],
                             se_gamma=self.se_gamma[k], b_short=self.b[k], se_b=self.se_b[k]))
        return pd.DataFrame(rows)

    def summary(self):
        out = {'label': self.label, 'MB': self.MB, 'MH': self.MH, 'sign': self.sign}
        out.update(self.bounds)
        return out

    def __repr__(self):
        lines = [f"GDD result {self.label}".rstrip(),
                 self.table().to_string(index=False, float_format=lambda x: f"{x: .4f}"),
                 f"M_B = {self.MB:.3f}   M_H = {self.MH:.3f}   claimed sign = {int(self.sign):+d}"]
        for k, v in self.bounds.items():
            lines.append(f"  {k:<18s} {v:.3f}")
        return "\n".join(lines)


def make_cells(df, group, period, base_group, treated_group, base_period, post_period,
               placebo_groups=(), far_periods=()):
    """Map user labels to the (g, t) indices of the GDD design.

    placebo_groups / far_periods are ordered lists of labels (may be empty).
    Rows whose labels are not listed are dropped.
    """
    gmap = {base_group: 0}
    for j, lab in enumerate(placebo_groups, 1):
        gmap[lab] = j
    R = len(placebo_groups) + 1
    gmap[treated_group] = R
    tmap = {base_period: 0}
    for j, lab in enumerate(far_periods, 1):
        tmap[lab] = j
    C = len(far_periods) + 1
    tmap[post_period] = C
    d = df[df[group].isin(gmap) & df[period].isin(tmap)].copy()
    d['_g'] = d[group].map(gmap).astype(int)
    d['_t'] = d[period].map(tmap).astype(int)
    return d, R, C


def gdd(df, y, group, period, cluster, base_group, treated_group, base_period,
        post_period, placebo_groups=(), far_periods=(), sign=None, xi=0.05,
        covariates=None, weights=None, bootstrap=0, conley_taber=0,
        conley_taber_sets=1, seed=1, label=""):
    """Estimate a GDD design and its lower confidence bounds.

    Parameters
    ----------
    df : long DataFrame, one row per observation (unit x year, store x wave ...)
    y, group, period, cluster : column names
    base_group, treated_group, placebo_groups : group labels (see make_cells)
    base_period, post_period, far_periods : period labels
    sign : claimed sign of the effect (+1/-1), fixed in advance. If None the
        sign of the treatment interaction is used (fine for description,
        not for a pre-registered claim).
    bootstrap : number of stratified cluster bootstrap-t draws (0 = skip)
    conley_taber : number of Conley-Taber-type draws (0 = skip)
    conley_taber_sets : repeat the Conley-Taber bound on this many independent
        sets of draws and report the median (Ryu 2026b uses 20 sets for
        Proposition 99, where few donors make one set noisy)
    """
    d, R, C = make_cells(df, group, period, base_group, treated_group, base_period,
                         post_period, placebo_groups, far_periods)
    d = d.dropna(subset=[y] + list(covariates or []) + ([weights] if weights else []))
    yy = d[y].to_numpy(float); g = d['_g'].to_numpy(); t = d['_t'].to_numpy()
    cl = d[cluster].to_numpy()
    X = None if not covariates else d[list(covariates)].to_numpy(float)
    w = None if weights is None else d[weights].to_numpy(float)
    o = fit_cells(yy, g, t, cl, R, C, X, w)
    ti = len(o['cells']) - 1
    s = float(np.sign(o['gam'][ti])) if sign is None else float(sign)
    res = GDDResult(cells=o['cells'], gamma=o['gam'], se_gamma=np.sqrt(np.diag(o['V'])),
                    b=o['b'], se_b=np.sqrt(np.diag(o['Vb'])),
                    MB=ratio(o['gam'], ti), MH=ratio(o['b'], ti), sign=s,
                    n_cells=o['n_cells'], n_clusters=o['n_clusters'], V=o['V'], Vb=o['Vb'],
                    label=label)
    for nm, v, V in (('MB', o['gam'], o['V']), ('MH', o['b'], o['Vb'])):
        L, arg = iut_lower_bound(v, V, ti, s, xi)
        res.bounds[f'{nm}_L_normal'] = L
        res.binding[f'{nm}_L_normal'] = None if arg is None else (o['cells'][arg[0]], arg[1])
    rng = np.random.default_rng(seed)
    if bootstrap:
        bv, bV, bb, bVb = _cluster_bootstrap(yy, g, t, cl, R, C, X, w, bootstrap, rng)
        res.bounds['MB_L_bootstrap'] = _boot_t_bound(o['gam'], o['V'], bv, bV, ti, s, xi)
        res.bounds['MH_L_bootstrap'] = _boot_t_bound(o['b'], o['Vb'], bb, bVb, ti, s, xi)
    if conley_taber:
        if X is not None:
            raise ValueError("Conley-Taber-type bound is implemented without covariates")
        vals = []
        for _ in range(conley_taber_sets):
            v0, dr = _conley_taber(yy, g, t, cl, R, C, conley_taber, rng, w)
            vals.append(_percentile_bound(v0, dr, ti, s, xi))
        res.bounds['MB_L_conley_taber'] = float(np.median(vals))
    return res


def gdd_adverse(df, codings, **kw):
    """Run several codings (each a dict of the label arguments of `gdd`) and
    report the adverse reading: the smallest bound of each kind."""
    results = [gdd(df, **{**kw, **c}) for c in codings]
    keys = set().union(*[r.bounds.keys() for r in results])
    adverse = {k: min(r.bounds.get(k, np.inf) for r in results) for k in keys}
    return results, adverse
