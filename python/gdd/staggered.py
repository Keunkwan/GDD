"""GDD for staggered adoption.

Reference: Ryu (2026e), "GDD for Staggered Adoption".

Each cohort (units first treated in the same year c) gets a 3-by-3 design in
event time against two groups of never-treated units: the base control group
(g = 0) and the placebo control group (g = 1).  Windows, the same for every
cohort: far pre-period F (T1 years), base period B (T0 years just before
treatment), post-treatment period E (first T2 years from treatment).

The cohorts' designs are averaged with weights omega fixed in advance
(Lemma 1).  Three breakdown values:
    aggregated       M_B   = |g22| / P,           P   = max_p |sum_c w_c g_pc|
    cohort-specific  M_B^C = |g22| / sum_c w_c P_c
    max cohort       M_B^M = |g22| / max_c P_c
nested M_B^M <= M_B^C <= M_B; cancellation index kappa = sum_c w_c P_c / P.
Lower bounds invert 6, 6^C and 6C one-sided tests (intersection-union), with
the covariance clustered by unit across all cohorts' designs.
"""
from __future__ import annotations
import itertools
import numpy as np
import pandas as pd
from .core import first_failure
from scipy.stats import norm

PLACEBOS = ['corner (1,1)', 'group (1,2)', 'time (2,1)']


def _unit_period_means(Y, years, c, T1, T0, T2, post_years=None):
    yrs = {0: [c - T0 + k for k in range(T0)],
           1: [c - T0 - T1 + k for k in range(T1)],
           2: post_years if post_years is not None else [c + k for k in range(T2)]}
    if not all(set(v) <= set(years) for v in yrs.values()):
        return None
    return {t: Y[v].mean(axis=1) for t, v in yrs.items()}


def _cohort_design(Y, units_g, c, T1, T0, T2, post_years=None):
    """interactions (g11, g12, g21, g22) of cohort c and each unit's
    influence on them (for the clustered covariance)."""
    m = _unit_period_means(Y, Y.columns, c, T1, T0, T2, post_years)
    if m is None:
        return None
    d1 = m[1] - m[0]; d2 = m[2] - m[0]          # unit-level changes from the base period
    mean = {g: (d1.loc[u].mean(), d2.loc[u].mean()) for g, u in units_g.items()}
    gam = np.array([mean[1][0] - mean[0][0], mean[1][1] - mean[0][1],
                    mean[2][0] - mean[0][0], mean[2][1] - mean[0][1]])
    infl = {}
    sgn = {0: -1.0, 1: 1.0, 2: 1.0}
    for g, u in units_g.items():
        n = len(u)
        e1 = (d1.loc[u] - mean[g][0]) / n * sgn[g]
        e2 = (d2.loc[u] - mean[g][1]) / n * sgn[g]
        for i in u:
            v = np.zeros(4)
            if g == 0:
                v[:] = [e1[i], e2[i], e1[i], e2[i]]
            elif g == 1:
                v[0], v[1] = e1[i], e2[i]
            else:
                v[2], v[3] = e1[i], e2[i]
            infl[i] = v
    return gam, infl


def _cohort_specific_ineqs(C, w, s):
    """yield (A, B) on the stacked vector (4C,) for the 6^C inequalities."""
    choices = [(p, a) for p in range(3) for a in (-1.0, 1.0)]
    A = np.zeros(4 * C)
    for c in range(C):
        A[4 * c + 3] = s * w[c]
    for combo in itertools.product(choices, repeat=C):
        B = np.zeros(4 * C)
        for c, (p, a) in enumerate(combo):
            B[4 * c + p] = -a * w[c]
        yield A, B


def _min_bound(pairs, v, V, z):
    best = np.inf
    for A, B in pairs:
        m = first_failure(A @ v, B @ v, A @ V @ A, A @ V @ B, B @ V @ B, z)
        best = min(best, m)
        if best == 0:
            break
    return best


def gdd_staggered(df, y, unit, time, cohort, control_group, base_label, placebo_label,
                  T1, T0, T2, weights='equal', sign=None, xi=0.05, horizons=False,
                  max_cohort_specific=7, small_sample=True):
    """GDD for staggered adoption, one coding of the never-treated units.

    df : balanced long panel
    cohort : column with the first treatment year (NaN for never treated)
    control_group : column labelling never-treated units (base_label /
        placebo_label); its value is ignored for treated units
    weights : 'equal', 'size' (cohort size), or dict cohort -> weight
    horizons : also compute bounds at each single post-treatment event time
        and their minimum (Ryu 2026e, Section 6.3)
    max_cohort_specific : skip the 6^C enumeration above this many cohorts
        (merge adjacent cohorts instead)
    """
    Y = df.pivot(index=unit, columns=time, values=y)
    info = df.drop_duplicates(unit).set_index(unit)
    nt = info[cohort].isna()
    base_u = list(info.index[nt & (info[control_group] == base_label)])
    plac_u = list(info.index[nt & (info[control_group] == placebo_label)])
    cohorts = sorted(info.loc[~nt, cohort].unique())
    designs, used, sizes = [], [], []
    for c in cohorts:
        tu = list(info.index[info[cohort] == c])
        out = _cohort_design(Y, {0: base_u, 1: plac_u, 2: tu}, int(c), T1, T0, T2)
        if out is None:
            continue
        designs.append(out); used.append(int(c)); sizes.append(len(tu))
    C = len(used)
    if C == 0:
        raise ValueError("no cohort has all its window years inside the sample")
    if weights == 'equal':
        w = np.full(C, 1.0 / C)
    elif weights == 'size':
        w = np.array(sizes, float) / sum(sizes)
    else:
        w = np.array([weights[c] for c in used], float); w = w / w.sum()

    def stack(designs):
        v = np.concatenate([d[0] for d in designs])
        units = sorted(set().union(*[d[1].keys() for d in designs]), key=str)
        Psi = np.zeros((len(units), 4 * len(designs)))
        for k, d in enumerate(designs):
            for j, u in enumerate(units):
                if u in d[1]:
                    Psi[j, 4 * k:4 * k + 4] = d[1][u]
        G = len(units)
        V = Psi.T @ Psi * (G / (G - 1) if small_sample and G > 1 else 1.0)
        return v, V

    z = norm.ppf(1 - xi)

    def analyze(designs):
        v, V = stack(designs)
        Agg = np.kron(w[None, :], np.eye(4))           # (4, 4C)
        g = Agg @ v; Vg = Agg @ V @ Agg.T
        s = np.sign(g[3]) if sign is None else float(sign)
        gc = v.reshape(C, 4)
        Pc = np.abs(gc[:, :3]).max(axis=1)
        P = np.abs(g[:3]).max()
        res = dict(gamma=g, se=np.sqrt(np.diag(Vg)), cohort_gamma=gc, P_c=Pc,
                   MB=abs(g[3]) / P, MB_C=abs(g[3]) / (w @ Pc), MB_M=abs(g[3]) / Pc.max(),
                   kappa=(w @ Pc) / P, M_cohort=np.abs(gc[:, 3]) / Pc, sign=s)
        # aggregated: 6 inequalities on the aggregated vector
        A0 = s * Agg[3]
        agg_pairs = [(A0, -a * Agg[p]) for p in range(3) for a in (-1.0, 1.0)]
        res['L_aggregated'] = _min_bound(agg_pairs, v, V, z)
        # max cohort: 6C inequalities
        mx = []
        for c in range(C):
            for p in range(3):
                for a in (-1.0, 1.0):
                    B = np.zeros(4 * C); B[4 * c + p] = -a
                    mx.append((A0, B))
        res['L_max_cohort'] = _min_bound(mx, v, V, z)
        if C <= max_cohort_specific:
            res['L_cohort_specific'] = _min_bound(_cohort_specific_ineqs(C, w, s), v, V, z)
        else:
            res['L_cohort_specific'] = np.nan
        res['V'] = V
        return res

    res = analyze(designs)
    res.update(cohorts=used, weights=w, sizes=sizes)
    if horizons:
        rows = []
        for e in range(T2):
            ds = [_cohort_design(Y, {0: base_u, 1: plac_u,
                                     2: list(info.index[info[cohort] == c])},
                                 c, T1, T0, T2, post_years=[c + e]) for c in used]
            r = analyze(ds)
            rows.append(dict(event_time=e, gamma_T=r['gamma'][3], MB=r['MB'], MB_C=r['MB_C'],
                             MB_M=r['MB_M'], L_aggregated=r['L_aggregated'],
                             L_cohort_specific=r['L_cohort_specific'],
                             L_max_cohort=r['L_max_cohort']))
        hz = pd.DataFrame(rows)
        res['horizons'] = hz
        res['L_min_over_horizons'] = {k: hz[k].min() for k in
                                      ('L_aggregated', 'L_cohort_specific', 'L_max_cohort')}
    return res


def event_study(df, y, unit, time, cohort, control_group, base_label, placebo_label,
                T1, T0, T2, weights='equal'):
    """Aggregated treatment and placebo event studies, delta_{g,e} for
    g = 2 (cohorts) and g = 1 (placebo control group), e = -T0-T1 .. T2-1."""
    Y = df.pivot(index=unit, columns=time, values=y)
    info = df.drop_duplicates(unit).set_index(unit)
    nt = info[cohort].isna()
    base_u = list(info.index[nt & (info[control_group] == base_label)])
    plac_u = list(info.index[nt & (info[control_group] == placebo_label)])
    cohorts = sorted(int(c) for c in info.loc[~nt, cohort].unique())
    years = set(Y.columns)
    rows, ws = [], []
    for c in cohorts:
        need = range(c - T0 - T1, c + T2)
        if not set(need) <= years:
            continue
        tu = list(info.index[info[cohort] == c])
        b = [c - T0 + k for k in range(T0)]
        gm = {g: Y.loc[u] for g, u in ((0, base_u), (1, plac_u), (2, tu))}
        base = {g: gm[g][b].mean(axis=1).mean() for g in gm}
        d = {}
        for e in range(-T0 - T1, T2):
            yr = c + e
            ch = {g: gm[g][yr].mean() - base[g] for g in gm}
            d[e] = (ch[2] - ch[0], ch[1] - ch[0])
        rows.append(d); ws.append(len(tu))
    ws = np.full(len(rows), 1.0 / len(rows)) if weights == 'equal' else np.array(ws) / sum(ws)
    out = []
    for e in rows[0]:
        out.append(dict(event_time=e, treated=sum(w * r[e][0] for w, r in zip(ws, rows)),
                        placebo=sum(w * r[e][1] for w, r in zip(ws, rows))))
    return pd.DataFrame(out)
