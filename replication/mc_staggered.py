"""Monte Carlo of Ryu (2026e), Table 1, run through gdd.staggered.

DGP (7.1): 30 years; three cohorts of five units treated in years 15, 18, 21;
15 never-treated units in each control group; windows T1=5, T0=4, T2=5;
equal cohort weights.  Usage: python mc_staggered.py [reps] [seed]
"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))
import numpy as np, pandas as pd
from gdd.staggered import gdd_staggered

S, COH, NC, NCTRL = 30, (15, 18, 21), 5, 15
CENTERS = {'homogeneous': [(0.6, 0.3)] * 3,
           'heterogeneous': [(1.2, 0.3), (0.3, 0.3), (-0.6, 0.3)],
           'reversal': [(0.6, 0.3)] * 3}
BETA = (0.3, 0.0, -0.3)


def draw(design, theta, rng):
    s = np.arange(1, S + 1)
    d = np.cumsum(rng.normal(0, 0.3, S))
    f1 = np.linspace(-2, 2, S)
    f2 = np.zeros(S); f2[0] = rng.normal(0, 1 / np.sqrt(1 - 0.64))
    for k in range(1, S):
        f2[k] = 0.8 * f2[k - 1] + rng.normal()
    units = []
    for g, ctr in ((0, (0, 0)), (1, (0.4, -0.3))):
        for _ in range(NCTRL):
            units.append(dict(grp=g, coh=np.nan, ctr=ctr, h=0))
    for k, c in enumerate(COH):
        for _ in range(NC):
            units.append(dict(grp=2, coh=c, ctr=CENTERS[design][k], h=k))
    rows_y, rows_y0 = [], []
    for i, u in enumerate(units):
        a = rng.normal()
        lam = np.array(u['ctr']) + rng.normal(0, 0.5, 2)
        mean = a + d + lam[0] * f1 + lam[1] * f2
        if u['grp'] == 2:
            e = s - u['coh']
            if design == 'reversal':
                mean = mean + BETA[u['h']] * np.minimum(e, 0) + 0.3 * np.maximum(e, 0)
            mean = mean + theta * (s >= u['coh'])
        rows_y.append(mean + rng.normal(0, 1, S)); rows_y0.append(mean)
    n = len(units)
    df = pd.DataFrame({'unit': np.repeat(np.arange(n), S), 'year': np.tile(s, n),
                       'y': np.concatenate(rows_y), 'y_noisefree': np.concatenate(rows_y0),
                       'cohort': np.repeat([u['coh'] for u in units], S),
                       'ctrl': np.repeat(['base' if u['grp'] == 0 else 'placebo' if u['grp'] == 1 else 'treated'
                                          for u in units], S)})
    return df


def one(design, theta, rng):
    df = draw(design, theta, rng)
    kw = dict(unit='unit', time='year', cohort='cohort', control_group='ctrl',
              base_label='base', placebo_label='placebo', T1=5, T0=4, T2=5, sign=-1)
    tgt = gdd_staggered(df, 'y_noisefree', **kw)
    est = gdd_staggered(df, 'y', **kw)
    # targets: breakdown values from the expected cell means (claimed sign -1)
    return dict(MB=tgt['MB'], MB_C=tgt['MB_C'], MB_M=tgt['MB_M'], kappa=tgt['kappa'],
                L_A=est['L_aggregated'], L_C=est['L_cohort_specific'], L_M=est['L_max_cohort'])


if __name__ == '__main__':
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 2026
    rng = np.random.default_rng(seed)
    out = []
    for design in ('homogeneous', 'heterogeneous', 'reversal'):
        for theta in (-2, 0):
            t0 = time.time()
            r = pd.DataFrame([one(design, theta, rng) for _ in range(reps)])
            row = dict(design=design, effect=theta,
                       MB=r.MB.median(), MB_C=r.MB_C.median(), MB_M=r.MB_M.median(),
                       kappa=r.kappa.median(),
                       cov_A=(r.L_A <= r.MB).mean(), cov_C=(r.L_C <= r.MB_C).mean(),
                       cov_M=(r.L_M <= r.MB_M).mean(),
                       med_L_A=r.L_A.median(), med_L_C=r.L_C.median(), med_L_M=r.L_M.median())
            out.append(row)
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()},
                  f"{time.time() - t0:.0f}s", flush=True)
    pd.DataFrame(out).to_csv(os.path.join(os.path.dirname(__file__), f'mc_staggered_{reps}.csv'), index=False)
