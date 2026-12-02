"""Reproduce the numbers of Ryu (2026a-e) with the Python package and write
REPRODUCTION.md (paper value vs. reproduced value).

Usage: python reproduce.py [--fast]
  --fast  skips the Conley-Taber bounds (20 sets x 1,999 draws) and the
          staggered Monte Carlo (6 x 1,000 replications); about 30 seconds.
"""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'python'))
import numpy as np, pandas as pd
from gdd import gdd, load_prop99, load_card_krueger, load_castle
from gdd.boxcox import boxcox_profile
from gdd.synth import gdd_synth_adverse

FAST = '--fast' in sys.argv
rows = []


def add(paper, item, target, got, tol=0.005):
    ok = abs(round(got, 2) - target) <= tol + 1e-9 if np.isfinite(got) else False
    rows.append(dict(paper=paper, item=item, paper_value=target, reproduced=round(float(got), 2),
                     match='yes' if ok else 'no'))


p99, ck, cs = load_prop99(), load_card_krueger(), load_castle()

# ---------------- 2026a: Appendix A.3.3 ----------------
cells = [(1, 1), (1, 2), (2, 1), (2, 2)]
Om = np.array([[1.0 if a == c and b == d else -0.5 if (a == c or b == d) else 0.25
                for (c, d) in cells] for (a, b) in cells])
for gam, MB, MH in (((0.3, 1, 1, 1.2), 1.2, 0.55), ((0.4, -1.1, -1, 1), 0.91, 1.05)):
    g = np.array(gam); b = Om @ g
    add('2026a', f'A.3.3 gamma={gam}: M_B', MB, abs(g[3]) / np.abs(g[:3]).max())
    add('2026a', f'A.3.3 gamma={gam}: M_H', MH, abs(b[3]) / np.abs(b[:3]).max())

# ---------------- 2026b: Table 1 (Proposition 99) ----------------
T1 = {('packs', 'West'): dict(g=[-11.50, 3.46, 2.12, -18.47], b=[-15.06, 11.96, 23.68, -27.35], MB=1.61, MH=1.16,
                              LN=0.71, LHN=1.09, LB=0.36, LHB=0.74, CT=0.00),
      ('packs', 'nonWest'): dict(g=[11.50, -3.46, 13.63, -21.93], b=[12.66, -8.60, 23.68, -27.35], MB=1.61, MH=1.16,
                                 LN=1.15, LHN=1.09, LB=0.93, LHB=0.72, CT=0.16),
      ('log_packs', 'West'): dict(MB=2.81, MH=1.30, LN=1.98, LHN=1.26, LB=1.70, LHB=1.26, CT=1.21),
      ('log_packs', 'nonWest'): dict(MB=2.69, MH=1.30, LN=2.32, LHN=1.26, LB=2.34, LHB=1.26, CT=1.48)}
for (y, base), t in T1.items():
    pl = 'nonWest' if base == 'West' else 'West'
    r = gdd(p99, y, 'region', 'period', 'state', base, 'California', 'base', 'post', [pl], ['far'],
            sign=-1, bootstrap=1999, conley_taber=0 if FAST else 1999, conley_taber_sets=20, seed=1)
    tag = f'P99 {y}, base {base}'
    for k, lab in enumerate(['corner', 'group', 'time', 'treatment']):
        if 'g' in t:
            add('2026b', f'{tag}: gamma {lab}', t['g'][k], r.gamma[k])
            add('2026b', f'{tag}: b {lab}', t['b'][k], r.b[k])
    add('2026b', f'{tag}: M_B', t['MB'], r.MB); add('2026b', f'{tag}: M_H', t['MH'], r.MH)
    add('2026b', f'{tag}: normal bound M_B', t['LN'], r.bounds['MB_L_normal'])
    add('2026b', f'{tag}: normal bound M_H', t['LHN'], r.bounds['MH_L_normal'])
    add('2026b', f'{tag}: bootstrap bound M_B (seed 1)', t['LB'], r.bounds['MB_L_bootstrap'])
    add('2026b', f'{tag}: bootstrap bound M_H (seed 1)', t['LHB'], r.bounds['MH_L_bootstrap'])
    if not FAST:
        add('2026b', f'{tag}: Conley-Taber bound (median of 20 sets)', t['CT'], r.bounds['MB_L_conley_taber'], tol=0.03)

# ---------------- 2026b: Table 2 (Card-Krueger) ----------------
for base, pl, t in (('PA1', 'PA2', dict(MB=1.50, MH=2.73, LN=0.67, LHN=0.31, LB=0.70, LHB=0.40)),
                    ('PA2', 'PA1', dict(MB=0.50, MH=0.66, LN=0.00, LHN=0.17, LB=0.00, LHB=0.20))):
    r = gdd(ck, 'fte', 'area', 'wave', 'store', base, 'NJ', 'before', 'after', [pl], [], sign=1, bootstrap=1999, seed=1)
    tag = f'CK FTE, base {base}'
    if base == 'PA1':
        add('2026b', f'{tag}: gamma group placebo', 2.90, r.gamma[0]); add('2026b', f'{tag}: its s.e.', 2.41, r.se_gamma[0])
        add('2026b', f'{tag}: gamma treatment', 4.33, r.gamma[1]); add('2026b', f'{tag}: its s.e.', 1.54, r.se_gamma[1])
    add('2026b', f'{tag}: M_B', t['MB'], r.MB); add('2026b', f'{tag}: M_H', t['MH'], r.MH)
    add('2026b', f'{tag}: normal bound M_B', t['LN'], r.bounds['MB_L_normal'])
    add('2026b', f'{tag}: normal bound M_H', t['LHN'], r.bounds['MH_L_normal'])
    add('2026b', f'{tag}: bootstrap bound M_B (seed 1)', t['LB'], r.bounds['MB_L_bootstrap'])
    add('2026b', f'{tag}: bootstrap bound M_H (seed 1)', t['LHB'], r.bounds['MH_L_bootstrap'])
for base, pl, MB in (('PA1', 'PA2', 1.17), ('PA2', 'PA1', 0.17)):
    r = gdd(ck, 'log_fte', 'area', 'wave', 'store', base, 'NJ', 'before', 'after', [pl], [], sign=1)
    add('2026b', f'CK log FTE, base {base}: M_B', MB, r.MB)
    if base == 'PA1':
        add('2026b', f'CK log FTE, base {base}: normal bound M_B', 0.53, r.bounds['MB_L_normal'])
add('2026b', 'CK stores in levels', 384, ck.store.nunique())
add('2026b', 'CK stores in logs', 378, ck.dropna(subset=['log_fte']).store.nunique())

# ---------------- 2026b: castle doctrine ----------------
cs['y'] = 100 * cs.l_homicide
for base, pl, t in (('SouthNT', 'OtherNT', dict(g22=1.46, se=11.10, pmax=-6.84, MB=0.21, MH=0.77, tp=5.41)),
                    ('OtherNT', 'SouthNT', dict(g22=8.30, se=6.41, MB=1.21, MH=0.84, tp=-0.42))):
    r = gdd(cs, 'y', 'region', 'period', 'state', base, 'Treated2006', 'base', 'post', [pl], ['far'], sign=1)
    tag = f'Castle, base {base}'
    add('2026b', f'{tag}: gamma treatment', t['g22'], r.gamma[3]); add('2026b', f'{tag}: its s.e.', t['se'], r.se_gamma[3])
    if 'pmax' in t:
        add('2026b', f'{tag}: largest placebo (group)', t['pmax'], r.gamma[1])
    add('2026b', f'{tag}: time placebo', t['tp'], r.gamma[2])
    add('2026b', f'{tag}: M_B', t['MB'], r.MB); add('2026b', f'{tag}: M_H', t['MH'], r.MH)
    add('2026b', f'{tag}: normal bound M_B', 0.0, r.bounds['MB_L_normal'])

# ---------------- 2026c: Table 5 and Table A.1 ----------------
ckl = ck.dropna(subset=['log_fte'])
T5 = [('P99 West', p99, 'packs', 'West', 'nonWest', 'California', 'base', 'post', ['far'], -1, 0.95, 'state', 'region', 'period',
       [2.81, 2.15, 1.61], [1.98, 1.26, 0.71], 0.71, 0.54, [0.72, 0.35]),
      ('P99 non-West', p99, 'packs', 'nonWest', 'West', 'California', 'base', 'post', ['far'], -1, 0.95, 'state', 'region', 'period',
       [2.69, 2.09, 1.61], [2.32, 1.75, 1.15], 1.15, 0.98, [3.35, 1.81]),
      ('CK area 1', ckl, 'fte', 'PA1', 'PA2', 'NJ', 'before', 'after', [], 1, 1.05, 'store', 'area', 'wave',
       [1.17, 1.25, 1.36], [0.53, 0.61, 0.65], 0.53, 0.01, [3.65, 2.21]),
      ('CK area 2', ckl, 'fte', 'PA2', 'PA1', 'NJ', 'before', 'after', [], 1, 1.05, 'store', 'area', 'wave',
       [0.17, 0.25, 0.36], [0.0, 0.0, 0.0], 0.0, 0.0, [1.00, 0.74])]
for (nm, df, y, base, pl, tr, bp, pp, far, s, de, cl, gr, pe, MBt, Lt, sm, me, Rt) in T5:
    tab, claim = boxcox_profile(df, y, gr, pe, cl, base, tr, bp, pp, [pl], far, sign=s)
    _, claim2 = boxcox_profile(df, y, gr, pe, cl, base, tr, bp, pp, [pl], far, min_effect=de, reference=False)
    t = tab.set_index('lam')
    for k, lam, lab in ((0, 0.0, 'log'), (1, 0.5, 'sqrt'), (2, 1.0, 'level')):
        add('2026c', f'{nm}: M_B ({lab})', MBt[k], t.MB[lam])
        add('2026c', f'{nm}: lower bound ({lab})', Lt[k], t.MB_L[lam])
    add('2026c', f'{nm}: smallest bound over Lambda (sign)', sm, claim['smallest_bound'])
    add('2026c', f'{nm}: smallest bound, 5% minimum effect', me, claim2['smallest_bound'])
    add('2026c', f'{nm}: reference multiple R (log)', Rt[0], t.R_ref[0.0])
    add('2026c', f'{nm}: reference multiple R (level)', Rt[1], t.R_ref[1.0])

# ---------------- 2026d: Table 4 ----------------
parts = {'West': sorted(p99[p99.region == 'West'].state.unique()),
         'nonWest': sorted(p99[p99.region == 'nonWest'].state.unique())}
res, adv = gdd_synth_adverse(p99, 'packs', 'state', 'year', 'period', ['California'], parts, 'base', 'post', ['far'], sign=-1)
T4 = {'West': dict(g=[-9.64, 0.23, 3.99, -21.70], MB=2.25, rb=0.45, rf=3.16, ins=2.21, wis=1.76, oos=1.71, ar=0.95, rho=0.72),
      'nonWest': dict(g=[1.65, 5.86, 3.77, -12.61], MB=2.15, rb=0.19, rf=4.79, ins=2.11, wis=1.40, oos=1.32, ar=1.11, rho=0.22)}
for k, t in T4.items():
    r = res[k]; tag = f'SC, base {k}'
    for j, lab in enumerate(['corner', 'group', 'time', 'treatment']):
        add('2026d', f'{tag}: gamma {lab}', t['g'][j], r['gamma'][j])
    add('2026d', f'{tag}: M_B', t['MB'], r['MB'])
    add('2026d', f'{tag}: RMS treated gap, base (fitted)', t['rb'], r['rms_gap_base'])
    add('2026d', f'{tag}: RMS treated gap, far pre-period', t['rf'], r['rms_gap_far'][0])
    add('2026d', f'{tag}: bound, in-sample only', t['ins'], r['bounds']['in_sample_only'], tol=0.01)
    add('2026d', f'{tag}: bound, with in-sample', t['wis'], r['bounds']['with_in_sample'], tol=0.01)
    add('2026d', f'{tag}: bound, out-of-sample', t['oos'], r['bounds']['out_of_sample'], tol=0.01)
    add('2026d', f'{tag}: bound, AR(1)', t['ar'], r['bounds']['ar1'], tol=0.01)
    add('2026d', f'{tag}: AR(1) coefficient', t['rho'], r['rho'])

# ---------------- 2026e: Table 1 (Monte Carlo) ----------------
mc_csv = os.path.join(HERE, 'mc_staggered_1000.csv')
if not FAST and not os.path.exists(mc_csv):
    subprocess.run([sys.executable, os.path.join(HERE, 'mc_staggered.py'), '1000', '2026'], check=True)
if os.path.exists(mc_csv):
    mc = pd.read_csv(mc_csv)
    T6 = {('homogeneous', -2): (3.18, 2.27, 1.70, 1.29, 1.46, 1.11, 0.76), ('homogeneous', 0): (0.69, 0.53, 0.37, 1.29, 0, 0, 0),
          ('heterogeneous', -2): (3.98, 2.45, 1.76, 1.55, 1.75, 1.24, 0.84), ('heterogeneous', 0): (0.55, 0.33, 0.24, 1.55, 0, 0, 0),
          ('reversal', -2): (1.96, 0.88, 0.59, 2.20, 0.77, 0.43, 0.29), ('reversal', 0): (1.79, 0.80, 0.55, 2.20, 0, 0, 0)}
    for (dsg, th), t in T6.items():
        m = mc[(mc.design == dsg) & (mc.effect == th)].iloc[0]
        tag = f'MC {dsg}, effect {th}'
        for lab, key, tv in (('M_B', 'MB', t[0]), ('M_B^C', 'MB_C', t[1]), ('M_B^M', 'MB_M', t[2]), ('kappa', 'kappa', t[3]),
                             ('median bound, aggregated', 'med_L_A', t[4]), ('median bound, cohort-specific', 'med_L_C', t[5]),
                             ('median bound, max cohort', 'med_L_M', t[6])):
            add('2026e', f'{tag}: {lab} (new draws)', tv, m[key], tol=max(0.1 * abs(tv), 0.05))
        add('2026e', f'{tag}: min coverage >= 0.994', 1.0, float(min(m.cov_A, m.cov_C, m.cov_M) >= 0.994))

out = pd.DataFrame(rows)
with open(os.path.join(HERE, 'REPRODUCTION.md'), 'w') as f:
    f.write('# Reproduction of Ryu (2026a-e) with the `gdd` Python package\n\n')
    f.write(f'Generated by `replication/reproduce.py`{" --fast" if FAST else ""}. '
            f'{(out.match == "yes").sum()} of {len(out)} checks match.\n\n')
    f.write('Exact items must agree to two decimals. Resampling and Monte Carlo items have tolerances: '
            'Conley-Taber bounds +-0.03 (simulation noise across seeds); synthetic-control bounds +-0.01 '
            '(numerical optimum of the weights); staggered Monte Carlo +-10% (new random draws, not the paper\'s).\n\n')
    for p, sub in out.groupby('paper'):
        f.write(f'## Ryu ({p})\n\n| Item | Paper | Reproduced | Match |\n|---|---:|---:|:---:|\n')
        for _, r in sub.iterrows():
            f.write(f"| {r['item']} | {r.paper_value:g} | {r.reproduced:g} | {r.match} |\n")
        f.write('\n')
print(out.groupby('paper').match.value_counts().unstack(fill_value=0))
print(out[out.match == 'no'].to_string())
