"""Fast checks against published numbers (run: pytest python/tests)."""
import numpy as np
from gdd import gdd, load_prop99, load_card_krueger
from gdd.boxcox import boxcox_profile
from gdd.synth import gdd_synth_adverse
from gdd.core import first_failure


def test_first_failure_exact():
    # (a + bM)/sqrt(p) = z  ->  M = (z sqrt(p) - a)/b
    assert abs(first_failure(5, -1, 1, 0, 0, 1.645) - (5 - 1.645)) < 1e-9


def test_prop99_table1():
    d = load_prop99()
    r = gdd(d, 'packs', 'region', 'period', 'state', 'West', 'California', 'base', 'post',
            ['nonWest'], ['far'], sign=-1)
    assert np.allclose(np.round(r.gamma, 2), [-11.50, 3.46, 2.12, -18.47])
    assert round(r.MB, 2) == 1.61 and round(r.MH, 2) == 1.16
    assert round(r.bounds['MB_L_normal'], 2) == 0.71 and round(r.bounds['MH_L_normal'], 2) == 1.09


def test_card_krueger_table2():
    ck = load_card_krueger()
    r = gdd(ck, 'fte', 'area', 'wave', 'store', 'PA1', 'NJ', 'before', 'after', ['PA2'], [], sign=1)
    assert round(r.MB, 2) == 1.50 and round(r.bounds['MB_L_normal'], 2) == 0.67


def test_boxcox_claim_rule():
    d = load_prop99()
    tab, claim = boxcox_profile(d, 'packs', 'region', 'period', 'state', 'nonWest', 'California',
                                'base', 'post', ['West'], ['far'], sign=-1)
    assert round(claim['smallest_bound'], 2) == 1.15


def test_synth_nonwest():
    d = load_prop99()
    parts = {'West': sorted(d[d.region == 'West'].state.unique()),
             'nonWest': sorted(d[d.region == 'nonWest'].state.unique())}
    res, adv = gdd_synth_adverse(d, 'packs', 'state', 'year', 'period', ['California'], parts,
                                 'base', 'post', ['far'], sign=-1)
    assert round(res['nonWest']['bounds']['out_of_sample'], 2) == 1.32
    assert round(res['nonWest']['bounds']['ar1'], 2) == 1.11
