"""Loaders for the three public data sets used in Ryu (2026b, c, d, e).

Each loader returns a long DataFrame with readable labels, ready for gdd().
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_CANDIDATES = [os.path.join(_HERE, '..', '..', 'data'), os.path.join(_HERE, 'data'), 'data']

WEST = ['Colorado', 'Idaho', 'Montana', 'Nevada', 'New Mexico', 'Utah', 'Wyoming']
SOUTH_NT = ['Arkansas', 'Delaware', 'Maryland', 'North Carolina', 'Virginia']


def _path(name, data_dir=None):
    for d in ([data_dir] if data_dir else []) + _CANDIDATES:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"{name} not found; pass data_dir=")


def load_prop99(data_dir=None):
    """Abadie, Diamond and Hainmueller (2010) cigarette panel, 39 states,
    1970-2000.  Columns: state, year, packs, log_packs, region
    ('California' / 'West' / 'nonWest'), period ('far' 1970-79,
    'base' 1980-88, 'post' 1989-2000)."""
    d = pd.read_csv(_path('prop99.csv', data_dir), sep=';')
    d = d.rename(columns={'State': 'state', 'Year': 'year', 'PacksPerCapita': 'packs'})
    d['log_packs'] = np.log(d.packs)
    d['region'] = np.where(d.state == 'California', 'California',
                           np.where(d.state.isin(WEST), 'West', 'nonWest'))
    d['period'] = pd.cut(d.year, [1969, 1979, 1988, 2001], labels=['far', 'base', 'post']).astype(str)
    return d[['state', 'year', 'packs', 'log_packs', 'region', 'period']]


_CK_NAMES = ['sheet', 'chain', 'co_owned', 'state', 'southj', 'centralj', 'northj', 'pa1', 'pa2',
             'shore', 'ncalls', 'empft', 'emppt', 'nmgrs', 'wage_st', 'inctime', 'firstinc', 'bonus',
             'pctaff', 'meals', 'open', 'hrsopen', 'psoda', 'pfry', 'pentree', 'nregs', 'nregs11',
             'type2', 'status2', 'date2', 'ncalls2', 'empft2', 'emppt2', 'nmgrs2', 'wage_st2',
             'inctime2', 'firstin2', 'special2', 'meals2', 'open2r', 'hrsopen2', 'psoda2', 'pfry2',
             'pentree2', 'nregs2', 'nregs112']


def load_card_krueger(data_dir=None):
    """Card and Krueger (1994) fast-food stores, two waves.  Long format:
    store, wave ('before'/'after'), fte, log_fte (NaN if fte <= 0),
    area ('NJ', 'PA1', 'PA2').  Stores missing FTE in either wave are dropped
    (384 stores)."""
    d = pd.read_csv(_path('card_krueger_public.dat', data_dir), sep=r'\s+', header=None,
                    names=_CK_NAMES, na_values='.')
    d['store'] = np.arange(len(d))
    d['fte_before'] = d.empft + d.nmgrs + 0.5 * d.emppt
    d['fte_after'] = d.empft2 + d.nmgrs2 + 0.5 * d.emppt2
    d = d.dropna(subset=['fte_before', 'fte_after'])
    d['area'] = np.where(d.state == 1, 'NJ', np.where(d.pa1 == 1, 'PA1', 'PA2'))
    rows = []
    for wave, col in (('before', 'fte_before'), ('after', 'fte_after')):
        x = d[['store', 'area']].copy()
        x['wave'] = wave
        x['fte'] = d[col].values
        rows.append(x)
    out = pd.concat(rows, ignore_index=True)
    # log sample: stores with positive FTE in both waves (378 stores)
    pos = d[(d.fte_before > 0) & (d.fte_after > 0)].store
    out['log_fte'] = np.where(out.store.isin(pos), np.log(out.fte.where(out.fte > 0)), np.nan)
    return out


def load_castle(data_dir=None, cohort_only_2006=True):
    """Cheng and Hoekstra (2013) castle-doctrine panel, 2000-2010.
    Columns: state, year, effyear, homicide, l_homicide, population, and for
    the 2006 design: region ('Treated2006' / 'SouthNT' / 'OtherNT'), period
    ('far' 2000-02, 'base' 2003-05, 'post' 2006-10)."""
    d = pd.read_csv(_path('castle.csv', data_dir))
    if cohort_only_2006:
        d = d[(d.effyear == 2006) | d.effyear.isna()].copy()
    d['region'] = np.where(d.effyear == 2006, 'Treated2006',
                           np.where(d.effyear.isna() & d.state.isin(SOUTH_NT), 'SouthNT',
                                    np.where(d.effyear.isna(), 'OtherNT', 'OtherCohort')))
    d['period'] = pd.cut(d.year, [1999, 2002, 2005, 2010], labels=['far', 'base', 'post']).astype(str)
    return d
