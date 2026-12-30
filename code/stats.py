# stats.py -- loading and paired statistics shared by figs.py and tables.py
import glob, os, numpy as np, pandas as pd
def load(R, kind):
    if kind == 'other': return pd.read_csv(f'{R}/time_other.csv')
    L = [pd.read_csv(f'{R}/{f}') for f in ('time_random_s1.csv', 'time_random_3e6.csv', 'time_random_1e7.csv') if os.path.exists(f'{R}/{f}')]
    return pd.concat(L)
_c = {}
def boot_median(x, B=10000):
    x = np.asarray(x, float); n = len(x)
    if n not in _c: _c[n] = np.random.default_rng(20261229).integers(0, n, (B, n))
    m = np.median(x[_c[n]], axis=1); return np.median(x), *np.quantile(m, [.025, .975])
def ratio_ci(d, a, b, col='total', key='rep'):
    p = d[d.algo.isin([a, b])].pivot(index=key, columns='algo', values=col); return boot_median(p[a] / p[b])
