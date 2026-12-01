import sys, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator
import pandas as pd, numpy as np
R, OUT = sys.argv[1], sys.argv[2]
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Liberation Serif', 'DejaVu Serif'], 'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 6.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
    'axes.edgecolor': '#555555', 'xtick.color': '#333333', 'ytick.color': '#333333',
    'grid.color': '#e2e2e2', 'grid.linewidth': 0.5, 'lines.linewidth': 1.3, 'lines.markersize': 3.5,
    'legend.frameon': False, 'savefig.dpi': 600, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03})
W1 = 3.45
A = [('BinHeap-stream-thr', 'Binary, streaming', '#008a17', 'D', '--'),
     ('BinHeap-stream', 'Binary, streaming (no cached threshold)', '#8fd18f', 'd', ':'),
     ('BinomHeap-stream', 'Binomial, streaming', '#257de0', 'o', '-'),
     ('BinHeap-batch', 'Binary, batch', '#ee7fac', 'v', '--'),
     ('BinomHeap-batch', 'Binomial, batch', '#f47230', 's', '-'),
     ('partial_sort', 'partial_sort', '#f2a600', 'x', ':'),
     ('nth_element', 'nth_element + sort', '#777777', '+', ':')]
def sci(x, _):
    if x <= 0: return ''
    e = int(round(np.log10(x)))
    return f'$10^{{{e}}}$' if abs(np.log10(x) - e) < 1e-9 else ''
def logx(ax):
    ax.set_xscale('log'); ax.xaxis.set_major_formatter(FuncFormatter(sci)); ax.xaxis.set_major_locator(LogLocator(base=10))
    ax.xaxis.set_minor_formatter(FuncFormatter(lambda *a: ''))
t = pd.read_csv(f'{R}/topk_time_vec.csv'); c = pd.read_csv(f'{R}/topk_count_vec.csv')
g = t.groupby(['algo', 'n', 'k']).seconds
med, q1, q3 = g.median(), g.quantile(.25), g.quantile(.75)
# ---- Fig 9: time per element vs k, two sizes
fig, axs = plt.subplots(2, 1, figsize=(W1, 4.6))
for ax, n in zip(axs, [100000, 1000000]):
    for a, lab, col, mk, ls in A:
        ks = sorted(t[(t.algo == a) & (t.n == n)].k.unique())
        y = [med[a, n, k] / n * 1e9 for k in ks]
        lo = [q1[a, n, k] / n * 1e9 for k in ks]; hi = [q3[a, n, k] / n * 1e9 for k in ks]
        ax.plot(ks, y, color=col, marker=mk, ls=ls, label=lab, mew=0.8)
        ax.fill_between(ks, lo, hi, color=col, alpha=0.15, lw=0)
    logx(ax); ax.set_yscale('log')
    ax.set_xlabel('Number of results $k$'); ax.set_title(f'$n$ = {n:,}'.replace(',', ' ') + ' candidate vectors')
    ax.grid(True, which='major')
for ax in axs: ax.set_ylabel('Time per candidate (ns)')
axs[0].set_xlabel('')
axs[1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=2, handlelength=2.2, columnspacing=1.0)
fig.tight_layout(h_pad=0.8)
fig.savefig(os.path.join(OUT, 'fig9_topk_time.png')); plt.close(fig)
# ---- Fig 10: comparisons per candidate vs k
cm = c.groupby(['algo', 'n', 'k']).cmp.mean()
fig, axs = plt.subplots(2, 1, figsize=(W1, 4.3))
for ax, n in zip(axs, [100000, 1000000]):
    for a, lab, col, mk, ls in A:
        if a == 'BinHeap-stream': continue      # identical comparisons to the thr variant
        ks = sorted(c[(c.algo == a) & (c.n == n)].k.unique())
        ax.plot(ks, [cm[a, n, k] / n for k in ks], color=col, marker=mk, ls=ls, label=lab.replace(' (no cached threshold)', ''), mew=0.8)
    logx(ax); ax.set_yscale('log'); ax.set_xlabel('Number of results $k$')
    ax.set_title(f'$n$ = {n:,}'.replace(',', ' ') + ' candidate vectors'); ax.grid(True, which='major')
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
    ax.yaxis.set_major_locator(FixedLocator([1, 1.5, 2, 3, 4, 6, 8])); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}')); ax.yaxis.set_minor_formatter(NullFormatter())
for ax in axs: ax.set_ylabel('Comparisons per candidate')
axs[0].set_xlabel('')
axs[1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=2, handlelength=2.2, columnspacing=1.0)
fig.tight_layout(h_pad=0.8)
fig.savefig(os.path.join(OUT, 'fig10_topk_cmp.png')); plt.close(fig)
print('ok')
