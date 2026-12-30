# figs.py <results dir> <figure dir> -- figures of the revised article
import sys, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter
from stats import ratio_ci, load
R, OUT = sys.argv[1], sys.argv[2]; which = sys.argv[3:]
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Liberation Serif', 'DejaVu Serif'], 'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.6, 'axes.edgecolor': '#555555', 'grid.color': '#e2e2e2', 'grid.linewidth': 0.5, 'lines.linewidth': 1.3, 'lines.markersize': 3.2,
    'legend.frameon': False, 'legend.handlelength': 1.75, 'savefig.dpi': 600, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03})
W = 3.45
ST = {'BHS-M': ('#8bbcf0', 'o', '-'), 'BHS-P': ('#4d94e6', 's', '-'), 'BHS-F': ('#1757ac', '^', '-'), 'BHS-C': ('#0b2f63', 'P', '-'), 'PHS': ('#8e44ad', 'X', '-'),
      'HS-C': ('#008a17', 'D', '--'), 'HS-BU': ('#d9488b', 'v', '--'), 'HS-4': ('#7aa300', '<', '--'), 'WHS': ('#e0601f', '>', '--'), 'STD': ('#777777', 'x', ':')}
DL = {'random': 'Random', 'ascending': 'Ascending', 'descending': 'Descending', 'nearlysorted': 'Nearly sorted', 'fewunique': 'Few unique', 'allequal': 'All equal'}
DC = {'random': ('#1757ac', 'o'), 'ascending': ('#e0601f', 's'), 'descending': ('#00a082', '^'), 'nearlysorted': ('#c79300', 'D'), 'fewunique': ('#d9488b', 'v'), 'allequal': ('#666666', 'x')}
nu = lambda m: bin(int(m)).count('1')
def logx(ax):
    ax.set_xscale('log'); ax.xaxis.set_major_locator(LogLocator(10)); ax.xaxis.set_minor_formatter(NullFormatter()); ax.set_xlabel('Number of elements $n$')
def g(ax): ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
def save(f, n): f.savefig(os.path.join(OUT, n)); plt.close(f); print(n)
def band(ax, s, div, **k):
    q = s.groupby('n').total.quantile([.25, .5, .75]).unstack(); x = q.index.values; sc = 1e9 / (x if div else 1)
    ax.plot(x, q[.5] * sc, **k); ax.fill_between(x, q[.25] * sc, q[.75] * sc, color=k['color'], alpha=.2, lw=0)
def theory(ns):
    M = max(ns); m = np.arange(1, M + 1); nuv = np.zeros(M + 1, int); lg = np.zeros(M + 1, int); e = np.zeros(M + 1)
    for k in range(M.bit_length()):
        b = (np.arange(M + 1) >> k) & 1; nuv += b; lg[1 << k:] = k; e[1:] += b[1:] * k * 2.0 ** k / m
    S = np.cumsum(nuv - 1) + 1; F = np.cumsum(lg); E = np.cumsum(e)
    return {n: (S[n] + n - nu(n), S[n] + E[n], S[n] + F[n]) for n in ns}
if not which or 'cmp' in which:
    c = pd.read_csv(f'{R}/counts_int.csv'); c['r'] = c.cmp / (c.n * np.log2(c.n))
    r = c[(c.dist == 'random') & (c.n >= 100)].groupby(['algo', 'n']).r.mean().unstack(0)
    ns = sorted({int(round(10 ** x)) for x in np.linspace(2, np.log10(3e6), 60)}); th = theory(ns); nl = np.array([n * np.log2(n) for n in ns])
    f, ax = plt.subplots(figsize=(W, 2.6)); T = np.array([th[n] for n in ns])
    ax.fill_between(ns, T[:, 0] / nl, T[:, 2] / nl, color='#1757ac', alpha=.10, lw=0, label='BHS, range by (3)')
    ax.plot(ns, T[:, 1] / nl, color='#1757ac', lw=1.1, label='BHS, average by (4)')
    ax.plot(r.index, r['BHS-F'], ls='none', marker='^', color='#1757ac', ms=4, label='BHS, measured')
    for a in ['PHS', 'HS-C', 'HS-BU', 'HS-4', 'WHS', 'STD']: ax.plot(r.index, r[a], color=ST[a][0], marker=ST[a][1], ls=ST[a][2], label=a)
    logx(ax); ax.set_ylim(0.4, 2.0); ax.set_ylabel(r'Key comparisons / ($n\,\lg n$)'); ax.grid(True, axis='y'); ax.legend(ncol=3, loc='upper center', bbox_to_anchor=(.5, 1.3), columnspacing=.9); save(f, 'fig2.png')
    n0 = 1000000; D = ['random', 'fewunique', 'nearlysorted', 'ascending', 'descending', 'allequal']; q = c[c.n == n0].groupby(['algo', 'dist'])[['cmp', 'link', 'scan']].mean(); nl = n0 * np.log2(n0)
    f, ax = plt.subplots(figsize=(W, 2.5)); x = np.arange(6); w = .16; bt = np.zeros(6)
    b = q.loc['BHS-F'].reindex(D); con = n0 - nu(n0)
    for v, l, k in [(np.full(6, con), 'BHS: construction', '#0b2f63'), (b.scan.values, 'BHS: root scans $S(n)$', '#4d94e6'), (b.link.values - con, r'BHS: extraction links $L_{\rm x}$', '#b6d5f8')]:
        ax.bar(x - 2 * w, v / nl, w * .94, bottom=bt, color=k, label=l); bt += v / nl
    for i, a in enumerate(['HS-C', 'HS-BU', 'WHS', 'PHS']): ax.bar(x + (i - 1) * w, q.loc[a].reindex(D).cmp / nl, w * .94, color=ST[a][0], label=a)
    ax.set_xticks(x); ax.set_xticklabels([{'ascending': 'Ascen-\nding', 'descending': 'Descen-\nding'}.get(d, DL[d].replace(' ', '\n')) for d in D]); ax.set_ylabel(r'Key comparisons / ($n\,\lg n$)'); ax.grid(True, axis='y'); ax.set_axisbelow(True)
    ax.legend(ncol=2, loc='upper center', bbox_to_anchor=(.5, 1.36), columnspacing=.9, handlelength=1.3); save(f, 'fig3.png')
if not which or 'time' in which:
    t = load(R, 'random')
    f, ax = plt.subplots(figsize=(W, 2.8))
    for a, (k, m, l) in ST.items(): band(ax, t[t.algo == a], True, color=k, marker=m, ls=l, label=a)
    logx(ax); ax.set_yscale('log'); g(ax); ax.set_ylabel('Time per element (ns)'); ax.grid(True); ax.legend(ncol=4, loc='upper center', bbox_to_anchor=(.5, 1.27), columnspacing=.9); save(f, 'fig4.png')
    f, ax = plt.subplots(figsize=(W, 2.5)); al = pd.concat([t, load(R, 'other')])
    for d, (k, m) in DC.items():
        s = al[al.dist == d]; X = sorted(s.n.unique()); v = np.array([ratio_ci(s[s.n == n], 'BHS-F', 'HS-C') for n in X])
        ax.plot(X, v[:, 0], color=k, marker=m, label=DL[d]); ax.fill_between(X, v[:, 1], v[:, 2], color=k, alpha=.25, lw=0)
    ax.axhline(1, color='#555', lw=.8); logx(ax); ax.set_yscale('log'); ax.set_yticks([.5, 1, 2, 5, 10, 20]); g(ax); ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel('Time ratio BHS-F / HS-C'); ax.grid(True, axis='y'); ax.legend(ncol=3, loc='upper center', bbox_to_anchor=(.5, 1.23), columnspacing=.9); save(f, 'fig5.png')
    f, (a1, a2) = plt.subplots(2, 1, figsize=(W, 3.5), sharex=False, gridspec_kw={'hspace': .55})
    for d in ['ascending', 'descending', 'random']:
        s = al[al.dist == d]; X = sorted(s[s.algo == 'LOC-R'].n.unique()); v = np.array([ratio_ci(s[s.n == n], 'LOC-R', 'LOC-S') for n in X])
        a1.plot(X, v[:, 0], color=DC[d][0], marker=DC[d][1], label=DL[d]); a1.fill_between(X, v[:, 1], v[:, 2], color=DC[d][0], alpha=.25, lw=0)
    a1.axhline(1, color='#555', lw=.8); a1.axvline(65536, color='#999', lw=.8, ls=':'); a1.text(62000, a1.get_ylim()[1] * .93, 'nodes fill L2', fontsize=6.5, ha='right', color='#555')
    logx(a1); a1.set_ylabel('Ratio LOC-R / LOC-S'); a1.grid(True, axis='y'); a1.legend(loc='upper left', bbox_to_anchor=(0, .9)); a1.set_title('(a) Same instructions, different node placement', loc='left')
    l = pd.read_csv(f'{R}/lat.csv'); a2.plot(l.bytes / 1024, l.ns, color='#1757ac', marker='o'); a2.set_xscale('log', base=2); a2.set_yscale('log'); g(a2)
    a2.set_xticks([16, 64, 256, 1024, 4096, 16384, 65536, 262144, 1048576]); a2.set_xticklabels(['16K', '64K', '256K', '1M', '4M', '16M', '64M', '256M', '1G']); a2.set_xlabel('Buffer size (bytes)'); a2.set_ylabel('Latency per access (ns)'); a2.grid(True); a2.set_title('(b) Pointer-chase latency of the test machine', loc='left'); save(f, 'fig7.png')
if not which or 'str' in which:
    t = pd.read_csv(f'{R}/time_str.csv'); f, ax = plt.subplots(figsize=(W, 2.8))
    for a, (k, m, l) in ST.items(): band(ax, t[t.algo == a], True, color=k, marker=m, ls=l, label=a)
    logx(ax); ax.set_yscale('log'); g(ax); ax.set_ylabel('Time per element (ns)'); ax.grid(True); ax.legend(ncol=4, loc='upper center', bbox_to_anchor=(.5, 1.27), columnspacing=.9); save(f, 'fig6.png')
if not which or 'topk' in which:
    TS = {'SIMD': ('#0b2f63', 'P', '-'), 'FAISS-heap': ('#8e44ad', 'X', '-'), 'FAISS-resv': ('#b98fd0', 'X', '--'), 'Bin-S': ('#008a17', 'D', '-'), 'Bnm-S': ('#1757ac', '^', '-'), 'PQ': ('#7aa300', '<', '-'),
          'psort': ('#c79300', 'o', ':'), 'nth': ('#777777', 'x', ':'), 'Bin-B': ('#d9488b', 'v', '--'), 'Bnm-B': ('#e0601f', '>', '--')}
    LB = {'FAISS-heap': 'F-heap', 'FAISS-resv': 'F-res', 'Bin-S': 'Bin. S', 'Bnm-S': 'Bnm. S', 'Bin-B': 'Bin. B', 'Bnm-B': 'Bnm. B', 'psort': 'partial_sort'}
    v = pd.read_csv(f'{R}/topk_vec.csv'); v = v[v.n == 1000000]; gl = pd.read_csv(f'{R}/topk_glove.csv')
    f, ax = plt.subplots(1, 2, figsize=(7.1, 2.5), sharey=True, gridspec_kw={'wspace': .06})
    for A, d, tt in [(ax[0], v, '(a) Synthetic vectors, $n=10^6$'), (ax[1], gl, '(b) GloVe Twitter, $n=1\\,183\\,514$')]:
        for a, (k, m, l) in TS.items():
            q = d[d.algo == a].groupby('k').seconds.quantile([.25, .5, .75]).unstack() * 1e3
            A.plot(q.index, q[.5], color=k, marker=m, ls=l, label=LB.get(a, a)); A.fill_between(q.index, q[.25], q[.75], color=k, alpha=.2, lw=0)
        A.set_xscale('log'); A.set_yscale('log'); g(A); A.set_xlabel('Selected items $k$'); A.grid(True); A.set_title(tt, loc='left')
    ax[0].set_ylabel('Selection time (ms)'); f.legend(*ax[0].get_legend_handles_labels(), ncol=10, loc='upper center', bbox_to_anchor=(.5, 1.06), columnspacing=.9, handlelength=1.8); save(f, 'fig8.png')
