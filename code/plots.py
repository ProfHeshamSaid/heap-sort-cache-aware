import sys, os, re, glob
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, FuncFormatter
import pandas as pd, numpy as np

R = sys.argv[1]            # results dir
OUT = sys.argv[2]
WHICH = sys.argv[3:] or ['counts', 'time', 'mem']
plt.rcParams.update({
    'font.family': 'serif', 'font.serif': ['Liberation Serif', 'DejaVu Serif'], 'mathtext.fontset': 'stix',
    'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
    'axes.edgecolor': '#555555', 'xtick.color': '#333333', 'ytick.color': '#333333',
    'grid.color': '#e2e2e2', 'grid.linewidth': 0.5, 'lines.linewidth': 1.4, 'lines.markersize': 4,
    'legend.frameon': False, 'savefig.dpi': 600, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03,
})
COL = {'BHS-M': '#257de0', 'BHS-P': '#f47230', 'BHS-F': '#00b894', 'HS-C': '#008a17', 'HS-BU': '#ee7fac', 'STD': '#f2a600'}
MK = {'BHS-M': 'o', 'BHS-P': 's', 'BHS-F': '^', 'HS-C': 'D', 'HS-BU': 'v', 'STD': 'x'}
LS = {'BHS-M': '-', 'BHS-P': '-', 'BHS-F': '-', 'HS-C': '--', 'HS-BU': '--', 'STD': ':'}
ALGOS = ['BHS-M', 'BHS-P', 'BHS-F', 'HS-C', 'HS-BU', 'STD']
DISTS = ['random', 'ascending', 'descending', 'nearlysorted', 'fewunique']
DLAB = {'random': 'Random', 'ascending': 'Ascending', 'descending': 'Descending', 'nearlysorted': 'Nearly sorted', 'fewunique': 'Few unique'}
DLAB2 = {k: v.replace(' ', '\n') for k, v in DLAB.items()}
nu = lambda m: bin(int(m)).count('1')
W1 = 3.45   # single column width (in)

def sci(x, _):
    if x <= 0: return ''
    e = int(round(np.log10(x)))
    return f'$10^{{{e}}}$' if abs(np.log10(x) - e) < 1e-9 else ''

def logx(ax):
    ax.set_xscale('log'); ax.xaxis.set_major_formatter(FuncFormatter(sci))
    ax.xaxis.set_major_locator(LogLocator(base=10)); ax.xaxis.set_minor_formatter(FuncFormatter(lambda *a: ''))

def save(fig, name):
    fig.savefig(os.path.join(OUT, name)); plt.close(fig); print('wrote', name)

ORIG_SCAN = {5:2,10:7,50:86,100:219,150:369,200:535,250:739,300:884,350:1067,400:1267,450:1481,500:1722,600:2064,700:2478,800:2931,900:3408,1000:3938,2000:8870,3000:13835,4000:19734,5000:24809,6000:30663,7000:36635,8000:43462,9000:48825,10000:54613,15000:87259,20000:119221,25000:153762,30000:189511,35000:225106,40000:258437,45000:294349,50000:332518}
ORIG_HEAP = {5:13,10:33,50:270,100:627,150:1033,200:1452,250:1916,300:2356,350:2836,400:3314,450:3787,500:4274,600:5302,700:6367,800:7433,900:8454,1000:9570,2000:21142,3000:33574,4000:46342,5000:59671,6000:73153,7000:86850,8000:100703,9000:114852,10000:129226,15000:202429,20000:278223,25000:356069,30000:434814,35000:514763,40000:596612,45000:679196,50000:762175}

if 'counts' in WHICH:
    c = pd.read_csv(f'{R}/counts_int.csv'); c['nlgn'] = c.n * np.log2(c.n)
    # ---- Fig 2: reproduction of the 2017 tables
    ns = sorted(ORIG_SCAN)
    S = [sum(nu(m) - 1 for m in range(1, n + 1)) for n in ns]
    hc = c[(c.algo == 'HS-C') & (c.dist == 'random') & c.n.isin(ns)].groupby('n').heapify.mean().reindex(ns)
    fig, ax = plt.subplots(figsize=(W1, 2.45))
    ax.plot(ns, hc.values, color=COL['HS-C'], ls='--', lw=1.2, label='HS-C, MAX-HEAPIFY calls (this study)')
    ax.plot(ns, [ORIG_HEAP[n] for n in ns], ls='none', marker='D', mfc='none', mec=COL['HS-C'], ms=4, mew=0.8, label='HS-C, reported in 2017')
    ax.plot(ns, S, color=COL['BHS-M'], lw=1.2, label='BHS, $S(n)$ from (1)')
    ax.plot(ns, [ORIG_SCAN[n] for n in ns], ls='none', marker='o', mfc='none', mec=COL['BHS-M'], ms=4, mew=0.8, label='BHS, "EXTRACT-MIN freq." (2017)')
    logx(ax); ax.set_yscale('log'); ax.yaxis.set_major_formatter(FuncFormatter(sci))
    ax.set_xlabel('Number of elements $n$'); ax.set_ylabel('Count'); ax.grid(True, which='major')
    ax.legend(loc='lower right', handlelength=1.6, borderaxespad=0.1)
    save(fig, 'fig2_reproduction.png')

    # ---- Fig 3: comparisons / (n lg n) vs n, random input
    r = c[c.dist == 'random'].groupby(['algo', 'n']).agg(cmp=('cmp', 'mean'), nlgn=('nlgn', 'first')).reset_index()
    r = r[r.n >= 100]
    fig, ax = plt.subplots(figsize=(W1, 2.3))
    show = [('BHS-P', 'BHS (all variants)'), ('HS-C', 'HS-C'), ('HS-BU', 'HS-BU'), ('STD', 'STD')]
    for a, lab in show:
        s = r[r.algo == a]
        ax.plot(s.n, s.cmp / s.nlgn, color=COL['BHS-M'] if a == 'BHS-P' else COL[a], ls=LS[a], marker=MK['BHS-M'] if a == 'BHS-P' else MK[a],
                ms=2.8, markevery=3, label=lab)
    nn = np.array(sorted(r.n.unique()), dtype=float)
    from math import lgamma, log
    lb = np.array([lgamma(x + 1) / log(2) for x in nn]) / (nn * np.log2(nn))
    ax.plot(nn, lb, color='#777777', lw=0.9, ls=(0, (1, 1.5)), label='Lower bound lg $n!$')
    logx(ax); ax.set_ylim(0.6, 2.0)
    ax.set_xlabel('Number of elements $n$'); ax.set_ylabel(r'Key comparisons / ($n\,\lg n$)'); ax.grid(True, axis='y')
    ax.legend(loc='upper center', ncol=3, columnspacing=0.9, bbox_to_anchor=(0.5, 1.25), handlelength=2.0)
    save(fig, 'fig3_comparisons_random.png')

    # ---- Fig 4: BHS comparison decomposition by distribution (n = 1e6)
    n0 = 1000000
    b = c[(c.algo == 'BHS-P') & (c.n == n0)].groupby('dist').agg(cmp=('cmp', 'mean'), link=('link', 'mean'), scan=('scan', 'mean')).reindex(DISTS)
    build = n0 - nu(n0); Lx = b.link - build
    o = c[c.n == n0].groupby(['algo', 'dist']).cmp.mean()
    fig, ax = plt.subplots(figsize=(W1, 2.5))
    x = np.arange(len(DISTS)); w = 0.2; nl = n0 * np.log2(n0)
    seg = [(np.full(len(DISTS), build) / nl, 'BHS: construction links $n-\\nu(n)$', '#1757ac'),
           (b.scan.values / nl, 'BHS: root scans $S(n)$', '#519ced'),
           (Lx.values / nl, 'BHS: extraction links $L_x$', '#b6d5f8')]
    bottom = np.zeros(len(DISTS))
    for v, lab, colr in seg:
        ax.bar(x - 1.5 * w, v, w * 0.92, bottom=bottom, color=colr, edgecolor='white', linewidth=0.6, label=lab); bottom += v
    for k, a in enumerate(['HS-C', 'HS-BU', 'STD']):
        vals = [o[(a, dd)] / nl for dd in DISTS]
        ax.bar(x + (k - 0.5) * w, vals, w * 0.92, color=COL[a], edgecolor='white', linewidth=0.6, label=a,
               hatch={'HS-C': '', 'HS-BU': '////', 'STD': '....'}[a])
    ax.set_xticks(x); ax.set_xticklabels([DLAB2[dd] for dd in DISTS])
    ax.set_ylabel(r'Key comparisons / ($n\,\lg n$)'); ax.set_ylim(0, 2.25); ax.grid(True, axis='y'); ax.set_axisbelow(True)
    ax.legend(loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.30), columnspacing=0.8, handlelength=1.4)
    save(fig, 'fig4_comparisons_by_dist.png')

def load_time():
    t = pd.read_csv(f'{R}/time_int.csv')
    if os.path.exists(f'{R}/time_int_1e7.csv'):
        t = pd.concat([t, pd.read_csv(f'{R}/time_int_1e7.csv')])
    return t

if 'time' in WHICH:
    t = load_time()
    m = t.groupby(['algo', 'dist', 'n']).agg(med=('total', 'median'), q1=('total', lambda s: s.quantile(.25)), q3=('total', lambda s: s.quantile(.75)),
                                              b=('build', 'median'), e=('extract', 'median')).reset_index()
    m.to_csv(f'{R}/time_int_summary.csv', index=False)
    # ---- Fig 5: ns per element (normalised by lg n) vs n, random
    fig, ax = plt.subplots(figsize=(W1, 2.55))
    for a in ALGOS:
        s = m[(m.algo == a) & (m.dist == 'random')].sort_values('n')
        y = s.med / s.n * 1e9
        ax.plot(s.n, y, color=COL[a], ls=LS[a], marker=MK[a], ms=3, label=a)
        ax.fill_between(s.n, s.q1 / s.n * 1e9, s.q3 / s.n * 1e9, color=COL[a], alpha=0.18, lw=0)
    logx(ax); ax.set_yscale('log')
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.set_xlabel('Number of elements $n$'); ax.set_ylabel('Time per element (ns, log scale)'); ax.grid(True, which='major')
    ax.legend(loc='upper left', ncol=3, columnspacing=1.0, bbox_to_anchor=(0, 1.22))
    save(fig, 'fig5_time_random.png')

    # ---- Fig 6: phase split at n = 1e6, random
    n0 = 1000000
    s = m[(m.dist == 'random') & (m.n == n0) & m.algo.isin(['BHS-M', 'BHS-P', 'BHS-F', 'HS-C', 'HS-BU'])].set_index('algo').reindex(['BHS-M', 'BHS-P', 'BHS-F', 'HS-C', 'HS-BU'])
    fig, ax = plt.subplots(figsize=(W1, 1.9))
    y = np.arange(len(s))[::-1]
    ax.barh(y, s.b * 1e3, 0.62, color='#1757ac', edgecolor='white', lw=0.6, label='Construction')
    ax.barh(y, s.e * 1e3, 0.62, left=s.b * 1e3, color='#84b9f3', edgecolor='white', lw=0.6, label='Extraction')
    for yi, (bb, ee) in zip(y, zip(s.b, s.e)):
        ax.text((bb + ee) * 1e3 + 4, yi, f'{(bb+ee)*1e3:.0f} ms  ({bb/(bb+ee)*100:.0f}% build)', va='center', fontsize=6.5, color='#333333')
    ax.set_yticks(y); ax.set_yticklabels(s.index); ax.set_xlabel('Median time (ms), $n=10^6$, random keys')
    ax.set_xlim(0, (s.b + s.e).max() * 1e3 * 1.45); ax.grid(True, axis='x'); ax.set_axisbelow(True)
    ax.legend(loc='lower right')
    save(fig, 'fig6_phases.png')

    # ---- Fig 7: slowdown of BHS-F vs HS-C across distributions
    fig, ax = plt.subplots(figsize=(W1, 2.3))
    dcol = {'random': '#257de0', 'ascending': '#f47230', 'descending': '#00b894', 'nearlysorted': '#f2a600', 'fewunique': '#ee7fac'}
    dmk = {'random': 'o', 'ascending': 's', 'descending': '^', 'nearlysorted': 'D', 'fewunique': 'v'}
    for dd in DISTS:
        a = m[(m.algo == 'BHS-F') & (m.dist == dd)].set_index('n').med
        h = m[(m.algo == 'HS-C') & (m.dist == dd)].set_index('n').med
        rr = (a / h).dropna()
        ax.plot(rr.index, rr.values, color=dcol[dd], marker=dmk[dd], ms=3, label=DLAB[dd])
    ax.axhline(1, color='#555555', lw=0.8)
    ax.text(1e7, 0.93, 'equal time', fontsize=6.5, color='#555555', va='top', ha='center')
    logx(ax); ax.set_yscale('log'); ax.set_ylim(0.3, 25)
    ax.set_yticks([0.5, 1, 2, 5, 10, 20]); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda *a: ''))
    ax.set_xlabel('Number of elements $n$'); ax.set_ylabel('Time ratio BHS-F / HS-C (log scale)'); ax.grid(True, axis='y')
    ax.legend(ncol=3, loc='upper center', bbox_to_anchor=(0.5, 1.25), columnspacing=0.9)
    save(fig, 'fig7_ratio_by_dist.png')

    # ---- Fig 8: string keys
    if os.path.exists(f'{R}/time_str.csv'):
        ts = pd.read_csv(f'{R}/time_str.csv')
        ms = ts.groupby(['algo', 'n']).agg(med=('total', 'median'), q1=('total', lambda s: s.quantile(.25)), q3=('total', lambda s: s.quantile(.75))).reset_index()
        ms.to_csv(f'{R}/time_str_summary.csv', index=False)
        fig, ax = plt.subplots(figsize=(W1, 2.45))
        for a in ALGOS:
            s = ms[ms.algo == a].sort_values('n')
            ax.plot(s.n, s.med / s.n * 1e9, color=COL[a], ls=LS[a], marker=MK[a], ms=3, label=a)
            ax.fill_between(s.n, s.q1 / s.n * 1e9, s.q3 / s.n * 1e9, color=COL[a], alpha=0.18, lw=0)
        logx(ax); ax.set_yscale('log'); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
        ax.set_xlabel('Number of elements $n$'); ax.set_ylabel('Time per element (ns, log scale)'); ax.grid(True, which='major')
        ax.legend(loc='upper left', ncol=3, columnspacing=1.0, bbox_to_anchor=(0, 1.22))
        save(fig, 'fig8_time_strings.png')
