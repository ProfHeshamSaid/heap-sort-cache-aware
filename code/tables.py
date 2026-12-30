# tables.py <results> -- LaTeX tables 2-6 of the article, written to <results>/tab*.tex
import sys, os, numpy as np, pandas as pd
from stats import load, ratio_ci
R = sys.argv[1]
A = ['BHS-M', 'BHS-P', 'BHS-F', 'BHS-C', 'PHS', 'HS-C', 'HS-BU', 'HS-4', 'WHS', 'STD']
def f(x): return f'{x:.0f}' if x >= 99.5 else f'{x:.1f}' if x >= 9.95 else f'{x:.2f}' if x>=0.995 else f'{x:.3f}'
def mi(x, s):
    q = np.quantile(x * s, [.5, .25, .75]); d = 0 if q[0] >= 99.5 else 1 if q[0] >= 9.95 else 2 if q[0] >= .0995*10 else 3
    return f'{q[0]:.{d}f} ({q[1]:.{d}f}--{q[2]:.{d}f})'
def r(t, a='', d=2): return f'{t[0]:.{d}f} [{t[1]:.{d}f}, {t[2]:.{d}f}]'
rnd, oth, st = load(R, 'random'), load(R, 'other'), pd.read_csv(f'{R}/time_str.csv')
M = 1000000
def out(n, s): open(f'{R}/{n}.tex', 'w').write(s)
def tab(env, cap, lab, spec, head, rows, note='', size='\\scriptsize', sep='3pt'):
    return f'\\begin{{{env}}}[!t]\n\\caption{{{cap}}}\n\\label{{{lab}}}\n\\centering\n\\renewcommand{{\\arraystretch}}{{1.15}}\n\\setlength{{\\tabcolsep}}{{{sep}}}\n{size}\n\\begin{{tabular}}{{@{{}}{spec}@{{}}}}\n\\hline\n{head} \\\\\n\\hline\n\\rule{{0pt}}{{2.3ex}}' + ' \\\\\n'.join(rows) + f' \\\\\n\\hline\n\\end{{tabular}}\n{note}\\end{{{env}}}\n'
cols = [(rnd, 'random', M, 1e3), (oth, 'ascending', M, 1e3), (oth, 'descending', M, 1e3), (oth, 'nearlysorted', M, 1e3), (oth, 'fewunique', M, 1e3), (oth, 'allequal', M, 1e3), (st, 'random', M, 1e3), (rnd, 'random', 10 * M, 1)]
rows = [' & '.join([a] + [mi(d[(d.algo == a) & (d.dist == k) & (d.n == n)].total, s) for d, k, n, s in cols]) for a in A]
out('tab2', tab('table*', 'Median sorting times with interquartile ranges in parentheses. All columns except the last: \\emph{n} = 10\\textsuperscript{6}, milliseconds, 30 repetitions. Last column: \\emph{n} = 10\\textsuperscript{7}, seconds, 10 repetitions.', 'tab:2', 'l' + 'r' * 8,
    'Algorithm & Random & Ascending & Descending & Nearly sorted & Few unique & All equal & Random strings & Random, 10\\textsuperscript{7} (s)', rows, sep='4pt'))
P = [('BHS-F', 'HS-C'), ('BHS-F', 'HS-BU'), ('BHS-F', 'WHS'), ('PHS', 'BHS-F'), ('BHS-M', 'BHS-F'), ('BHS-P', 'BHS-F'), ('BHS-C', 'BHS-F'), ('WHS', 'HS-C'), ('HS-BU', 'HS-C'), ('HS-4', 'HS-C')]
N = [(rnd, 1000), (rnd, 30000), (rnd, M), (rnd, 10 * M), (st, 1000), (st, M)]
rows = [' & '.join([f'{a} / {b}'] + [r(ratio_ci(d[d.n == n], a, b)) for d, n in N]) for a, b in P]
out('tab3', tab('table*', 'Paired time ratios on random keys: median and 95\\% bootstrap confidence interval. A value above 1 means that the first algorithm is slower.', 'tab:3', 'l' + 'c' * 6,
    ' & \\multicolumn{4}{c}{32-bit integers} & \\multicolumn{2}{c}{64-character strings} \\\\\nRatio & \\emph{n} = 10\\textsuperscript{3} & \\emph{n} = 3 × 10\\textsuperscript{4} & \\emph{n} = 10\\textsuperscript{6} & \\emph{n} = 10\\textsuperscript{7} & \\emph{n} = 10\\textsuperscript{3} & \\emph{n} = 10\\textsuperscript{6}', rows, sep='5pt'))
g = pd.read_csv(f'{R}/cg_summary.csv').set_index(['algo', 'dist', 'n', 'll'])
def c(a, d, n): x = g.loc[(a, d, n, 2097152)]; return [f'{x.instr:.0f}', f'{x.mispred:.1f}', f'{x.d1miss:.1f}', f'{x.llmiss:.2f}']
rows = [' & '.join([a] + c(a, 'random', 30000)[:2] + c(a, 'random', M) + [f'{g.loc[(a, "random", M, 33554432)].llmiss:.2f}'] + [c(a, 'ascending', M)[i] for i in (0, 1, 3)]) for a in A[:4] + ['LOC-S', 'LOC-R'] + A[4:]]
out('tab4', tab('table*', 'Simulated events per element (Cachegrind). L1: 48 KiB, 12 ways. Miss columns give data misses that leave a cache of the stated size. These are simulated counts, not hardware measurements.', 'tab:4', 'l' + 'r' * 10,
    ' & \\multicolumn{2}{c}{Random, \\emph{n} = 3 × 10\\textsuperscript{4}} & \\multicolumn{5}{c}{Random, \\emph{n} = 10\\textsuperscript{6}} & \\multicolumn{3}{c}{Ascending, \\emph{n} = 10\\textsuperscript{6}} \\\\\nAlgorithm & Instr. & Mispred. & Instr. & Mispred. & L1 misses & 2 MiB misses & 32 MiB misses & Instr. & Mispred. & 2 MiB misses', rows, sep='6pt'))
if os.path.exists(f'{R}/topk.done'):
    T = ['SIMD', 'FAISS-heap', 'FAISS-resv', 'Bin-S', 'Bin-S-mem', 'Bnm-S', 'PQ', 'psort', 'nth', 'Bin-B', 'Bnm-B']
    LB = {'FAISS-heap': 'F-heap', 'FAISS-resv': 'F-res', 'Bin-S': 'Bin.~S', 'Bin-S-mem': 'Bin.~S-mem', 'Bnm-S': 'Bnm.~S', 'Bin-B': 'Bin.~B', 'Bnm-B': 'Bnm.~B', 'psort': 'partial\\_sort'}
    v, l, gv, gp = [pd.read_csv(f'{R}/topk_{x}.csv') for x in ('vec', 'logit', 'glove', 'gpt2')]
    S = [(v[v.n == M], k, 1e3) for k in (10, 100, 1000, 10000)] + [(gv, k, 1e3) for k in (10, 100, 1000, 10000)]
    rows = [' & '.join([LB.get(a, a)] + [mi(d[(d.algo == a) & (d.k == k)].seconds, s) for d, k, s in S]) for a in T]
    out('tab5', tab('table*', 'Top-\\emph{k} selection from vector scores: median time in milliseconds with interquartile range, 30 repetitions.', 'tab:5', 'l' + 'r' * 8,
        ' & \\multicolumn{4}{c}{Synthetic vectors, \\emph{n} = 10\\textsuperscript{6}} & \\multicolumn{4}{c}{GloVe Twitter, \\emph{n} = 1 183 514} \\\\\nMethod & \\emph{k} = 10 & \\emph{k} = 100 & \\emph{k} = 1000 & \\emph{k} = 10 000 & \\emph{k} = 10 & \\emph{k} = 100 & \\emph{k} = 1000 & \\emph{k} = 10 000', rows, sep='2.5pt'))
    S = [(l[l.n == 128256], k, 1e6) for k in (10, 50, 100, 1000)] + [(gp, k, 1e6) for k in (10, 50, 100, 1000)]
    rows = [' & '.join([LB.get(a, a)] + [mi(d[(d.algo == a) & (d.k == k)].seconds, s) for d, k, s in S]) for a in T]
    out('tab6', tab('table*', 'Top-\\emph{k} selection from next-token scores: median time in microseconds with interquartile range, 30 repetitions.', 'tab:6', 'l' + 'r' * 8,
        ' & \\multicolumn{4}{c}{Synthetic logits, 128 256 tokens} & \\multicolumn{4}{c}{GPT-2 logits, 50 257 tokens} \\\\\nMethod & \\emph{k} = 10 & \\emph{k} = 50 & \\emph{k} = 100 & \\emph{k} = 1000 & \\emph{k} = 10 & \\emph{k} = 50 & \\emph{k} = 100 & \\emph{k} = 1000', rows, sep='3pt'))
