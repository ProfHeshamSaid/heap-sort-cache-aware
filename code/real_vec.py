# cosine scores of 30 held-out queries against the remaining GloVe Twitter vectors (glove-100-angular protocol)
import gzip, sys, numpy as np
f = gzip.open(sys.argv[1], 'rb'); n, d = map(int, f.readline().split()); X = np.empty((n, d), '<f4')
for i, l in enumerate(f): X[i] = np.array(l.rstrip().split(b' ')[-d:], dtype='<f4')
assert i == n - 1
X /= np.linalg.norm(X, axis=1, keepdims=True)
p = np.random.default_rng(2026).permutation(n); test = np.sort(p[:10000]); base = np.sort(p[10000:])   # file order kept
Q = X[test[np.random.default_rng(1).choice(10000, 30, replace=False)]]; B = X[base]
S = (Q @ B.T).astype('<f4'); S.tofile(sys.argv[2]); np.save(sys.argv[3], B); np.save(sys.argv[3] + '_q', Q); print(n, d, S.shape, np.isfinite(S).all())
