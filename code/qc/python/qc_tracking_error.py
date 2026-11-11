"""Independent Python re-implementation of qc_tracking_error.m.

Usage:  python qc_tracking_error.py <repo_root>
Needs:  h5py, numpy, pandas, scipy, pingouin, statsmodels
"""
import sys, os
import h5py, numpy as np, pandas as pd, pingouin as pg
from scipy import stats
from statsmodels.stats.multitest import multipletests

root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), '..', '..', '..')
der = os.path.join(root, 'data', 'derived')

print('Loading behaviour_table.mat (MATLAB table read from HDF5)')
h = h5py.File(os.path.join(der, 'behaviour_table.mat'), 'r')
names = [''.join(chr(c) for c in h[r][()].flatten()) for r in h['#refs#/F'][()].flatten()]
cols = {}
for n, r in zip(names, h['#refs#/h'][()].flatten()):
    a = h[r][()]
    if a.dtype.kind == 'f' and a.ndim == 2 and a.shape[0] == 1 and a.shape[1] > 1:
        cols[n] = a.flatten()
T = pd.DataFrame(cols)
Q = T.groupby(['SubjectID', 'Pressure']).Error.mean().unstack().dropna()
print(f'{len(T)} trials, {len(Q)} participants')
print('Means', Q.mean().round(3).values, 'SD', Q.std().round(3).values)

L = Q.reset_index().melt(id_vars='SubjectID', value_name='E')
a = pg.rm_anova(L, dv='E', within='Pressure', subject='SubjectID', correction=True)
print(f"F(2,{int(a['ddof2'][0])}) = {a['F'][0]:.3f}, p = {a['p_unc'][0]:.4f}, Mauchly p = {a['p_spher'][0]:.3f}")

c = Q.columns; pairs = [(0, 1), (0, 2), (1, 2)]
raw = [stats.ttest_rel(Q[c[j]], Q[c[i]]).pvalue for i, j in pairs]
hol = multipletests(raw, method='holm')[1]
for (i, j), pr, ph in zip(pairs, raw, hol):
    d = Q[c[j]] - Q[c[i]]
    print(f'  {c[i]:.0f} vs {c[j]:.0f} bar: dz = {d.mean()/d.std():+.2f}, p_raw = {pr:.4f}, p_Holm = {ph:.4f}')
print('Higher under High than Low in', int((Q[c[2]] > Q[c[0]]).sum()), 'of', len(Q))

print('Cluster permutation (5000, own RNG, so p differs slightly from MATLAB)')
H = h5py.File(os.path.join(der, 'figure2_precomputed.mat'), 'r')
Y = H['trkCurves'][()].transpose(2, 0, 1)  # subj x cond x samp
n, k, ns = Y.shape
def rmF(Y):
    gm = Y.mean((0, 1), keepdims=True)
    ssC = n * ((Y.mean(0, keepdims=True) - gm) ** 2).sum(1).ravel()
    ssS = k * ((Y.mean(1, keepdims=True) - gm) ** 2).sum(0).ravel()
    ssE = ((Y - gm) ** 2).sum((0, 1)) - ssC - ssS
    return (ssC / (k - 1)) / (ssE / ((n - 1) * (k - 1)))
def runs(f, t):
    d = np.diff(np.r_[0, (f > t).astype(int), 0]); s = np.where(d == 1)[0]; e = np.where(d == -1)[0] - 1
    return [(a + 1, b + 1, f[a:b + 1].sum()) for a, b in zip(s, e)]
Fc = stats.f.ppf(0.95, k - 1, (n - 1) * (k - 1))
obs = runs(rmF(Y), Fc)
rng = np.random.default_rng(21); N = 5000; null = np.zeros(N)
for p in range(N):
    Yp = np.stack([Y[i, rng.permutation(k)] for i in range(n)])
    null[p] = max([m for *_, m in runs(rmF(Yp), Fc)] + [0])
for s, e, m in sorted(obs, key=lambda x: -x[2]):
    print(f'  {s/ns*100:.0f}-{e/ns*100:.0f}%  mass {m:.1f}  p = {(np.sum(null >= m) + 1)/(N + 1):.4g}')
