"""Dodatna analiza rezultatov preizkus_gem: samo celice CD8 in dodana vrednost nad CD4/CD8 + kakovostjo."""
import sys, numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
D = sys.argv[1]
c = pd.read_csv(f'{D}/celice.csv'); y = c.eksp.to_numpy(); b = c.bolnik.to_numpy(); sing = c.ena_celica.to_numpy()
X = {k: np.load(f'{D}/znacilke/X_{k}.npy') for k in ['vsi_geni', 'metabolni', 'nemetabolni', 'gem_ras', 'gem_ras_T', 'gem_podsistemi_T',
     'gem_podsistemi_T_glajeno', 'programi', 'celltypist', 'stanja', 'trim_rna_pca', 'fluksi', 'tcr', 'cd8', 'kakovost']}
osn = np.hstack([X['cd8'], X['kakovost']])
def lopo(Z, m):
    s = np.full(len(y), np.nan)
    for p in np.unique(b[m]):
        t, u = m & (b == p), m & (b != p)
        if y[u].sum() == 0: continue
        sc = StandardScaler().fit(Z[u]); s[t] = LogisticRegression(C=0.1, class_weight='balanced', max_iter=5000).fit(sc.transform(Z[u]), y[u]).decision_function(sc.transform(Z[t]))
    return s
def U(s, m):
    v = []
    for p in np.unique(b[m]):
        mm = m & (b == p); yp = y[mm].astype(bool); n1, n0 = yp.sum(), (~yp).sum()
        if n1 == 0 or n0 == 0 or np.isnan(s[mm]).any(): continue
        r = rankdata(s[mm]); v.append((p, r[yp].sum() - n1 * (n1 + 1) / 2, n1 * n0))
    return pd.DataFrame(v, columns=['p', 'u', 'w'])
rng = np.random.default_rng(0)
def tabela(nabori, m, ime):
    t = {k: U(lopo(Z, m), m) for k, Z in nabori.items()}
    W = next(iter(t.values()))['w'].to_numpy(); Um = np.column_stack([v['u'] for v in t.values()])
    C = rng.multinomial(len(W), np.full(len(W), 1 / len(W)), size=2000); B = (C @ Um) / (C @ W)[:, None]; a = Um.sum(0) / W.sum()
    print(f'\n{ime}: {len(W)} bolnikov, {int(y[m].sum())} ekspandiranih od {int(m.sum())} celic')
    for i, k in enumerate(t):
        print(f'  {k:32s} {a[i]:.3f} [{np.percentile(B[:, i], 2.5):.3f}, {np.percentile(B[:, i], 97.5):.3f}]')
    return a, B, list(t)
cd8 = sing & (c.cd8.to_numpy() == 1)
a, B, im = tabela({k: v for k, v in X.items() if k != 'cd8'}, cd8, 'Samo CD8, kloni z eno celico')
i = {k: j for j, k in enumerate(im)}
for x, z in [('gem_ras_T', 'vsi_geni'), ('gem_podsistemi_T_glajeno', 'vsi_geni'), ('metabolni', 'nemetabolni'), ('stanja', 'vsi_geni'), ('gem_ras_T', 'stanja')]:
    d = B[:, i[x]] - B[:, i[z]]; print(f'  razlika {x} - {z}: {a[i[x]] - a[i[z]]:+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]')
n = {'cd8+kakovost': osn}
n.update({f'{k}+osnova': np.hstack([v, osn]) for k, v in X.items() if k not in ('cd8', 'kakovost')})
a, B, im = tabela(n, sing, 'Vsi kloni z eno celico, nabor + CD4/CD8 + kakovost')
for j, k in enumerate(im[1:], 1):
    d = B[:, j] - B[:, 0]; print(f'  dodano {k:30s} {a[j] - a[0]:+.3f} [{np.percentile(d, 2.5):+.3f}, {np.percentile(d, 97.5):+.3f}]')
