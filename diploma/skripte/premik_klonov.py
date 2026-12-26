"""Ponovljivost premika stanja klona med vzorcema: ujemanje dveh polovic celic istega klona.

Uporaba: premik_klonov.py data_labels.pkl data_rna_pca.pkl
"""
import pandas as pd, numpy as np, sys
rng = np.random.default_rng(1)
lab = pd.read_pickle(sys.argv[1]).rename(columns={'Treatment Stage':'Stage','CDR3(Beta1)':'tcr'})
Xall = np.asarray(pd.read_pickle(sys.argv[2]), dtype=np.float64)
lab['q'] = lab['Tissue'].map({0:'B',1:'T'}) + lab['Stage'].map({0:'B',1:'A'}); lab['row'] = np.arange(len(lab))
blood = lab[lab.q.isin(['BB','BA'])]
groups = []
for p, d in blood.groupby('Patient'):
    bb = d[d.q=='BB']; ba = d[d.q=='BA']
    if len(bb)==0 or len(ba)==0: continue
    groups.append((p, bb, ba))
def run(X, perm, MIN=2):
    S1=[];S2=[];R1=[];R2=[]
    for p, bb, ba in groups:
        tb, ta = bb.tcr.values.copy(), ba.tcr.values.copy()
        if perm: rng.shuffle(tb); rng.shuffle(ta)
        mu_bb, mu_ba = X[bb.row].mean(0), X[ba.row].mean(0); g = mu_ba - mu_bb
        sb = pd.Series(bb.row.values).groupby(tb).apply(np.array); sa = pd.Series(ba.row.values).groupby(ta).apply(np.array)
        for c in set(sb.index) & set(sa.index):
            ib, ia = sb[c].copy(), sa[c].copy()
            if len(ib) < MIN or len(ia) < MIN: continue
            rng.shuffle(ib); rng.shuffle(ia); hb, ha = len(ib)//2, len(ia)//2
            # pozitivna kontrola: stanje klona v BB (odmik od povprecja bolnika) v dveh polovicah
            S1.append(X[ib[:hb]].mean(0)-mu_bb); S2.append(X[ib[hb:]].mean(0)-mu_bb)
            R1.append(X[ia[:ha]].mean(0)-X[ib[:hb]].mean(0)-g); R2.append(X[ia[ha:]].mean(0)-X[ib[hb:]].mean(0)-g)
    f = lambda A,B: (np.array(A)*np.array(B)).sum()/np.sqrt((np.array(A)**2).sum()*(np.array(B)**2).sum())
    return f(S1,S2), f(R1,R2), len(R1)
for k in [5, 10, 20, 100]:
    X = Xall[:, :k] / Xall[:, :k].std(0)   # standardizirane komponente (vsaka enaka teza)
    obs = np.array([run(X, False) for _ in range(10)]); nul = np.array([run(X, True) for _ in range(10)])
    print(f'PC1-{k:<3d} kloni {int(obs[0,2])}: stanje klona (poz. kontrola) {obs[:,0].mean():.3f} (nicla {nul[:,0].mean():.3f}) | '
          f'specificni premik klona {obs[:,1].mean():.3f} [{obs[:,1].min():.3f}, {obs[:,1].max():.3f}] (nicla {nul[:,1].mean():.3f} [{nul[:,1].min():.3f}, {nul[:,1].max():.3f}])')
