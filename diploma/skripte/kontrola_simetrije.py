"""Kontrola obrnjenega casa: logisticna regresija na RNA napoveduje ekspanzijo naprej in krcenje nazaj.

Uporaba: kontrola_simetrije.py data_labels.pkl data_rna_pca.pkl
"""
"""Casovno simetricna kontrola z intervali: bootstrap po bolnikih, prenos modela naprej -> nazaj, AUC pri bolnikih 23 in 24."""
import pandas as pd, numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
rng = np.random.default_rng(0)
lab = pd.read_pickle(sys.argv[1]).rename(columns={'Treatment Stage':'Stage','CDR3(Beta1)':'tcr'})
X = np.asarray(pd.read_pickle(sys.argv[2]), dtype=np.float32)
lab['q'] = lab['Tissue'].map({0:'B',1:'T'}) + lab['Stage'].map({0:'B',1:'A'}); lab['row'] = np.arange(len(lab))
cnt = lab.groupby(['Patient','tcr','q']).size().unstack(fill_value=0)
pts = [p for p in lab.Patient.unique() if {'BB','BA'} <= set(lab[lab.Patient==p].q)]
def naloga(src, dst):
    d = lab[(lab.q==src) & lab.Patient.isin(pts)].copy(); k = cnt.loc[list(zip(d.Patient, d.tcr))]
    d['k_src'] = k[src].values; d['k_dst'] = k[dst].values; d = d[d.k_src==1].copy(); d['y'] = (d.k_dst>=2).astype(int); return d
F, B = naloga('BB','BA'), naloga('BA','BB')
def model(): return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000))
def lopo(d, d_cross=None):
    s = np.full(len(d), np.nan); sc = None if d_cross is None else np.full(len(d_cross), np.nan)
    for p in sorted(d.Patient.unique()):
        te = (d.Patient==p).values; tr = ~te
        m = model().fit(X[d.row.values[tr]], d.y.values[tr]); s[te] = m.decision_function(X[d.row.values[te]])
        if d_cross is not None:
            tc = (d_cross.Patient==p).values
            if tc.any(): sc[tc] = m.decision_function(X[d_cross.row.values[tc]])
    return s, sc
sF, sFB = lopo(F, B)   # model naprej, uporabljen tudi na nalogi nazaj (isti izpusceni bolnik)
sB, sBF = lopo(B, F)
a = lambda d, s: roc_auc_score(d.y, s)
print(f'naprej {a(F,sF):.3f} | nazaj {a(B,sB):.3f} | model naprej na nalogi nazaj {a(B,sFB):.3f} | model nazaj na nalogi naprej {a(F,sBF):.3f}')
# bootstrap po bolnikih za razliko naprej - nazaj
P = np.array(pts); diffs = []
for _ in range(2000):
    bs = rng.choice(P, len(P), replace=True)
    iF = np.concatenate([np.where(F.Patient.values==p)[0] for p in bs]); iB = np.concatenate([np.where(B.Patient.values==p)[0] for p in bs])
    if F.y.values[iF].sum()==0 or B.y.values[iB].sum()==0: continue
    diffs.append(roc_auc_score(F.y.values[iF], sF[iF]) - roc_auc_score(B.y.values[iB], sB[iB]))
print(f'razlika naprej - nazaj: {a(F,sF)-a(B,sB):+.3f}, 95 % bootstrap po bolnikih [{np.percentile(diffs,2.5):+.3f}, {np.percentile(diffs,97.5):+.3f}]')
for p in [23, 24]:
    for nm, d, s in [('naprej', F, sF), ('nazaj', B, sB)]:
        m = (d.Patient==p).values
        print(f'  bolnik {p} {nm}: celic {m.sum()}, poz. {int(d.y[m].sum())}, AUC {roc_auc_score(d.y[m], s[m]):.3f}' if d.y[m].nunique()==2 else f'  bolnik {p} {nm}: en razred')
