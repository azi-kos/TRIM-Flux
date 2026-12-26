"""Nicelni model vzorcenja: koliksen AUC da stevilcnost klona, ce se noben klon ne spremeni.

Za vsak klon ostane K = k_pred + k_po enak, k_pred' ~ Bin(K, N_pred/(N_pred+N_po)).
Uporaba: kontrola_vzorcenja.py data_labels.pkl df_all_tcrs.pkl [ponovitve] [izhod.csv]
"""
import pandas as pd, numpy as np, sys
from sklearn.metrics import roc_auc_score
from scipy.stats import binom
rng = np.random.default_rng(0)
lab = pd.read_pickle(sys.argv[1]); tcrs = pd.read_pickle(sys.argv[2])
R = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
lab = lab.rename(columns={'Treatment Stage':'Stage','CDR3(Beta1)':'tcr'})
lab['q'] = lab['Tissue'].map({0:'B',1:'T'}) + lab['Stage'].map({0:'B',1:'A'})
# preveri preslikavo stolpcev df_all_tcrs
pooled = lab.groupby(['tcr','q']).size().unstack(fill_value=0)
for col, q in zip(['1','2','3','4'], ['BB','BA','TB','TA']):
    a = tcrs[col].fillna(0).values[pooled.index.values]; b = pooled[q].values if q in pooled else 0
    print(f'df_all_tcrs[{col}] == stevilo {q}:', np.array_equal(a, b))

def auc_cells(kpre, kpost, frac=False, Npre=None, Npost=None):
    m = kpre > 0
    w = kpre[m]; s = kpre[m]
    y = (kpost[m]/Npost > kpre[m]/Npre) if frac else (kpost[m] > kpre[m])
    if y.all() or (~y).all(): return np.nan, int((w*y).sum()), int(y.sum())
    yy = np.repeat(y, w); ss = np.repeat(s, w)
    return roc_auc_score(yy, ss), int((w*y).sum()), int(y.sum())

def auc_clones(kpre, kpost):
    m = kpre > 0; y = kpost[m] > kpre[m]
    if y.all() or (~y).all(): return np.nan
    return roc_auc_score(y, kpre[m])

rows = []
for p, d in lab.groupby('Patient'):
    c = d.groupby(['tcr','q']).size().unstack(fill_value=0)
    if 'BB' not in c or 'BA' not in c: continue
    kpre = c['BB'].values; kpost = c['BA'].values
    Npre, Npost = kpre.sum(), kpost.sum()
    if Npre == 0 or Npost == 0: continue
    pi = Npre/(Npre+Npost)
    a_obs, ncell, nclon = auc_cells(kpre, kpost)
    a_obs_f, ncell_f, nclon_f = auc_cells(kpre, kpost, True, Npre, Npost)
    ac_obs = auc_clones(kpre, kpost)
    K = kpre + kpost
    nulls, nulls_c, ncell0, nclon0, nulls_f = [], [], [], [], []
    for r in range(R):
        kp = rng.binomial(K, pi); kq = K - kp
        a, nc, ncl = auc_cells(kp, kq); nulls.append(a); ncell0.append(nc); nclon0.append(ncl)
        nulls_f.append(auc_cells(kp, kq, True, Npre, Npost)[0])
        nulls_c.append(auc_clones(kp, kq))
    nulls = np.array(nulls); nulls_c = np.array(nulls_c); nulls_f = np.array(nulls_f)
    # znacilnost ekspanzije posameznega klona (enostranski binomski test, pogojno na K)
    m = kpre > 0
    pval = binom.sf(kpost[m]-1, K[m], 1-pi)  # P(X >= kpost)
    exp_raw = kpost[m] > kpre[m]
    sig = pval < 0.05
    single = kpre[m] == 1
    rows.append(dict(bolnik=p, N_pre=Npre, N_post=Npost, razmerje=round(Npost/Npre,2),
        kl_eksp=nclon, cel_eksp=ncell, auc_opaz=round(a_obs,3),
        auc_nic=round(np.nanmean(nulls),3), auc_nic_lo=round(np.nanpercentile(nulls,2.5),3), auc_nic_hi=round(np.nanpercentile(nulls,97.5),3),
        p_nic=round((np.sum(nulls>=a_obs)+1)/(np.sum(~np.isnan(nulls))+1),3),
        kl_eksp_nic=round(np.mean(nclon0),1), cel_eksp_nic=round(np.mean(ncell0),1),
        auc_opaz_delez=round(a_obs_f,3), auc_nic_delez=round(np.nanmean(nulls_f),3),
        aucklon_opaz=round(ac_obs,3), aucklon_nic=round(np.nanmean(nulls_c),3),
        kl_znac=int(sig.sum()), kl_znac_ena=int((sig&single).sum()), kl_eksp_ena=int((exp_raw&single).sum()),
        kl_znac_med_eksp=int((sig&exp_raw).sum())))
df = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(df.to_string(index=False))
print('\nVsota: ekspandirani kloni', df.kl_eksp.sum(), '| v nicelnem modelu', round(df.kl_eksp_nic.sum(),1),
      '| znacilno ekspandirani (p<0.05)', df.kl_znac.sum(), '| od tega z eno celico', df.kl_znac_ena.sum(),
      '| ekspandirani z eno celico (surova oznaka)', df.kl_eksp_ena.sum())
print('Spearman AUC opaz. vs razmerje:', round(df[['auc_opaz','razmerje']].corr('spearman').iloc[0,1],3))
print('Spearman AUC nic. vs razmerje:', round(df[['auc_nic','razmerje']].corr('spearman').iloc[0,1],3))
print('Spearman AUC opaz. vs AUC nic.:', round(df[['auc_opaz','auc_nic']].corr('spearman').iloc[0,1],3))
df.to_csv(sys.argv[4] if len(sys.argv) > 4 else 'nicelni_model.csv', index=False)
