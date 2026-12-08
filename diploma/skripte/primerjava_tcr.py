#!/usr/bin/env python3
"""Primerjava različice TRIM samo s TCR z ostalimi različicami in s številčnostjo klona (ablacija, 7. 12. 2026).

Bere ocene iz ekspanzija_mc.py (ocene/*.npz: y za vsako ponovitev, oznaka x, klon, številčnost klona v krvi pred
zdravljenjem) in izvirne zapise zagonov (results/logs/logs, ena ocena na zagon iz zvezka 04). Za bolnika 23 in 24:

  1. zagoni: AUC na celicah (povprečje in sd čez ponovitve ocene), AUC povprečja rangov čez ponovitve, AUC znotraj
     klonov z eno celico pred zdravljenjem (pred = 1), na ravni klonov, delež celic z y > 0 in AUC iz izvirnega
     zapisa;
  2. celice, kloni z eno celico in raven klonov: AUC številčnosti klona (krv_pred), ansamblov (povprečje rangov čez
     semena, vsak zagon s povprečjem rangov čez ponovitve) in posameznih zagonov z intervali (celice: bootstrap po
     klonih; raven klonov: DeLong, kloni so neodvisni);
  3. parne primerjave ansamblov s številčnostjo klona in z različico tcr (bootstrap po klonih, na ravni klonov DeLong);
  4. leks[...]: celice razvrstimo po številčnosti klona, vezi razbije ocena TRIM (ali ocena pove kaj o klonih enake
     številčnosti);
  5. mehanizem: delež celic z y > 0 po številčnosti klona in Spearmanova korelacija ocene s številčnostjo klona.

Statistične funkcije so iz colab_preverba_klonov.ipynb (AUC z rangi, hitri DeLong, bootstrap po klonih z istimi
izbirami klonov za vse ocene, zato so razlike parne).

Zagon:
  python primerjava_tcr.py --ocene <izhod ekspanzija_mc> [<še ena mapa> ...] --logi results/logs/logs --izhod <mapa>
"""
import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata, spearmanr

N_BOOT = 2000
SEME_BOOT = 0
Z95 = norm.ppf(0.975)
VRSTNI_RED = ['rna_tcr', 'rna_flux_tcr', 'rna_gem_tcr', 'flux_tcr', 'tcr']
IMENA = {'rna_tcr': 'RNA + TCR', 'rna_flux_tcr': 'RNA + fluksi + TCR', 'rna_gem_tcr': 'RNA + Human-GEM + TCR',
         'flux_tcr': 'fluksi + TCR', 'tcr': 'samo TCR', 'krv_pred': 'številčnost klona (kri pred)'}
VELIKOSTI = [(1, 1, '1'), (2, 2, '2'), (3, 5, '3-5'), (6, 10, '6-10'), (11, np.inf, '>10')]


# --- statistika (kot v colab_preverba_klonov.ipynb) -------------------------------------------------------------
def auc_stolpci(x, M):
    x = np.asarray(x, bool)
    M = np.asarray(M, float).reshape(len(x), -1)
    m = int(x.sum())
    n = len(x) - m
    if m == 0 or n == 0:
        return np.full(M.shape[1], np.nan)
    r = rankdata(M, axis=0)
    return (r[x].sum(0) - m * (m + 1) / 2) / (m * n)


def delong(x, M):
    x = np.asarray(x, bool)
    M = np.asarray(M, float).reshape(len(x), -1).T
    poz, neg = M[:, x], M[:, ~x]
    m, n = poz.shape[1], neg.shape[1]
    if m < 2 or n < 2:
        k = M.shape[0]
        return auc_stolpci(x, M.T), np.full((k, k), np.nan)
    tx = rankdata(poz, axis=1)
    ty = rankdata(neg, axis=1)
    tz = rankdata(np.hstack([poz, neg]), axis=1)
    auc = tz[:, :m].sum(1) / (m * n) - (m + 1) / (2 * n)
    v01 = (tz[:, :m] - tx) / n
    v10 = 1 - (tz[:, m:] - ty) / m
    S = np.atleast_2d(np.cov(v01)) / m + np.atleast_2d(np.cov(v10)) / n
    return auc, S


def boot_auc(x, M, kloni, n_boot=N_BOOT, seme=SEME_BOOT):
    x = np.asarray(x, bool)
    M = np.asarray(M, float).reshape(len(x), -1)
    _, inv = np.unique(kloni, return_inverse=True)
    inv = inv.ravel()
    red = np.argsort(inv, kind='stable')
    dolz = np.bincount(inv)
    zac = np.concatenate([[0], np.cumsum(dolz)[:-1]])
    K = len(dolz)
    rng = np.random.default_rng(seme)
    out = np.empty((n_boot, M.shape[1]))
    for b in range(n_boot):
        s = rng.integers(0, K, K)
        L = dolz[s]
        idx = red[np.repeat(zac[s] - np.cumsum(L) + L, L) + np.arange(L.sum())]
        out[b] = auc_stolpci(x[idx], M[idx])
    return out


def interval(v):
    v = v[np.isfinite(v)]
    return (np.nan, np.nan) if len(v) == 0 else tuple(np.percentile(v, [2.5, 97.5]))


def tabela(bolnik, raven, skupina, x, M, imena, kloni, z_bootom=True):
    auc, S = delong(x, M)
    B = boot_auc(x, M, kloni) if z_bootom else None
    vr = []
    for i, ime in enumerate(imena):
        se = np.sqrt(S[i, i]) if np.isfinite(S[i, i]) else np.nan
        bl, bh = interval(B[:, i]) if B is not None else (np.nan, np.nan)
        vr.append({'bolnik': bolnik, 'raven': raven, 'skupina': skupina, 'ocena': ime, 'n': int(len(x)),
                   'n_poz': int(np.sum(x)), 'n_klonov': int(len(np.unique(kloni))),
                   'n_poz_klonov': int(len(np.unique(np.asarray(kloni)[np.asarray(x, bool)]))), 'auc': auc[i],
                   'delong_sp': max(0.0, auc[i] - Z95 * se), 'delong_zg': min(1.0, auc[i] + Z95 * se),
                   'boot_sp': bl, 'boot_zg': bh})
    return vr, auc, S, B


def primerjava(bolnik, raven, skupina, ime_a, ime_b, i, j, auc, S, B):
    d = auc[i] - auc[j]
    var = S[i, i] + S[j, j] - 2 * S[i, j]
    z = d / np.sqrt(var) if np.isfinite(var) and var > 0 else np.nan
    db = (B[:, i] - B[:, j]) if B is not None else np.array([])
    db = db[np.isfinite(db)]
    bl, bh = interval(db)
    pb = min(1.0, 2 * min((db <= 0).mean(), (db >= 0).mean())) if len(db) else np.nan
    return {'bolnik': bolnik, 'raven': raven, 'skupina': skupina, 'ocena_a': ime_a, 'ocena_b': ime_b,
            'auc_a': auc[i], 'auc_b': auc[j], 'razlika': d,
            'delong_p': 2 * norm.sf(abs(z)) if np.isfinite(z) else np.nan, 'boot_sp': bl, 'boot_zg': bh,
            'boot_p': pb}


# --- branje ----------------------------------------------------------------------------------------------------
def beri_ocene(mape):
    """ocene/{razl}_P{p}_s{s}.npz iz ene ali več map; pri podvojenem zagonu velja zadnja mapa."""
    zag = {}
    for m in mape:
        for f in sorted(glob.glob(os.path.join(m, '**', 'ocene', '*.npz'), recursive=True)):
            ime = os.path.basename(f)[:-4]
            razl, p, s = ime.rsplit('_', 2)
            with np.load(f) as d:
                zag[(razl, int(p[1:]), int(s[1:]))] = {k: d[k] for k in d.files} | {'pot': f}
    return zag


def beri_loge(mapa):
    zapisi = {}
    for pot in sorted(glob.glob(os.path.join(mapa or '', '*.json'))):
        try:
            r = json.load(open(pot, encoding='utf-8'))
        except (OSError, ValueError):
            continue
        if not {'variant', 'heldout_patient', 'seed', 'x_true', 'y_score'} <= set(r) or r['seed'] is None:
            continue
        k = (r['variant'], int(r['heldout_patient']), int(r['seed']))
        zapisi.setdefault(k, []).append((str(r.get('timestamp', '')), r))
    return {k: sorted(v, key=lambda t: t[0])[0][1] for k, v in zapisi.items()}   # prvi po času, kot preverba


def razvrsti(razlicice):
    return sorted(razlicice, key=lambda r: (VRSTNI_RED.index(r) if r in VRSTNI_RED else 99, r))


# --- analiza enega bolnika -------------------------------------------------------------------------------------
def analiza(p, zag, logi):
    kljuci = sorted(k for k in zag if k[1] == p)
    razl = razvrsti({k[0] for k in kljuci})
    ref = zag[kljuci[0]]
    x, klon, pred = ref['x'].astype(bool), ref['klon'].astype(int), ref['pred'].astype(float)
    for k in kljuci:
        assert np.array_equal(zag[k]['x'].astype(bool), x) and np.array_equal(zag[k]['klon'], klon), \
            f'{k}: celice ali oznake se ne ujemajo'
    for k, r in logi.items():
        if k[1] == p:
            assert np.array_equal(np.asarray(r['x_true'], bool), x), f'zapis {k}: oznake se ne ujemajo'
    ena = pred == 1
    uk, inv = np.unique(klon, return_inverse=True)
    inv = inv.ravel()
    xk = (np.bincount(inv, weights=x) / np.bincount(inv)) > 0.5

    v_zag, v_auc, v_prim, v_mehan = [], [], [], []
    ocene = {'krv_pred': pred}
    for r in razl:
        semena = sorted(k[2] for k in kljuci if k[0] == r)
        Ys = []
        for s in semena:
            Y = zag[(r, p, s)]['y'].astype(float)
            ym = np.mean([rankdata(v) for v in Y], 0)       # povprečje rangov čez ponovitve ocene
            Ys.append(ym)
            ocene[f'{r}:s{s}'] = ym
            a_cel = auc_stolpci(x, Y.T)
            a_ena = auc_stolpci(x[ena], Y[:, ena].T)
            a_vec = auc_stolpci(x[~ena], Y[:, ~ena].T)
            yk = np.bincount(inv, weights=ym) / np.bincount(inv)
            lg = logi.get((r, p, s))
            v_zag.append({'bolnik': p, 'razlicica': r, 'seme': s, 'ponovitev': Y.shape[0],
                          'K': int(zag[(r, p, s)]['K']), 'prag': float(zag[(r, p, s)]['prag']),
                          'auc_celice_povp': np.nanmean(a_cel), 'auc_celice_sd': np.nanstd(a_cel, ddof=1),
                          'auc_celice_min': np.nanmin(a_cel), 'auc_celice_max': np.nanmax(a_cel),
                          'auc_povprecje_rangov': auc_stolpci(x, ym)[0],
                          'auc_pred1_povp': np.nanmean(a_ena), 'auc_pred1_sd': np.nanstd(a_ena, ddof=1),
                          'auc_pred1_povprecje_rangov': auc_stolpci(x[ena], ym[ena])[0],
                          'auc_pred2plus_povp': np.nanmean(a_vec), 'auc_kloni_povprecje_rangov': auc_stolpci(xk, yk)[0],
                          'delez_y_poz': float((Y > 0).mean()), 'delez_y_poz_pred1': float((Y[:, ena] > 0).mean()),
                          'delez_y_poz_pred2plus': float((Y[:, ~ena] > 0).mean()),
                          'spearman_y_pred': spearmanr(ym, pred)[0],
                          'auc_izvirni_zapis': float(auc_stolpci(x, np.asarray(lg['y_score'], float))[0]) if lg else np.nan})
            for lo, hi, ime in VELIKOSTI:
                m = (pred >= lo) & (pred <= hi)
                if m.any():
                    v_mehan.append({'bolnik': p, 'razlicica': r, 'seme': s, 'velikost_krv_pred': ime,
                                    'n_celic': int(m.sum()), 'delez_eksp': float(x[m].mean()),
                                    'delez_y_poz': float((Y[:, m] > 0).mean()), 'povprecni_y': float(Y[:, m].mean())})
        if len(Ys) > 1:
            ocene[f'{r}:ansambel'] = np.mean([rankdata(v) for v in Ys], 0)
    ansambli = [f'{r}:ansambel' for r in razl if f'{r}:ansambel' in ocene]
    for a in ansambli:
        ocene[f'leks[{a}]'] = pred + rankdata(ocene[a]) / (len(pred) + 1)
    imena = list(ocene)
    I = {ime: i for i, ime in enumerate(imena)}
    M = np.column_stack([ocene[i] for i in imena])

    # celice (vse)
    vr, auc, S, B = tabela(p, 'celice', 'vse', x, M, imena, klon)
    v_auc += vr
    for a in [i for i in imena if i != 'krv_pred']:
        v_prim.append(primerjava(p, 'celice', 'vse', a, 'krv_pred', I[a], I['krv_pred'], auc, S, B))
    if 'tcr:ansambel' in I:
        for a in ansambli:
            if a != 'tcr:ansambel':
                v_prim.append(primerjava(p, 'celice', 'vse', a, 'tcr:ansambel', I[a], I['tcr:ansambel'], auc, S, B))

    # kloni z eno celico pred zdravljenjem (celica = klon) in kloni z vsaj dvema celicama
    brez_leks = [i for i in imena if not i.startswith('leks[')]
    Mb = np.column_stack([ocene[i] for i in brez_leks])
    Ib = {ime: i for i, ime in enumerate(brez_leks)}
    for sk, m in (('pred=1', ena), ('pred>=2', ~ena)):
        if m.sum() == 0 or x[m].sum() == 0:
            continue
        vr, auc_s, S_s, B_s = tabela(p, 'celice', sk, x[m], Mb[m], brez_leks, klon[m])
        v_auc += vr
        if 'tcr:ansambel' in Ib:
            for a in [i for i in brez_leks if i.endswith(':ansambel') and i != 'tcr:ansambel']:
                v_prim.append(primerjava(p, 'celice', sk, a, 'tcr:ansambel', Ib[a], Ib['tcr:ansambel'], auc_s, S_s, B_s))
        if sk == 'pred>=2':
            for a in [i for i in brez_leks if i.endswith(':ansambel')]:
                v_prim.append(primerjava(p, 'celice', sk, a, 'krv_pred', Ib[a], Ib['krv_pred'], auc_s, S_s, B_s))

    # raven klonov
    Mk = np.column_stack([np.bincount(inv, weights=M[:, i]) / np.bincount(inv) for i in range(M.shape[1])])
    vr, auc_k, S_k, _ = tabela(p, 'kloni', 'vse', xk, Mk, imena, uk, z_bootom=False)
    v_auc += vr
    for a in ansambli:
        v_prim.append(primerjava(p, 'kloni', 'vse', a, 'krv_pred', I[a], I['krv_pred'], auc_k, S_k, None))
        if a != 'tcr:ansambel' and 'tcr:ansambel' in I:
            v_prim.append(primerjava(p, 'kloni', 'vse', a, 'tcr:ansambel', I[a], I['tcr:ansambel'], auc_k, S_k, None))
    opis = {'n_celic': int(len(x)), 'n_eksp_celic': int(x.sum()), 'n_klonov': int(len(uk)),
            'n_eksp_klonov': int(xk.sum()), 'n_klonov_pred1': int(len(np.unique(klon[ena]))),
            'n_eksp_klonov_pred1': int(len(np.unique(klon[ena & x])))}
    return v_zag, v_auc, v_prim, v_mehan, opis


def oblikuj(v, d=3):
    return '–' if v is None or not np.isfinite(v) else f'{v:.{d}f}'.replace('.', ',')


def markdown(df_zag, df_auc, df_prim, opisi):
    """Kratke tabele za opombo (decimalna vejica)."""
    vr = []
    for p, o in opisi.items():
        vr.append(f'\n### Bolnik {p}\n')
        vr.append(f'Celic krvi pred zdravljenjem {o["n_celic"]} (ekspandiranih {o["n_eksp_celic"]}), klonov '
                  f'{o["n_klonov"]} (ekspandiranih {o["n_eksp_klonov"]}), klonov z eno celico {o["n_klonov_pred1"]} '
                  f'(ekspandiranih {o["n_eksp_klonov_pred1"]}).\n')
        vr.append('| Ocena | Celice | Kloni z eno celico | Raven klonov |')
        vr.append('|---|---|---|---|')

        def celica(raven, sk, ime, interval_st):
            r = df_auc[(df_auc.bolnik == p) & (df_auc.raven == raven) & (df_auc.skupina == sk) & (df_auc.ocena == ime)]
            if r.empty:
                return '–'
            r = r.iloc[0]
            return f'{oblikuj(r.auc)} ({oblikuj(r[interval_st[0]])}–{oblikuj(r[interval_st[1]])})'
        for ime in ['krv_pred'] + [f'{r}:ansambel' for r in VRSTNI_RED]:
            if not ((df_auc.bolnik == p) & (df_auc.ocena == ime)).any():
                continue
            naziv = IMENA.get(ime.split(':')[0], ime) + (', ansambel' if ':' in ime else '')
            vr.append(f'| {naziv} | {celica("celice", "vse", ime, ("boot_sp", "boot_zg"))} | '
                      f'{celica("celice", "pred=1", ime, ("boot_sp", "boot_zg"))} | '
                      f'{celica("kloni", "vse", ime, ("delong_sp", "delong_zg"))} |')
        vr.append('\nPosamezni zagoni (AUC na celicah, povprečje ± sd čez ponovitve ocene; v oklepaju izvirni zapis):\n')
        vr.append('| Različica | seme 0 | seme 1 | seme 2 |')
        vr.append('|---|---|---|---|')
        for r in VRSTNI_RED:
            d = df_zag[(df_zag.bolnik == p) & (df_zag.razlicica == r)].set_index('seme')
            if d.empty:
                continue
            cel = []
            for s in (0, 1, 2):
                if s in d.index:
                    z = d.loc[s]
                    zp = f' ({oblikuj(z.auc_izvirni_zapis)})' if np.isfinite(z.auc_izvirni_zapis) else ''
                    cel.append(f'{oblikuj(z.auc_celice_povp)} ± {oblikuj(z.auc_celice_sd)}{zp}')
                else:
                    cel.append('–')
            vr.append(f'| {IMENA[r]} | ' + ' | '.join(cel) + ' |')
    return '\n'.join(vr) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--ocene', nargs='+', required=True)
    ap.add_argument('--logi', default=None)
    ap.add_argument('--bolniki', type=int, nargs='+', default=[23, 24])
    ap.add_argument('--izhod', required=True)
    a = ap.parse_args()
    izhod = os.path.join(a.izhod, time.strftime('%Y%m%d-%H%M%S'))
    os.makedirs(izhod)
    zag = beri_ocene(a.ocene)
    logi = beri_loge(a.logi)
    print(f'Zagonov z ocenami: {len(zag)}, izvirnih zapisov: {len(logi)}', flush=True)
    V = {k: [] for k in ('zag', 'auc', 'prim', 'mehan')}
    opisi = {}
    for p in a.bolniki:
        if not any(k[1] == p for k in zag):
            continue
        z, au, pr, me, opis = analiza(p, zag, logi)
        V['zag'] += z
        V['auc'] += au
        V['prim'] += pr
        V['mehan'] += me
        opisi[p] = opis
    df = {k: pd.DataFrame(v) for k, v in V.items()}
    df['zag'].to_csv(os.path.join(izhod, 'zagoni.csv'), index=False)
    df['auc'].to_csv(os.path.join(izhod, 'auc.csv'), index=False)
    df['prim'].to_csv(os.path.join(izhod, 'primerjave.csv'), index=False)
    df['mehan'].to_csv(os.path.join(izhod, 'mehanizem_y.csv'), index=False)
    md = markdown(df['zag'], df['auc'], df['prim'], opisi)
    with open(os.path.join(izhod, 'tabele.md'), 'w', encoding='utf-8') as f:
        f.write(md)
    with open(os.path.join(izhod, 'povzetek.json'), 'w', encoding='utf-8') as f:
        json.dump({'bolniki': opisi, 'n_boot': N_BOOT, 'zagoni': [f'{k[0]}:P{k[1]}:s{k[2]}' for k in sorted(zag)],
                   'viri_ocen': sorted({os.path.dirname(os.path.dirname(v['pot'])) for v in zag.values()}),
                   'izvirni_zapisi': sorted(f'{k[0]}:P{k[1]}:s{k[2]}' for k in logi)}, f, indent=2,
                  ensure_ascii=False)
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 30)
    print(md)
    print(df['prim'][['bolnik', 'raven', 'skupina', 'ocena_a', 'ocena_b', 'auc_a', 'auc_b', 'razlika', 'boot_sp',
                      'boot_zg', 'boot_p', 'delong_p']].round(3).to_string())
    print('Shranjeno v', izhod)


if __name__ == '__main__':
    main()
