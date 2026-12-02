#!/usr/bin/env python3
"""Dodatne preverbe k napoved_rna.py: šum resničnega premika in raztros ponovljenega AUC ekspanzije.

1. sum_premika.json       velikost resničnega premika ||Δ|| po kontrastih, šum bootstrapa po klonih
                          (koren povprečja ||Δ_b − Δ||²) in velikost premika krvi pri vseh bolnikih z obema vzorcema krvi.
2. mc_auc.json            AUC ekspanzije (our_expansion_prediction) v 8 ponovitvah z drugimi naključnimi z in
                          drugim vrstnim redom požrešnega združevanja, za izbrane zagone, ob vrednosti iz loga.
3. primerjava_y_P24.json  P24 rna_tcr semeni 0 in 1: ali so oznake enake kot v logu, koliko celic ima oceno nad 0,
                          koliko od teh je ekspandiranih in koliko se jih ujema z logom (4 ponovitve).

Zagon (iste mape kot napoved_rna.py, skripta mora biti v isti mapi kot napoved_rna.py):
  python napoved_rna_dodatno.py --podatki /content/podatki --zagoni /content/zagoni --logi /content/logi --izhod /content/izhod
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import torch
from sklearn.metrics import roc_auc_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import napoved_rna as nr  # noqa: E402

MC_ZAGONI = [(24, 'rna_tcr', 0), (24, 'rna_tcr', 1), (24, 'rna_flux_tcr', 0), (23, 'rna_tcr', 0)]
MC_PONOVITVE = 8
Y_ZAGONI = [('rna_tcr', 0), ('rna_tcr', 1)]
Y_PONOVITVE = 4


def sum_premika(P):
    out = {}
    for p in (23, 24):
        B = nr.pripravi_bolnika(P, p, 2000)
        for ime in B['kontrasti']:
            d, db = B['delta'][ime], B['delta_b'][ime]
            sum_ = np.sqrt(np.nanmean(((db - d) ** 2).sum(1)))
            out[f'{p}|{ime}'] = {'norma_delta': float(np.linalg.norm(d)), 'sum_bootstrap': float(sum_),
                                 'razmerje_sum_signal': float(sum_ / np.linalg.norm(d)),
                                 'norma_delta_ucni': float(np.linalg.norm(B['delta_ucni'][ime])),
                                 'n_ucnih': len(B['ucni_bolniki'][ime])}
    norme = {}
    for j in np.unique(P['bolnik']):
        a, b = (P['bolnik'] == j) & (P['kvadrant'] == 0), (P['bolnik'] == j) & (P['kvadrant'] == 1)
        if a.sum() >= 50 and b.sum() >= 50:
            norme[int(j)] = float(np.linalg.norm(P['rna'][b].mean(0) - P['rna'][a].mean(0)))
    out['norme_premika_krvi_vsi'] = norme
    return out


def priprava_zagona(P, zagoni, p, v, s):
    B = nr.pripravi_bolnika(P, p, 10)
    pot = os.path.join(zagoni, f'P{p}', f'seed{s}', v)
    G = nr.nalozi_model(os.path.join(pot, 'model.pth'))
    npz = np.load(os.path.join(pot, 'preds.npz'))
    bb = B['kv'] == 0
    zs = np.stack([npz[f'recon_{b}_z'] for b in G.veje]).astype(np.float32)
    D = G.dimz
    mu = torch.from_numpy(zs[..., :D].mean(0)[bb])
    lv = torch.from_numpy(zs[..., D:].mean(0)[bb])
    resn = P['stevila'][P['klon'][B['ho']][bb]]
    return G, mu, lv, float(npz['thresh_fitted']), (resn[:, 0] < resn[:, 1]).astype(int)


@torch.no_grad()
def ponovi_auc(G, mu, lv, prag, x, p, seme_z, seme_rng, vrni_razdalje=False):
    n_bb, D = mu.shape
    K = max(1, 10000 // n_bb)
    std = lv.mul(0.5).exp()
    Zs = (mu[None] + torch.randn(K, n_bb, D, generator=torch.Generator().manual_seed(seme_z)) * std[None]).reshape(K * n_bb, D)
    T = [nr.dekodiraj_v_pogoju(G, 'tcr', Zs, q, p).numpy() for q in (0, 1)]
    rng = np.random.default_rng(seme_rng)
    kl = [nr.psevdo_klonalnost(T[i], prag / 2, rng).reshape(K, n_bb).mean(0) for i in range(2)]
    with np.errstate(divide='ignore', invalid='ignore'):
        y = np.nan_to_num(kl[1] / kl[0], nan=0.0, posinf=0.0, neginf=0.0) * (kl[0] >= 2)
    razd = None
    if vrni_razdalje:
        Dm = nr.pairwise_distances(T[0][:2000], T[0][:2000], metric='l1')
        np.fill_diagonal(Dm, np.inf)
        razd = Dm.min(1)
    return float(roc_auc_score(x, y)), y, K, razd


def mc_auc(P, zagoni, logi):
    out = []
    for p, v, s in MC_ZAGONI:
        G, mu, lv, prag, x = priprava_zagona(P, zagoni, p, v, s)
        aucs = [ponovi_auc(G, mu, lv, prag, x, p, 500 + r, 900 + r)[0] for r in range(MC_PONOVITVE)]
        out.append(dict(bolnik=p, razlicica=v, seme=s, auc_log=logi.get((v, p, s)), auc_ponovitve=aucs,
                        povprecje=float(np.mean(aucs)), sd=float(np.std(aucs, ddof=1)), n_poz=int(x.sum()), n=len(x)))
        nr.log(out[-1])
    return out


def primerjava_y(P, zagoni, mapa_logi):
    out = {}
    for v, s in Y_ZAGONI:
        log = json.load(open(glob.glob(os.path.join(mapa_logi, f'{v}_P24_seed{s}_*.json'))[0]))
        xl, yl = np.array(log['x_true']), np.array(log['y_score'])
        G, mu, lv, prag, x = priprava_zagona(P, zagoni, 24, v, s)
        rez = [ponovi_auc(G, mu, lv, prag, x, 24, 700 + r, 800 + r, vrni_razdalje=(r == 0)) for r in range(Y_PONOVITVE)]
        ys, najbl = [r[1] for r in rez], rez[0][3]
        out[f'{v}_s{s}'] = {
            'x_enak_logu': bool(np.array_equal(x, xl)), 'n_poz': int(x.sum()),
            'auc_log': float(roc_auc_score(xl, yl)), 'auc_ponovitve': [r[0] for r in rez],
            'log_y>0': int((yl > 0).sum()), 'ponovitve_y>0': [int((y > 0).sum()) for y in ys],
            'log_poz_y>0': int(((yl > 0) & (xl == 1)).sum()),
            'ponovitve_poz_y>0': [int(((y > 0) & (x == 1)).sum()) for y in ys],
            'presek_y>0_z_logom': [int(((y > 0) & (yl > 0)).sum()) for y in ys],
            'prag_pol': prag / 2, 'K': rez[0][2], 'mediana_razdalje_do_najblizjega_BB': float(np.median(najbl)),
            'delez_najblizjih_pod_pragom': float(np.mean(najbl < prag / 2)),
            'logvar_povp': float(lv.mean()), 'std_povp': float(lv.mul(0.5).exp().mean())}
        nr.log(out[f'{v}_s{s}'])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', required=True)
    ap.add_argument('--zagoni', required=True)
    ap.add_argument('--logi', required=True)
    ap.add_argument('--izhod', required=True)
    a = ap.parse_args()
    os.makedirs(a.izhod, exist_ok=True)
    P = nr.nalozi_podatke(a.podatki)
    for ime, f in (('sum_premika.json', lambda: sum_premika(P)),
                   ('mc_auc.json', lambda: mc_auc(P, a.zagoni, nr.beri_loge(a.logi))),
                   ('primerjava_y_P24.json', lambda: primerjava_y(P, a.zagoni, a.logi))):
        with open(os.path.join(a.izhod, ime), 'w') as fh:
            json.dump(f(), fh, indent=1)
        nr.log('zapisano', ime)


if __name__ == '__main__':
    main()
