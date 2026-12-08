#!/usr/bin/env python3
"""Ponovljena ocena napovedi klonske ekspanzije (our_expansion_prediction iz zvezka 04) za poljubne zagone TRIM.

Postopek je enak kot v notebooks*/04_expansion_eval*.ipynb in v napoved_rna.py (oceni_zagon):
  - z celic krvi pred zdravljenjem (BB) izpuščenega bolnika: povprečje mu in logvar vseh vej (recon_*_z iz
    preds.npz); pri različici tcr je to samo veja TCR;
  - num_samples = max(1, int(10000 / n_BB)) vzorcev z ~ N(mu, exp(logvar)) za vsako celico, dekodiranih v TCR v
    pogojih kri pred (BB) in kri po (BA) z vložitvijo izpuščenega bolnika;
  - psevdokloni v vsakem pogoju s požrešnim združevanjem po razdalji L1 s pragom thresh_fitted / 2;
  - ocena celice y = povprečna številčnost psevdoklona v BA / v BB, enaka 0, če je ta v BB manjša od 2;
  - oznaka x = klon ima v krvi po zdravljenju več celic kot pred njim (števila iz df_all_tcrs, vsi bolniki).
Zvezek 04 to naredi enkrat, zato je AUC posameznega zagona odvisen od naključnih števil (sd okoli 0,01–0,02,
mc_auc.json v diploma/rezultati/napoved_rna). Tu oceno ponovimo R-krat (privzeto 10). Ponovitev r ima pri vseh
zagonih istega bolnika ista naključna števila (vzorci z in vrstni red združevanja), zato so primerjave med
različicami parne. Zvezek računa psevdoklone še za oba pogoja tumorja, ki pa na y ne vplivata.

Za vsak zagon zapiše:
  ocene/{različica}_P{bolnik}_s{seme}.npz  y (R × n_BB), x, klon, pred (številčnost klona v BB), velikosti
                                           psevdoklonov v BB in BA, auc po ponovitvah, prag, K
  logi/{različica}_P{bolnik}_seed{seme}_{čas}.json  zapis v obliki log_run iz zvezka 04 (x_true, y_score) s prvo
                                           ponovitvijo (ena ocena kot v zvezku), v »extra« vse ponovitve
in skupni povzetek.csv. Zagon brez preds.npz (P24 rna_tcr seme 2) dobi z iz enkoderjev, vložitve pogojev iz
ponovljenega paketa learn_emb in prag iz umeri_prag (vse kot v napoved_rna.py), za kar potrebuje še
data_rna_pca.pkl in tcr_ae/step_50100/data_tcr.pkl.

Zagon:
  python ekspanzija_mc.py --podatki /content/podatki --zagoni /content/zagoni /content/tcr/runs \
      --razlicice rna_tcr rna_flux_tcr flux_tcr tcr --izhod /content/tcr/ocena
"""
import argparse
import glob
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score

SKRIPTE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SKRIPTE)
import napoved_rna as nr  # noqa: E402  (model TRIM za poljubne veje, dekodiranje, umeri_prag)

N_TOCK = 10000
PONOVITVE = 10
SEME_EPS = 7000          # z: torch.Generator(SEME_EPS + 100 * bolnik + ponovitev)
SEME_GRUC = 8000         # vrstni red združevanja: default_rng([SEME_GRUC, bolnik, ponovitev, pogoj])
RAZLICICE = ['rna_tcr', 'rna_flux_tcr', 'flux_tcr', 'rna_gem_tcr', 'tcr']

_DNEVNIK = []


def log(*a):
    s = time.strftime('%H:%M:%S') + ' ' + ' '.join(str(x) for x in a)
    print(s, flush=True)
    _DNEVNIK.append(s)


def md5(pot, kos=1 << 22):
    h = hashlib.md5()
    with open(pot, 'rb') as f:
        for b in iter(lambda: f.read(kos), b''):
            h.update(b)
    return h.hexdigest()


def nalozi_model(pot):
    """Model TRIM s poljubnimi vejami; imena in širine vej preberemo iz uteži (tudi samo tcr)."""
    sd = torch.load(pot, map_location='cpu', weights_only=True)
    veje = [k[len('encoder_'):-len('.out.weight')] for k in sd if k.startswith('encoder_') and k.endswith('.out.weight')]
    veje = sorted(veje, key=lambda b: (b != 'rna', b == 'tcr', b))
    if 'tcr' not in veje:
        raise RuntimeError(f'{pot}: model nima veje tcr')
    sirine = {b: int(sd[f'decoder_{b}.out.weight'].shape[0]) for b in veje}
    b0 = veje[0]
    G = nr.TRIM(sirine, int(sd[f'encoder_{b0}.out.weight'].shape[0]) // 2, int(sd[f'encoder_{b0}.layer1.weight'].shape[0]),
                int(sd['bloodtumor_embeddings_matrix'].shape[1]), int(sd['patient_embeddings_matrix'].shape[0]))
    res = G.load_state_dict(sd, strict=False)
    if res.missing_keys:
        raise RuntimeError(f'manjkajoče uteži: {res.missing_keys[:5]}')
    return G.eval()


def nalozi_oznake(mapa):
    oz = nr.beri_pkl(os.path.join(mapa, 'data_labels.pkl'))
    lab = oz.values.astype(np.int64)
    col = {k: oz.columns.get_loc(c) for k, c in nr.STOLPCI.items()}
    lab = lab[lab[:, col['klon']] != nr.ID_NULL_TCR]
    stevila = nr.beri_pkl(os.path.join(mapa, 'df_all_tcrs.pkl')).fillna(0).values[:, :4].astype(float)
    return lab, col, stevila


def psevdo_klonalnost(T, prag, rng, naprava):
    """Velikost psevdoklona vsake vrstice: požrešno združevanje po L1 kot v our_expansion_prediction."""
    Tt = torch.as_tensor(T, dtype=torch.float32, device=naprava)
    A = (torch.cdist(Tt, Tt, p=1) < prag).cpu().numpy()
    n = len(T)
    pt = np.full(n, -1)
    prosti = np.ones(n, dtype=bool)
    cid = 0
    while prosti.any():
        i = rng.choice(np.flatnonzero(prosti))
        m = A[i] & prosti
        pt[m] = cid
        prosti &= ~m
        cid += 1
    _, inv, cnt = np.unique(pt, return_inverse=True, return_counts=True)
    return cnt[inv.ravel()], cid


@torch.no_grad()
def z_iz_enkoderjev(G, P, p, s):
    """Brez preds.npz (kot napoved_rna.oceni_zagon): vložitve iz ponovljenega learn_emb, z iz enkoderjev, prag."""
    ho = np.flatnonzero(P['bolnik'] == p)
    idx = nr.ponovi_learn_emb(P, p, s)
    nove = nr.vlozitve(G, {b: P[b][idx] for b in G.veje}, P['oznake'][idx], P['col'])
    for k, v in nove.items():
        getattr(G, k).copy_(v)
    Z = {b: nr.zakodiraj_celice(G, b, P[b][ho], P['tkivo'][ho], P['faza'][ho], P['bolnik'][ho]) for b in G.veje}
    B = {'ho': ho, 'kv': P['kvadrant'][ho], 'p': p}
    prag = nr.umeri_prag(G, P, B, np.random.default_rng([nr.SEME, p, s]))
    return Z, prag


@torch.no_grad()
def oceni(G, Z, prag, oznake_ho, stevila, p, ponovitve, naprava, n_tock=N_TOCK):
    kv = 2 * oznake_ho[:, 0] + oznake_ho[:, 1]
    bb = kv == 0
    D = G.dimz
    zs = np.stack([Z[b] for b in G.veje]).astype(np.float32)
    assert zs.shape[1] == len(kv), (zs.shape, len(kv))
    mu = torch.from_numpy(zs[..., :D].mean(0)[bb])
    std = torch.from_numpy(zs[..., D:].mean(0)[bb]).mul(0.5).exp()
    n_bb = mu.shape[0]
    K = max(1, n_tock // n_bb)
    klon = oznake_ho[bb, 2]
    resn = stevila[klon]
    x = resn[:, 0] < resn[:, 1]
    Y = np.zeros((ponovitve, n_bb), dtype=np.float32)
    KL = np.zeros((ponovitve, 2, n_bb), dtype=np.float32)
    auc, n_psevdo = [], []
    for r in range(ponovitve):
        eps = torch.randn(K, n_bb, D, generator=torch.Generator().manual_seed(SEME_EPS + 100 * int(p) + r))
        Zs = (mu[None] + eps * std[None]).reshape(K * n_bb, D)
        kl, nps = [], []
        for q in (0, 1):
            T = nr.dekodiraj_v_pogoju(G, 'tcr', Zs, q, p).numpy()
            c, n_ps = psevdo_klonalnost(T, prag / 2, np.random.default_rng([SEME_GRUC, int(p), r, q]), naprava)
            kl.append(c.reshape(K, n_bb).mean(0))
            nps.append(n_ps)
        with np.errstate(divide='ignore', invalid='ignore'):
            y = np.nan_to_num(kl[1] / kl[0], nan=0.0, posinf=0.0, neginf=0.0) * (kl[0] >= 2)
        Y[r], KL[r] = y, np.stack(kl)
        auc.append(float(roc_auc_score(x, y)) if 0 < x.sum() < len(x) else float('nan'))
        n_psevdo.append(nps)
    return dict(y=Y, kl=KL, x=x, klon=klon, pred=resn[:, 0], po=resn[:, 1], auc=np.array(auc), K=K, n_bb=n_bb,
                n_psevdo=np.array(n_psevdo))


def povprecje_rangov(Y):
    """Ocena zagona čez ponovitve: povprečje rangov y (AUC je odvisen le od vrstnega reda; povprečje surovih y
    bi določale redke zelo velike vrednosti razmerja BA/BB)."""
    return np.mean([rankdata(v) for v in np.atleast_2d(Y)], 0)


def zapis_log(pot, razl, p, s, R, prag, cas, extra):
    x, y = R['x'].astype(int), R['y'][0].astype(float)
    rec = {'variant': razl, 'heldout_patient': int(p), 'seed': int(s), 'timestamp': cas,
           'roc_auc': round(float(R['auc'][0]), 4), 'n_cells_eval': int(len(x)), 'n_expanded_true': int(x.sum()),
           'expanded_frac': round(float(x.mean()), 4), 'both_classes': bool(0 < x.sum() < len(x)),
           'thresholds': {}, 'baseline_results': None, 'thresh_fitted': float(prag), 'config': None,
           'extra': extra, 'x_true': x.tolist(), 'y_score': [float(v) for v in y]}
    with open(pot, 'w', encoding='utf-8') as f:
        json.dump(rec, f, ensure_ascii=False, indent=1)


def beri_loge(mapa):
    auc = {}
    for f in sorted(glob.glob(os.path.join(mapa or '', '*.json'))):
        try:
            d = json.load(open(f))
            k = (d['variant'], int(d['heldout_patient']), int(d['seed']))
            auc.setdefault(k, []).append((str(d.get('timestamp', '')), float(d['roc_auc'])))
        except Exception:
            pass
    return {k: [a for _, a in sorted(v)] for k, v in auc.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', required=True, help='data_labels.pkl in df_all_tcrs.pkl (za zagone brez preds.npz '
                                                     'še data_rna_pca.pkl in tcr_ae/step_50100/data_tcr.pkl)')
    ap.add_argument('--zagoni', nargs='+', required=True, help='korenske mape s P{p}/seed{s}/{različica}/')
    ap.add_argument('--razlicice', nargs='+', default=RAZLICICE)
    ap.add_argument('--bolniki', type=int, nargs='+', default=[23, 24])
    ap.add_argument('--semena', type=int, nargs='+', default=[0, 1, 2])
    ap.add_argument('--ponovitve', type=int, default=PONOVITVE)
    ap.add_argument('--n-tock', type=int, default=N_TOCK)
    ap.add_argument('--logi', default=None, help='izvirni zapisi zagonov (results/logs/logs) za primerjavo AUC')
    ap.add_argument('--izhod', required=True)
    ap.add_argument('--naprava', default='cuda:0')
    ap.add_argument('--preskoci-obstojece', action='store_true', help='preskoči zagone, ki že imajo ocene/*.npz')
    a = ap.parse_args()
    naprava = torch.device(a.naprava if torch.cuda.is_available() or a.naprava == 'cpu' else 'cpu')
    torch.set_num_threads(max(1, os.cpu_count() or 1))
    for m in ('ocene', 'logi'):
        os.makedirs(os.path.join(a.izhod, m), exist_ok=True)
    f_dnevnik = os.path.join(a.izhod, 'dnevnik.txt')
    log(f'Izhod {a.izhod}, naprava {naprava}, ponovitev {a.ponovitve}, torch {torch.__version__}')

    lab, col, stevila = nalozi_oznake(a.podatki)
    auc_logi = beri_loge(a.logi)
    P = None
    vrstice = []
    f_povzetek = os.path.join(a.izhod, 'povzetek.csv')
    if os.path.exists(f_povzetek):
        vrstice = pd.read_csv(f_povzetek).to_dict('records')
    for p in a.bolniki:
        ho = lab[:, col['bolnik']] == p
        oznake_ho = np.stack([lab[ho, col['tkivo']], lab[ho, col['faza']], lab[ho, col['klon']]], 1)
        for razl in a.razlicice:
            for s in a.semena:
                pot = next((os.path.join(z, f'P{p}', f'seed{s}', razl) for z in a.zagoni
                            if os.path.exists(os.path.join(z, f'P{p}', f'seed{s}', razl, 'model.pth'))), None)
                if pot is None:
                    continue
                if os.path.exists(os.path.join(pot, 'vmesno.pt')):
                    log(f'{razl} P{p} s{s}: učenje še teče ali je bilo prekinjeno (vmesno.pt), preskočim')
                    continue
                f_npz = os.path.join(a.izhod, 'ocene', f'{razl}_P{p}_s{s}.npz')
                if a.preskoci_obstojece and os.path.exists(f_npz):
                    log(f'{razl} P{p} s{s}: že ocenjen, preskočim')
                    continue
                t0 = time.time()
                G = nalozi_model(os.path.join(pot, 'model.pth'))
                f_preds = os.path.join(pot, 'preds.npz')
                info = {'razlicica': razl, 'bolnik': p, 'seme': s, 'veje': '+'.join(G.veje), 'pot': pot,
                        'md5_model': md5(os.path.join(pot, 'model.pth'))}
                if os.path.exists(f_preds):
                    with np.load(f_preds) as npz:
                        Z = {b: npz[f'recon_{b}_z'] for b in G.veje}
                        prag = float(npz['thresh_fitted'])
                    info.update(md5_preds=md5(f_preds), vir_z='preds.npz')
                else:
                    if P is None:
                        P = nr.nalozi_podatke(a.podatki)
                    Z, prag = z_iz_enkoderjev(G, P, p, s)
                    info.update(md5_preds='', vir_z='enkoderji (ni preds.npz)')
                R = oceni(G, Z, prag, oznake_ho, stevila, p, a.ponovitve, naprava, a.n_tock)
                cas = time.strftime('%Y%m%d-%H%M%S')
                np.savez_compressed(f_npz, y=R['y'], kl=R['kl'], x=R['x'], klon=R['klon'], pred=R['pred'],
                                    po=R['po'], auc=R['auc'], prag=prag, K=R['K'], n_psevdo=R['n_psevdo'])
                extra = {'ponovitve': a.ponovitve, 'auc_ponovitve': [round(float(v), 4) for v in R['auc']],
                         'auc_povprecje_rangov': round(float(roc_auc_score(R['x'], povprecje_rangov(R['y']))), 4),
                         'skripta': 'diploma/skripte/ekspanzija_mc.py', 'vir_z': info['vir_z']}
                zapis_log(os.path.join(a.izhod, 'logi', f'{razl}_P{p}_seed{s}_{cas}.json'), razl, p, s, R, prag,
                          cas, extra)
                y0 = R['y'][0]
                log_a = auc_logi.get((razl, p, s), [])
                info.update(n_bb=R['n_bb'], n_poz=int(R['x'].sum()), K=R['K'], prag=prag,
                            auc_povp=float(np.nanmean(R['auc'])), auc_sd=float(np.nanstd(R['auc'], ddof=1)),
                            auc_min=float(np.nanmin(R['auc'])), auc_max=float(np.nanmax(R['auc'])),
                            auc_povprecje_rangov=extra['auc_povprecje_rangov'], delez_y_poz=float((R['y'] > 0).mean()),
                            delez_y_poz_pred1=float((R['y'][:, R['pred'] == 1] > 0).mean()),
                            delez_y_poz_pred2=float((R['y'][:, R['pred'] >= 2] > 0).mean()),
                            psevdoklonov_BB=float(R['n_psevdo'][:, 0].mean()),
                            psevdoklonov_BA=float(R['n_psevdo'][:, 1].mean()),
                            auc_log=log_a[0] if log_a else float('nan'), cas_s=round(time.time() - t0, 1))
                vrstice = [v for v in vrstice if not (v['razlicica'] == razl and v['bolnik'] == p and v['seme'] == s)]
                vrstice.append(info)
                pd.DataFrame(vrstice).to_csv(f_povzetek, index=False)
                log(f'{razl:>12} P{p} s{s}: AUC {info["auc_povp"]:.3f} ± {info["auc_sd"]:.3f} '
                    f'({info["auc_min"]:.3f}–{info["auc_max"]:.3f}), povprečje rangov {info["auc_povprecje_rangov"]:.3f}, '
                    f'log {info["auc_log"]:.3f}, y>0 {info["delez_y_poz"]:.2f} (pred=1 {info["delez_y_poz_pred1"]:.2f}, '
                    f'pred≥2 {info["delez_y_poz_pred2"]:.2f}), K {R["K"]}, prag {prag:.3f}, {info["cas_s"]} s')
                with open(f_dnevnik, 'a') as f:
                    f.write('\n'.join(_DNEVNIK) + '\n')
                _DNEVNIK.clear()
    log('KONEC')
    with open(f_dnevnik, 'a') as f:
        f.write('\n'.join(_DNEVNIK) + '\n')


if __name__ == '__main__':
    main()
