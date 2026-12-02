#!/usr/bin/env python3
"""Ocena napovedi stanja RNA po zdravljenju z obstoječimi modeli TRIM (korak 1 načrta, brez novega učenja).

Vprašanje: ali tretja veja (fluksi scFEA, različica rna_flux_tcr) izboljša napoved stanja RNA po zdravljenju,
ki jo da TRIM sam, v primerjavi z različico rna_tcr. Načrt je v Claude Doc »Načrt: ali tretja veja izboljša
napoved RNA« (2026-12-01).

Kako TRIM napove stanje RNA (prostor PCA-100, isti kot vhod modela):
  kontrafaktno  celice izpuščenega bolnika iz krvi pred zdravljenjem (BB) zakodiramo (povprečje mu in logvar
                vseh vej, recon_*_z iz preds.npz), vzorčimo z (num_samples = int(10000 / n_BB), kot
                our_expansion_prediction) in iste z dekodiramo v vseh štirih pogojih (kri/tumor × pred/po).
                Napovedani premik je povprečje parnih razlik dekodiranih celic.
  prior         z ~ N(0, I) z vložitvijo izpuščenega bolnika, dekodirano v vseh štirih pogojih (kot preds_rna in
                slika 4d–e v članku TRIM). prior_npz je isto iz shranjenega preds.npz (ena celica = en vzorec).

Glavna mera: E = ||Δ̂ − Δ|| / ||Δ|| za premik povprečja krvi pred → po (kontrast kri_po, način kontrafaktno),
Δ = povprečje resničnih celic BA − povprečje resničnih celic BB. E = 1 je napoved »brez spremembe«,
izhodišče »povprečni premik« je povprečni premik učnih bolnikov (vsi razen izpuščenega). Intervali in
primerjave: bootstrap po klonih (iste ponovitve za vse zagone istega bolnika, zato parno).
Merilo (kot H3): tretja veja pomaga, če ima nižji E kot rna_tcr pri vseh semenih pri obeh bolnikih in je
95-% interval razlike povprečij semen pri obeh bolnikih pod 0; obratno škodi; sicer razlika ni dokazana.

Dodatno: kontrasti tumor_po (BB → TA), tumor_zdravljenje (TB → TA) in tumor_pred (BB → TB, pozitivna kontrola
učinka tkiva), raven klonov (bolniki z vsaj MIN_KLONOV kloni z ≥ 1 celico BB in ≥ 2 celicama BA), delež CD8 in
sestava gruč (k-means), energijska razdalja, označevalci (inverzna PCA) ter preverbe: ponovno izračunani z
proti shranjenim, vložitve pogojev, rekonstrukcija (R²) in ponovljen AUC ekspanzije proti zapisom v logih.

Zagon:
  python napoved_rna.py --podatki /content/podatki --zagoni /content/zagoni --logi /content/logi --izhod /content/izhod
Mapa --podatki: data_rna_pca.pkl, data_labels.pkl, df_all_tcrs.pkl, tcr_ae/step_50100/data_tcr.pkl, neobvezno
rna_pca.pkl in gene_names.pkl (za označevalce). Mapa --zagoni ima zgradbo runs na Drive:
P{bolnik}/seed{seme}/{različica}/model.pth in preds.npz. Če preds.npz manjka (P24 rna_tcr seme 2), skripta z
izračuna z enkoderji, vložitve pogojev iz ponovljenega paketa learn_emb (ponovitev preveri na zagonih s
preds.npz), prag psevdoklonov pa umeri kot get_pseudoclones. Za branje data_labels.pkl potrebuje pandas ≥ 2.3.
Obstoječih datotek ne spreminja, vse zapiše v novo mapo <izhod>/<čas>/.
"""
import argparse
import glob
import hashlib
import json
import os
import pickle
import platform
import sys
import time

import numpy as np
import pandas as pd
import scipy
import sklearn
import torch
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from sklearn.metrics import pairwise_distances, roc_auc_score
from sklearn.neighbors import KNeighborsClassifier
from torch import nn

# --- nastavitve -------------------------------------------------------------------------------------------------
N_TOCK = 10000          # kontrafaktno: num_samples = int(N_TOCK / n_BB), kot our_expansion_prediction
N_PRIOR = 10000         # prior: število z ~ N(0, I)
N_BOOT = 2000
SEME = 0
MIN_CELIC = 50          # kvadrant šteje (pri izpuščenem in pri učnih bolnikih), če ima vsaj toliko celic
MIN_BA_KLON = 2         # raven klonov: klon z vsaj 1 celico BB in vsaj MIN_BA_KLON celicami BA
MIN_KLONOV = 20         # raven klonov računamo, če ima bolnik vsaj toliko takih klonov
K_SOSEDOV = 15          # kNN za CD4/CD8
N_GRUC = 20             # k-means za sestavo
N_UCNIH = 20000         # celic krvi učnih bolnikov za kNN in k-means
N_ENERGIJA = 2000       # podvzorec za energijsko razdaljo
KOS = 4096              # velikost paketa pri kodiranju in dekodiranju
N_LEARN_EMB = 5120      # n_learn_emb_sample v notebooks/03_trim*.ipynb
DELTA_CONTRASTIVE = 10.0
TCR_KORAK = 50100
ID_NULL_TCR = -1
REFERENCA = 'rna_tcr'
RAZLICICE = ['rna_tcr', 'rna_flux_tcr']
STOLPCI = {'tkivo': 'Tissue', 'faza': 'Treatment Stage', 'tip': 'SubCellType', 'bolnik': 'Patient',
           'klon': 'CDR3(Beta1)'}
KVADRANTI = ['BB', 'BA', 'TB', 'TA']      # indeks = 2 * tkivo + faza (vrstni red pogojev v our_expansion_prediction)
KONTRASTI = {'kri_po': (0, 1), 'tumor_po': (0, 3), 'tumor_zdravljenje': (2, 3), 'tumor_pred': (0, 2)}
NACINI = ['kontrafaktno', 'prior', 'prior_npz']
GLAVNI = ('kri_po', 'kontrafaktno')
IZHODISCA = ['brez_spremembe', 'povprecni_premik']
MARKERJI = ['HLA-DRA', 'CD38', 'MKI67', 'GZMB', 'GZMK', 'PDCD1', 'TOX', 'CCR7', 'IL7R', 'CX3CR1']

_DNEVNIK = []


def log(*a):
    s = time.strftime('%H:%M:%S') + ' ' + ' '.join(str(x) for x in a)
    print(s, flush=True)
    _DNEVNIK.append(s)


def beri_pkl(pot):
    try:
        return pd.read_pickle(pot)
    except Exception:
        with open(pot, 'rb') as f:
            return pickle.load(f)


def md5(pot, kos=1 << 22):
    h = hashlib.md5()
    with open(pot, 'rb') as f:
        for b in iter(lambda: f.read(kos), b''):
            h.update(b)
    return h.hexdigest()


# --- model (kot Generator v notebooks/03_trim*.ipynb) -----------------------------------------------------------
class MLP(nn.Module):
    """4 linearni sloji z BatchNorm in LeakyReLU; dekoder ima obrnjene širine (nbase/4, nbase/2, nbase)."""

    def __init__(self, dim_in, dim_out, nbase, decoder=False):
        super().__init__()
        sl = [4, 2, 1] if decoder else [1, 2, 4]
        self.layer1 = nn.Linear(dim_in, nbase // sl[0])
        self.layer2 = nn.Linear(nbase // sl[0], nbase // sl[1])
        self.layer3 = nn.Linear(nbase // sl[1], nbase // sl[2])
        self.out = nn.Linear(nbase // sl[2], dim_out)
        self.bn1 = nn.BatchNorm1d(nbase // sl[0])
        self.bn2 = nn.BatchNorm1d(nbase // sl[1])
        self.bn3 = nn.BatchNorm1d(nbase // sl[2])
        self.act = nn.LeakyReLU()

    def forward(self, x):
        h = self.act(self.bn1(self.layer1(x)))
        h = self.act(self.bn2(self.layer2(h)))
        h = self.act(self.bn3(self.layer3(h)))
        return self.out(h)


class TRIM(nn.Module):
    """Generator za poljuben nabor vej; imena in širine vej preberemo iz shranjenih uteži."""

    def __init__(self, veje, dimz, nbase, dse, n_bolnikov):
        super().__init__()
        self.veje, self.dimz = list(veje), dimz
        npog = 3 * dse
        for b, d in veje.items():
            setattr(self, f'encoder_{b}', MLP(d + npog, 2 * dimz, nbase))
            setattr(self, f'decoder_{b}', MLP(dimz + npog, d, nbase, decoder=True))
            setattr(self, f'mlp_patient_embeddings_{b}', MLP(d, dse, nbase))
        self.register_buffer('bloodtumor_embeddings_matrix', torch.zeros(2, dse))
        self.register_buffer('prepost_embeddings_matrix', torch.zeros(2, dse))
        self.register_buffer('patient_embeddings_matrix', torch.zeros(n_bolnikov, dse))

    def pogoji(self, tkivo, faza, bolnik):
        return [self.bloodtumor_embeddings_matrix[tkivo], self.prepost_embeddings_matrix[faza],
                self.patient_embeddings_matrix[bolnik]]

    def zakodiraj(self, b, x, pog):
        return getattr(self, f'encoder_{b}')(torch.cat([x] + pog, -1))

    def dekodiraj(self, b, z, pog):
        return getattr(self, f'decoder_{b}')(torch.cat([z] + pog, -1))


def nalozi_model(pot):
    sd = torch.load(pot, map_location='cpu', weights_only=True)
    veje = sorted({k.split('.')[0][len('encoder_'):] for k in sd if k.startswith('encoder_')},
                  key=lambda b: (b != 'rna', b == 'tcr', b))
    sirine = {b: int(sd[f'decoder_{b}.out.weight'].shape[0]) for b in veje}
    G = TRIM(sirine, int(sd['encoder_rna.out.weight'].shape[0]) // 2, int(sd['encoder_rna.layer1.weight'].shape[0]),
             int(sd['bloodtumor_embeddings_matrix'].shape[1]), int(sd['patient_embeddings_matrix'].shape[0]))
    res = G.load_state_dict(sd, strict=False)
    if res.missing_keys:
        raise RuntimeError(f'manjkajoče uteži: {res.missing_keys[:5]}')
    G.odvecni_kljuci = list(res.unexpected_keys)
    return G.eval()


@torch.no_grad()
def zakodiraj_celice(G, b, X, tkivo, faza, bolnik):
    X = torch.as_tensor(X, dtype=torch.float32)
    tk, fa, bo = (torch.as_tensor(v, dtype=torch.long) for v in (tkivo, faza, bolnik))
    return torch.cat([G.zakodiraj(b, X[i:i + KOS], G.pogoji(tk[i:i + KOS], fa[i:i + KOS], bo[i:i + KOS]))
                      for i in range(0, len(X), KOS)]).numpy()


@torch.no_grad()
def dekodiraj_v_pogoju(G, b, Z, kvadrant, bolnik):
    """Dekodira vse vrstice Z v enem pogoju (kvadrant = 2 * tkivo + faza) z vložitvijo bolnika."""
    kvadrant, bolnik = int(kvadrant), int(bolnik)
    e = [G.bloodtumor_embeddings_matrix[kvadrant // 2], G.prepost_embeddings_matrix[kvadrant % 2],
         G.patient_embeddings_matrix[bolnik]]
    return torch.cat([G.dekodiraj(b, Z[i:i + KOS], [v.expand(len(Z[i:i + KOS]), -1) for v in e])
                      for i in range(0, len(Z), KOS)])


@torch.no_grad()
def vlozitve(G, paketi, oznake, col):
    """Vložitve pogojev v načinu eval iz paketa learn_emb (kot get_model_predictions v notebooks/03_trim*)."""
    emb = torch.stack([getattr(G, f'mlp_patient_embeddings_{b}')(torch.as_tensor(paketi[b], dtype=torch.float32))
                       for b in G.veje]).mean(0)
    tk, fa, bo = (oznake[:, col[k]].astype(np.int64) for k in ('tkivo', 'faza', 'bolnik'))
    bb = (tk == 0) & (fa == 0)

    def povp(vr, lab, n):
        out = torch.zeros(n, vr.shape[1])
        for i in range(n):
            m = torch.from_numpy(lab == i)
            if m.any():
                out[i] = vr[m].mean(0)
        return out

    return {'bloodtumor_embeddings_matrix': povp(emb, tk, 2), 'prepost_embeddings_matrix': povp(emb, fa, 2),
            'patient_embeddings_matrix': povp(emb[torch.from_numpy(bb)], bo[bb], G.patient_embeddings_matrix.shape[0])}


def kljuc_paketa(b, datoteke):
    for k in (f'learn_emb_batch_x_{b}', f'learn_emb_batch_{b}'):
        if k in datoteke:
            return k
    return None


def ponovi_learn_emb(P, bolnik, seme):
    """Indeksi paketa learn_emb: np.random.seed(seed), Loader(..., shuffle=True), prvih 5120 učnih celic."""
    ucna = (P['bolnik'] != bolnik) | (P['kvadrant'] == 0)
    np.random.seed(seme)
    r = list(range(int(ucna.sum())))
    np.random.shuffle(r)
    return np.flatnonzero(ucna)[np.asarray(r[:N_LEARN_EMB])]


# --- podatki ----------------------------------------------------------------------------------------------------
def nalozi_podatke(mapa):
    oz = beri_pkl(os.path.join(mapa, 'data_labels.pkl'))
    col = {k: oz.columns.get_loc(c) for k, c in STOLPCI.items()}
    lab = oz.values.astype(np.int64)
    rna = np.asarray(beri_pkl(os.path.join(mapa, 'data_rna_pca.pkl')), dtype=np.float32)
    tcr = np.asarray(beri_pkl(os.path.join(mapa, 'tcr_ae', f'step_{TCR_KORAK}', 'data_tcr.pkl')), dtype=np.float32)
    assert rna.shape[0] == tcr.shape[0] == lab.shape[0], (rna.shape, tcr.shape, lab.shape)
    maska = lab[:, col['klon']] != ID_NULL_TCR
    P = {'rna': rna[maska], 'tcr': tcr[maska], 'oznake': lab[maska], 'col': col}
    for k in STOLPCI:
        P[k] = lab[maska, col[k]]
    P['kvadrant'] = 2 * P['tkivo'] + P['faza']
    P['stevila'] = beri_pkl(os.path.join(mapa, 'df_all_tcrs.pkl')).fillna(0).values[:, :4].astype(float)
    P['komponente'] = P['geni'] = None
    try:
        pca = beri_pkl(os.path.join(mapa, 'rna_pca.pkl'))
        komp = np.asarray(pca.components_, dtype=np.float64)
        if getattr(pca, 'whiten', False):
            komp = komp * np.sqrt(pca.explained_variance_)[:, None]
        geni = np.array([str(g) for g in beri_pkl(os.path.join(mapa, 'gene_names.pkl'))])
        if komp.shape == (rna.shape[1], len(geni)):
            P['komponente'], P['geni'] = komp, geni
        else:
            log('Označevalci preskočeni: oblika komponent', komp.shape, 'genov', len(geni))
    except Exception as e:   # neobvezno
        log('Označevalci preskočeni:', repr(e))
    log(f'Podatki: {len(P["rna"])} celic, RNA {rna.shape[1]}, TCR {tcr.shape[1]}, bolnikov {P["bolnik"].max() + 1}')
    return P


def beri_loge(mapa):
    auc = {}
    for f in sorted(glob.glob(os.path.join(mapa or '', '*.json'))):
        try:
            d = json.load(open(f))
            auc.setdefault((d['variant'], int(d['heldout_patient']), int(d['seed'])), []).append(float(d['roc_auc']))
        except Exception:
            pass
    return auc


# --- priprava izpuščenega bolnika (skupna vsem zagonom) ---------------------------------------------------------
def pripravi_bolnika(P, p, n_boot):
    ho = np.flatnonzero(P['bolnik'] == p)            # vrstni red kot v preds.npz (mask_leave_out)
    kv = P['kvadrant'][ho]
    X = P['rna'][ho].astype(np.float64)
    kloni, inv = np.unique(P['klon'][ho], return_inverse=True)
    inv = inv.ravel()
    C, d = len(kloni), X.shape[1]
    S, n = np.zeros((4, C, d)), np.zeros((4, C))
    for q in range(4):
        m = kv == q
        np.add.at(S[q], inv[m], X[m])
        n[q] = np.bincount(inv[m], minlength=C)
    rng = np.random.default_rng([SEME, p])
    M = np.stack([np.bincount(rng.integers(0, C, C), minlength=C) for _ in range(n_boot)]).astype(np.float64)
    sred = S.sum(1) / np.maximum(n.sum(1), 1)[:, None]
    with np.errstate(invalid='ignore', divide='ignore'):
        sred_b = np.einsum('bc,qcd->qbd', M, S) / np.einsum('bc,qc->qb', M, n)[..., None]
    nk = n.sum(1)
    B = {'p': p, 'ho': ho, 'kv': kv, 'inv': inv, 'C': C, 'n': n, 'M': M, 'n_kvadrant': nk.astype(int).tolist()}

    # kontrasti, resnični premiki in izhodišče »povprečni premik« (učni bolniki z obema kvadrantoma)
    B['kontrasti'], B['delta'], B['delta_b'], B['delta_ucni'], B['ucni_bolniki'] = {}, {}, {}, {}, {}
    drugi = [j for j in np.unique(P['bolnik']) if j != p]
    for ime, (s, t) in KONTRASTI.items():
        if nk[s] < MIN_CELIC or nk[t] < MIN_CELIC:
            continue
        uc = [j for j in drugi if ((P['bolnik'] == j) & (P['kvadrant'] == s)).sum() >= MIN_CELIC
              and ((P['bolnik'] == j) & (P['kvadrant'] == t)).sum() >= MIN_CELIC]
        if not uc:
            continue
        B['kontrasti'][ime] = (s, t)
        B['delta'][ime] = sred[t] - sred[s]
        B['delta_b'][ime] = sred_b[t] - sred_b[s]
        B['delta_ucni'][ime] = np.mean([P['rna'][(P['bolnik'] == j) & (P['kvadrant'] == t)].mean(0)
                                        - P['rna'][(P['bolnik'] == j) & (P['kvadrant'] == s)].mean(0)
                                        for j in uc], 0).astype(np.float64)
        B['ucni_bolniki'][ime] = [int(j) for j in uc]

    # raven klonov (kri pred → kri po)
    elig = (n[0] >= 1) & (n[1] >= MIN_BA_KLON)
    B['kloni'] = None
    if elig.sum() >= MIN_KLONOV and 'kri_po' in B['kontrasti']:
        e = np.flatnonzero(elig)
        B['kloni'] = {'idx': e, 'delta': S[1][e] / n[1][e][:, None] - S[0][e] / n[0][e][:, None],
                      'R': np.random.default_rng([SEME, p, 1]).integers(0, len(e), (n_boot, len(e)))}

    # sestava in porazdelitve (kri): kNN CD4/CD8 in k-means na krvi učnih bolnikov
    B['sestava'] = None
    if 'kri_po' in B['kontrasti']:
        idx = np.flatnonzero((P['bolnik'] != p) & (P['tkivo'] == 0))
        idx = np.random.default_rng([SEME, p, 2]).choice(idx, min(N_UCNIH, len(idx)), replace=False)
        knn = KNeighborsClassifier(n_neighbors=K_SOSEDOV).fit(P['rna'][idx], P['tip'][idx] == 1)
        km = KMeans(n_clusters=N_GRUC, n_init=4, random_state=SEME).fit(P['rna'][idx])
        XBB, XBA = P['rna'][ho[kv == 0]], P['rna'][ho[kv == 1]]
        tip = P['tip'][ho]
        premik = (XBB + B['delta_ucni']['kri_po']).astype(np.float32)
        B['sestava'] = {'knn': knn, 'km': km, 'XBB': XBB, 'XBA': XBA,
                        'cd8_resnica': float((tip[kv == 1] == 1).mean() - (tip[kv == 0] == 1).mean()),
                        'gruce_resnica': delezi(km.predict(XBA)) - delezi(km.predict(XBB)),
                        'cd8_bb': float(knn.predict_proba(XBB)[:, 1].mean()),
                        'gruce_bb': delezi(km.predict(XBB))}
        sest = B['sestava']
        sest['izhodisca'] = {
            'brez_spremembe': {'cd8_napoved': 0.0, 'gruce_tvd': 0.5 * np.abs(sest['gruce_resnica']).sum(),
                               'energija_BA': energija(XBB, XBA), 'energija_BB': 0.0},
            'povprecni_premik': {'cd8_napoved': float(knn.predict_proba(premik)[:, 1].mean()) - sest['cd8_bb'],
                                 'gruce_tvd': 0.5 * np.abs(delezi(km.predict(premik)) - sest['gruce_bb']
                                                           - sest['gruce_resnica']).sum(),
                                 'energija_BA': energija(premik, XBA), 'energija_BB': 0.0}}

    # skupni naključni vzorci (enaki za vse zagone bolnika: parne primerjave z istimi števili)
    B['_eps'], B['_prior'] = {}, {}
    return B


def eps_bolnika(B, K, n_bb, D):
    k = (K, n_bb, D)
    if k not in B['_eps']:
        B['_eps'] = {k: torch.randn(K, n_bb, D, generator=torch.Generator().manual_seed(1000 + int(B['p'])))}
    return B['_eps'][k]


def prior_bolnika(B, n, D):
    k = (n, D)
    if k not in B['_prior']:
        B['_prior'] = {k: torch.randn(n, D, generator=torch.Generator().manual_seed(2000 + int(B['p'])))}
    return B['_prior'][k]


def delezi(oznake):
    return np.bincount(oznake, minlength=N_GRUC) / max(len(oznake), 1)


def energija(A, Bm):
    rng = np.random.default_rng(SEME)
    A = A[rng.choice(len(A), N_ENERGIJA, replace=False)] if len(A) > N_ENERGIJA else A
    Bm = Bm[rng.choice(len(Bm), N_ENERGIJA, replace=False)] if len(Bm) > N_ENERGIJA else Bm
    return float(2 * cdist(A, Bm).mean() - cdist(A, A).mean() - cdist(Bm, Bm).mean())


def psevdo_klonalnost(T, prag, rng):
    """Velikost psevdoklona vsake vrstice (požrešno združevanje po L1 kot v our_expansion_prediction)."""
    D = pairwise_distances(T, T, metric='l1')
    pt = np.full(len(T), -10)
    cid = 0
    while (pt == -10).any():
        i = rng.choice(np.flatnonzero(pt == -10))
        pt[(D[i] < prag) & (pt == -10)] = cid
        cid += 1
    _, inv, cnt = np.unique(pt, return_inverse=True, return_counts=True)
    return cnt[inv.ravel()]


@torch.no_grad()
def umeri_prag(G, P, B, rng):
    """get_pseudoclones iz notebooks/03_trim*: prag, pri katerem je psevdoklonov BB toliko kot resničnih klonov."""
    ho, kv, p = B['ho'], B['kv'], B['p']
    z = torch.randn(len(ho), G.dimz, generator=torch.Generator().manual_seed(3000 + int(p)))
    tk = torch.as_tensor(P['tkivo'][ho]); fa = torch.as_tensor(P['faza'][ho]); bo = torch.as_tensor(P['bolnik'][ho])
    T = torch.cat([G.dekodiraj('tcr', z[i:i + KOS], G.pogoji(tk[i:i + KOS], fa[i:i + KOS], bo[i:i + KOS]))
                   for i in range(0, len(z), KOS)]).numpy()
    D = pairwise_distances(T, T, metric='l1')
    ucna, tkivo = kv == 0, P['tkivo'][ho]
    n_pravih = len(np.unique(P['klon'][ho][ucna]))
    prag, dobro, poskusi = DELTA_CONTRASTIVE, False, 0
    while not dobro:
        pt = np.full(len(T), -10)
        cid = 0
        while (pt == -10).any():
            i = rng.choice(np.flatnonzero(pt == -10))
            pt[(D[i] < prag) & (pt == -10) & (tkivo == tkivo[i])] = cid
            cid += 1
        n_psevdo = len(np.unique(pt[ucna]))
        if 0.975 * n_pravih <= n_psevdo <= 1.025 * n_pravih:
            dobro = True
        else:
            prag *= .95 if n_psevdo < n_pravih else 1.05
        poskusi += 1
        if poskusi >= 50:
            break
    return float(prag)


# --- ocena enega zagona -----------------------------------------------------------------------------------------
@torch.no_grad()
def oceni_zagon(pot, P, B, seme, nast, ponovitev_ok, auc_log):
    t0 = time.time()
    G = nalozi_model(os.path.join(pot, 'model.pth'))
    ho, kv, p = B['ho'], B['kv'], B['p']
    pr = {'veje': '+'.join(G.veje), 'md5_model': md5(os.path.join(pot, 'model.pth')),
          'odvecni_kljuci': len(G.odvecni_kljuci)}
    f_npz = os.path.join(pot, 'preds.npz')
    npz = np.load(f_npz) if os.path.exists(f_npz) else None
    pr['preds_npz'] = npz is not None
    if npz is not None:
        pr['md5_preds'] = md5(f_npz)

    # vložitve pogojev: preverba (s shranjenim paketom) ali ponovni izračun (brez preds.npz)
    trenutne = {k: getattr(G, k).clone() for k in
                ('bloodtumor_embeddings_matrix', 'prepost_embeddings_matrix', 'patient_embeddings_matrix')}
    paketi, oznake = None, None
    if npz is not None and all(kljuc_paketa(b, npz.files) for b in G.veje):
        paketi = {b: npz[kljuc_paketa(b, npz.files)] for b in G.veje}
        oznake = npz['learn_emb_batch_labels'].astype(np.int64)
        pr['vlozitve_vir'] = 'model.pth'
    elif npz is None and ponovitev_ok and set(G.veje) <= {'rna', 'tcr'}:
        idx = ponovi_learn_emb(P, p, seme)
        paketi, oznake = {b: P[b][idx] for b in G.veje}, P['oznake'][idx]
        pr['vlozitve_vir'] = 'ponovljen learn_emb'
    else:
        pr['vlozitve_vir'] = 'model.pth (neprevereno)'
    if paketi is not None:
        nove = vlozitve(G, paketi, oznake, P['col'])
        pr['vlozitve_razlika'] = max(float((nove[k] - trenutne[k]).abs().max()) for k in nove)
        if npz is None:
            for k, v in nove.items():
                getattr(G, k).copy_(v)

    # z celic izpuščenega bolnika: shranjeni (preds.npz) ali izračunani z enkoderji; preverba za RNA in TCR
    Z = {b: npz[f'recon_{b}_z'] for b in G.veje if npz is not None and f'recon_{b}_z' in npz.files}
    for b in ('rna', 'tcr'):
        if b in G.veje:
            z = zakodiraj_celice(G, b, P[b][ho], P['tkivo'][ho], P['faza'][ho], P['bolnik'][ho])
            if b in Z:
                pr[f'z_{b}_razlika'] = float(np.abs(z - Z[b]).max() / (np.abs(Z[b]).max() + 1e-12))
            else:
                Z[b] = z
    manjka = [b for b in G.veje if b not in Z]
    if manjka:
        raise RuntimeError(f'ni z za veje {manjka} (manjka preds.npz)')
    D = G.dimz
    zs = np.stack([Z[b] for b in G.veje]).astype(np.float32)
    mu_vse, lv_vse = torch.from_numpy(zs[..., :D].mean(0)), torch.from_numpy(zs[..., D:].mean(0))

    # rekonstrukcija: mu celic BB in BA dekodiran v lastnem pogoju
    for q in (0, 1):
        X = P['rna'][ho[kv == q]].astype(np.float64)
        if len(X):
            Xh = dekodiraj_v_pogoju(G, 'rna', mu_vse[torch.from_numpy(kv == q)], q, p).numpy()
            pr[f'r2_{KVADRANTI[q]}'] = float(1 - ((X - Xh) ** 2).sum() / ((X - X.mean(0)) ** 2).sum())

    # kontrafaktno: iste z celic BB dekodirane v vseh štirih pogojih (vrstni red vzorcev kot v izvirniku)
    bb = torch.from_numpy(kv == 0)
    mu, std = mu_vse[bb], lv_vse[bb].mul(0.5).exp()
    n_bb = mu.shape[0]
    K = max(1, nast['n_tock'] // n_bb)
    Zs = (mu[None] + eps_bolnika(B, K, n_bb, D) * std[None]).reshape(K * n_bb, D)
    V = torch.stack([dekodiraj_v_pogoju(G, 'rna', Zs, q, p) for q in range(4)]).numpy()   # (4, K·n_BB, d)
    pov = V.reshape(4, K, n_bb, -1).mean(1)
    pr.update(K=K, n_BB=n_bb)

    # prior: z ~ N(0, I) z vložitvijo bolnika; prior_npz iz shranjenih preds_rna
    Zp = prior_bolnika(B, nast['n_prior'], D)
    prior = np.stack([dekodiraj_v_pogoju(G, 'rna', Zp, q, p).mean(0).numpy() for q in range(4)]).astype(np.float64)
    prior_npz = None
    if npz is not None and 'preds_rna' in npz.files:
        pr_rna = npz['preds_rna']
        prior_npz = np.stack([pr_rna[kv == q].mean(0) if (kv == q).any() else np.full(pr_rna.shape[1], np.nan)
                              for q in range(4)]).astype(np.float64)

    # ponovljena napoved ekspanzije (our_expansion_prediction) za preverbo proti logom
    if not nast['brez_ekspanzije']:
        rng = np.random.default_rng([SEME, p, seme])
        if npz is not None and 'thresh_fitted' in npz.files:
            prag = float(npz['thresh_fitted'])
        else:
            prag = umeri_prag(G, P, B, rng)
        T = [dekodiraj_v_pogoju(G, 'tcr', Zs, q, p).numpy() for q in (0, 1)]
        kl = [psevdo_klonalnost(T[i], prag / 2, rng).reshape(K, n_bb).mean(0) for i in range(2)]
        resn = P['stevila'][P['klon'][ho][kv == 0]]
        x = resn[:, 0] < resn[:, 1]
        with np.errstate(divide='ignore', invalid='ignore'):
            y = np.nan_to_num(kl[1] / kl[0], nan=0.0, posinf=0.0, neginf=0.0) * (kl[0] >= 2)
        pr['prag'] = prag
        pr['auc_ekspanzija'] = float(roc_auc_score(x, y)) if 0 < x.sum() < len(x) else float('nan')
        pr['auc_log'] = float(np.mean(auc_log)) if auc_log else float('nan')
    if npz is not None:
        npz.close()
    pr['cas_s'] = round(time.time() - t0, 1)
    return {'pov': pov.astype(np.float64), 'V': V, 'prior': prior, 'prior_npz': prior_npz, 'preverbe': pr}


# --- mere --------------------------------------------------------------------------------------------------------
def mera(dh, delta):
    nd = np.linalg.norm(delta)
    nh = np.linalg.norm(dh)
    return (float(np.linalg.norm(dh - delta) / nd), float(dh @ delta / (nh * nd)) if nh > 0 else float('nan'),
            float(nh / nd))


def mera_boot(dh_b, delta_b):
    return np.linalg.norm(dh_b - delta_b, axis=-1) / np.linalg.norm(delta_b, axis=-1)


def interval(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return (float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))) if len(x) else (np.nan, np.nan)


def napovedi_zagona(R, B):
    """Napovedani premiki (točka in bootstrap) za vse kontraste in načine enega zagona."""
    bb = B['kv'] == 0
    inv_bb, M, n0 = B['inv'][bb], B['M'], B['n'][0]
    out = {}
    for ime, (s, t) in B['kontrasti'].items():
        dif = R['pov'][t] - R['pov'][s]
        Pc = np.zeros((B['C'], dif.shape[1]))
        np.add.at(Pc, inv_bb, dif)
        with np.errstate(invalid='ignore', divide='ignore'):
            out[(ime, 'kontrafaktno')] = (dif.mean(0), (M @ Pc) / (M @ n0)[:, None], Pc)
        out[(ime, 'prior')] = (R['prior'][t] - R['prior'][s], None, None)
        if R['prior_npz'] is not None and np.isfinite(R['prior_npz'][[s, t]]).all():
            out[(ime, 'prior_npz')] = (R['prior_npz'][t] - R['prior_npz'][s], None, None)
    return out


def mere_klonov(Pc, B, delta_izh=None):
    """E na ravni klonov in specifičnost (kosinus odklonov klonov od povprečja) z bootstrapom po klonih."""
    k = B['kloni']
    e, Dc = k['idx'], k['delta']
    Dh = Pc[e] / B['n'][0][e][:, None] if delta_izh is None else np.broadcast_to(delta_izh, Dc.shape)

    def izracun(ix):
        a, b = Dh[ix], Dc[ix]
        E = np.sqrt(((a - b) ** 2).sum() / (b ** 2).sum())
        if delta_izh is not None:      # izhodišče napove vsem klonom isti premik: specifičnost ni definirana
            return E, np.nan
        ac, bc = a - a.mean(0), b - b.mean(0)
        den = np.sqrt((ac ** 2).sum() * (bc ** 2).sum())
        return E, (ac * bc).sum() / den if den > 0 else np.nan

    tocka = izracun(np.arange(len(e)))
    boot = np.array([izracun(ix) for ix in k['R']])
    return tocka, boot


def sestava_zagona(V, B):
    s = B['sestava']
    cd8 = float(s['knn'].predict_proba(V[1])[:, 1].mean() - s['knn'].predict_proba(V[0])[:, 1].mean())
    gr = delezi(s['km'].predict(V[1])) - delezi(s['km'].predict(V[0]))
    return {'cd8_napoved': cd8, 'gruce_tvd': float(0.5 * np.abs(gr - s['gruce_resnica']).sum()),
            'energija_BA': energija(V[1], s['XBA']), 'energija_BB': energija(V[0], s['XBB'])}


def sodba(razlike_semen, sp, zg):
    if razlike_semen and all(r < 0 for r in razlike_semen) and zg < 0:
        return 'boljse'
    if razlike_semen and all(r > 0 for r in razlike_semen) and sp > 0:
        return 'slabse'
    return 'ni_razlike'


# --- glavni program ---------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', required=True)
    ap.add_argument('--zagoni', required=True)
    ap.add_argument('--logi', default=None)
    ap.add_argument('--izhod', required=True)
    ap.add_argument('--bolniki', type=int, nargs='+', default=[23, 24])
    ap.add_argument('--semena', type=int, nargs='+', default=[0, 1, 2])
    ap.add_argument('--razlicice', nargs='+', default=RAZLICICE)
    ap.add_argument('--n-boot', type=int, default=N_BOOT)
    ap.add_argument('--n-tock', type=int, default=N_TOCK)
    ap.add_argument('--n-prior', type=int, default=N_PRIOR)
    ap.add_argument('--brez-ekspanzije', action='store_true', help='preskoči ponovljen AUC ekspanzije')
    a = ap.parse_args()
    nast = {'n_tock': a.n_tock, 'n_prior': a.n_prior, 'brez_ekspanzije': a.brez_ekspanzije}
    izhod = os.path.join(a.izhod, time.strftime('%Y%m%d-%H%M%S'))
    os.makedirs(os.path.join(izhod, 'napovedi'))
    torch.set_num_threads(max(1, os.cpu_count() or 1))
    log('Izhod:', izhod)

    P = nalozi_podatke(a.podatki)
    auc_logi = beri_loge(a.logi)
    zagoni = [(p, v, s, os.path.join(a.zagoni, f'P{p}', f'seed{s}', v))
              for p in a.bolniki for v in a.razlicice for s in a.semena]
    zagoni = [z for z in zagoni if os.path.exists(os.path.join(z[3], 'model.pth'))]
    log('Zagonov z model.pth:', len(zagoni))

    # ali znamo ponoviti paket learn_emb (preverba na zagonih s shranjenim paketom)
    ponovitve = []
    for p, v, s, pot in zagoni:
        f = os.path.join(pot, 'preds.npz')
        if os.path.exists(f):
            with np.load(f) as npz:
                if 'learn_emb_batch_x_rna' in npz.files:
                    idx = ponovi_learn_emb(P, p, s)
                    ok = bool(np.allclose(npz['learn_emb_batch_x_rna'], P['rna'][idx], atol=1e-4)
                              and np.array_equal(npz['learn_emb_batch_labels'].astype(np.int64), P['oznake'][idx]))
                    ponovitve.append({'bolnik': p, 'razlicica': v, 'seme': s, 'ujema': ok})
    ponovitev_ok = bool(ponovitve) and all(r['ujema'] for r in ponovitve)
    log(f'Ponovitev paketa learn_emb: {sum(r["ujema"] for r in ponovitve)}/{len(ponovitve)} ujemanj')

    vrst_rez, vrst_klon, vrst_ses, vrst_mark, vrst_prev = [], [], [], [], []
    tocke, boot, tocke_k, boot_k = {}, {}, {}, {}
    povzetek = {'bolniki': {}}
    for p in a.bolniki:
        zp = [z for z in zagoni if z[0] == p]
        if not zp:
            continue
        log(f'--- bolnik {p} ---')
        B = pripravi_bolnika(P, p, a.n_boot)
        log('kvadranti (BB, BA, TB, TA):', B['n_kvadrant'], '| klonov:', B['C'], '| kontrasti:', list(B['kontrasti']),
            '| klonov za raven klonov:', 0 if B['kloni'] is None else len(B['kloni']['idx']))
        povzetek['bolniki'][p] = {
            'n_kvadrant': B['n_kvadrant'], 'n_klonov': B['C'],
            'n_klonov_raven': 0 if B['kloni'] is None else int(len(B['kloni']['idx'])),
            'norma_delta': {k: float(np.linalg.norm(v)) for k, v in B['delta'].items()},
            'ucni_bolniki': B['ucni_bolniki']}

        # izhodišči
        for ime in B['kontrasti']:
            dl, dlb = B['delta'][ime], B['delta_b'][ime]
            for izh, dh in (('brez_spremembe', np.zeros_like(dl)), ('povprecni_premik', B['delta_ucni'][ime])):
                E, c, r = mera(dh, dl) if izh != 'brez_spremembe' else (1.0, np.nan, 0.0)
                Eb = mera_boot(dh[None], dlb)
                tocke[(p, izh, -1, 'izhodisce', ime)], boot[(p, izh, -1, 'izhodisce', ime)] = E, Eb
                vrst_rez.append(dict(bolnik=p, razlicica=izh, seme=-1, nacin='izhodisce', kontrast=ime, E=E,
                                     E_sp=interval(Eb)[0], E_zg=interval(Eb)[1], cos=c, razmerje_norm=r,
                                     norma_delta=float(np.linalg.norm(dl))))
        if B['kloni'] is not None:
            for izh, dh in (('povprecni_premik', B['delta_ucni']['kri_po']), ('premik_bolnika', B['delta']['kri_po'])):
                (E, sp), bt = mere_klonov(None, B, dh)
                tocke_k[(p, izh, -1)], boot_k[(p, izh, -1)] = (E, sp), bt
                vrst_klon.append(dict(bolnik=p, razlicica=izh, seme=-1, E_klon=E, E_sp=interval(bt[:, 0])[0],
                                      E_zg=interval(bt[:, 0])[1], specificnost=sp, n_klonov=len(B['kloni']['idx'])))
        if B['sestava'] is not None:
            for izh, d in B['sestava']['izhodisca'].items():
                vrst_ses.append(dict(bolnik=p, razlicica=izh, seme=-1, cd8_resnica=B['sestava']['cd8_resnica'],
                                     cd8_napaka=abs(d['cd8_napoved'] - B['sestava']['cd8_resnica']), **d))
        if P['komponente'] is not None:
            gi = [(g, int(np.flatnonzero(P['geni'] == g)[0])) for g in MARKERJI if (P['geni'] == g).any()]
            for ime in ('kri_po', 'tumor_po'):
                if ime in B['kontrasti']:
                    for g, j in gi:
                        vrst_mark.append(dict(bolnik=p, razlicica='povprecni_premik', seme=-1, kontrast=ime, gen=g,
                                              napoved=float(B['delta_ucni'][ime] @ P['komponente'][:, j]),
                                              resnica=float(B['delta'][ime] @ P['komponente'][:, j])))

        # zagoni (najprej tisti s preds.npz)
        for _, v, s, pot in sorted(zp, key=lambda z: not os.path.exists(os.path.join(z[3], 'preds.npz'))):
            try:
                R = oceni_zagon(pot, P, B, s, nast, ponovitev_ok, auc_logi.get((v, p, s)))
            except Exception as e:
                log(f'P{p} {v} seme {s}: NAPAKA {e!r}')
                vrst_prev.append(dict(bolnik=p, razlicica=v, seme=s, napaka=repr(e)))
                continue
            pr = R['preverbe']
            log(f'P{p} {v} seme {s}: {pr["cas_s"]} s, veje {pr["veje"]}, vložitve {pr["vlozitve_vir"]}'
                f' (razlika {pr.get("vlozitve_razlika", float("nan")):.2e}), z_rna {pr.get("z_rna_razlika", float("nan")):.2e},'
                f' R² BB {pr.get("r2_BB", float("nan")):.3f}, AUC {pr.get("auc_ekspanzija", float("nan")):.3f}'
                f' (log {pr.get("auc_log", float("nan")):.3f})')
            vrst_prev.append(dict(bolnik=p, razlicica=v, seme=s, **pr))
            np.savez_compressed(os.path.join(izhod, 'napovedi', f'P{p}_seed{s}_{v}.npz'),
                                pov=R['pov'].astype(np.float32), prior=R['prior'].astype(np.float32),
                                celice_bb=B['ho'][B['kv'] == 0], K=pr['K'])
            nap = napovedi_zagona(R, B)
            for (ime, nacin), (dh, dh_b, Pc) in nap.items():
                dl, dlb = B['delta'][ime], B['delta_b'][ime]
                E, c, r = mera(dh, dl)
                Eb = mera_boot(dh_b if dh_b is not None else dh[None], dlb)
                tocke[(p, v, s, nacin, ime)], boot[(p, v, s, nacin, ime)] = E, Eb
                vrst_rez.append(dict(bolnik=p, razlicica=v, seme=s, nacin=nacin, kontrast=ime, E=E,
                                     E_sp=interval(Eb)[0], E_zg=interval(Eb)[1], cos=c, razmerje_norm=r,
                                     norma_delta=float(np.linalg.norm(dl))))
                if nacin == 'kontrafaktno' and ime in ('kri_po', 'tumor_po') and P['komponente'] is not None:
                    for g, j in gi:
                        vrst_mark.append(dict(bolnik=p, razlicica=v, seme=s, kontrast=ime, gen=g,
                                              napoved=float(dh @ P['komponente'][:, j]),
                                              resnica=float(dl @ P['komponente'][:, j])))
            if B['kloni'] is not None:
                (E, sp), bt = mere_klonov(nap[('kri_po', 'kontrafaktno')][2], B)
                tocke_k[(p, v, s)], boot_k[(p, v, s)] = (E, sp), bt
                vrst_klon.append(dict(bolnik=p, razlicica=v, seme=s, E_klon=E, E_sp=interval(bt[:, 0])[0],
                                      E_zg=interval(bt[:, 0])[1], specificnost=sp, n_klonov=len(B['kloni']['idx'])))
            if B['sestava'] is not None:
                d = sestava_zagona(R['V'], B)
                vrst_ses.append(dict(bolnik=p, razlicica=v, seme=s, cd8_resnica=B['sestava']['cd8_resnica'],
                                     cd8_napaka=abs(d['cd8_napoved'] - B['sestava']['cd8_resnica']), **d))
            del R

    # primerjave: vsaka različica proti referenci (po semenih in povprečje semen) in proti izhodišču
    vrst_prim, merila = [], {}
    druge = [v for v in a.razlicice if v != REFERENCA]
    kljuci = sorted({(k[0], k[3], k[4]) for k in tocke if k[3] != 'izhodisce'})
    for p, nacin, ime in kljuci:
        for va in druge:
            sem = [s for s in a.semena if (p, va, s, nacin, ime) in tocke and (p, REFERENCA, s, nacin, ime) in tocke]
            raz = []
            for s in sem:
                d = tocke[(p, va, s, nacin, ime)] - tocke[(p, REFERENCA, s, nacin, ime)]
                db = boot[(p, va, s, nacin, ime)] - boot[(p, REFERENCA, s, nacin, ime)]
                raz.append(d)
                vrst_prim.append(dict(bolnik=p, nacin=nacin, kontrast=ime, mera='E', a=va, b=REFERENCA, seme=s,
                                      razlika=d, sp=interval(db)[0], zg=interval(db)[1],
                                      delez_boot_pod_0=float(np.mean(db < 0))))
            if sem:
                d = float(np.mean(raz))
                db = np.mean([boot[(p, va, s, nacin, ime)] - boot[(p, REFERENCA, s, nacin, ime)] for s in sem], 0)
                sp, zg = interval(db)
                vrst_prim.append(dict(bolnik=p, nacin=nacin, kontrast=ime, mera='E', a=va, b=REFERENCA,
                                      seme='povprecje', razlika=d, sp=sp, zg=zg, delez_boot_pod_0=float(np.mean(db < 0))))
                merila.setdefault((va, ime, nacin), {})[p] = {'sodba': sodba(raz, sp, zg), 'razlike_semen': raz,
                                                             'povprecje': d, 'interval': [sp, zg]}
        for v in a.razlicice:
            sem = [s for s in a.semena if (p, v, s, nacin, ime) in tocke]
            if sem and (p, 'povprecni_premik', -1, 'izhodisce', ime) in tocke:
                ib = (p, 'povprecni_premik', -1, 'izhodisce', ime)
                d = float(np.mean([tocke[(p, v, s, nacin, ime)] for s in sem]) - tocke[ib])
                db = np.mean([boot[(p, v, s, nacin, ime)] for s in sem], 0) - boot[ib]
                vrst_prim.append(dict(bolnik=p, nacin=nacin, kontrast=ime, mera='E', a=v, b='povprecni_premik',
                                      seme='povprecje', razlika=d, sp=interval(db)[0], zg=interval(db)[1],
                                      delez_boot_pod_0=float(np.mean(db < 0))))
    for p in sorted({k[0] for k in tocke_k}):
        for va in druge:
            sem = [s for s in a.semena if (p, va, s) in tocke_k and (p, REFERENCA, s) in tocke_k]
            for j, mera_ime in enumerate(('E_klon', 'specificnost')):
                for s in sem + (['povprecje'] if sem else []):
                    ss = sem if s == 'povprecje' else [s]
                    d = float(np.mean([tocke_k[(p, va, x)][j] - tocke_k[(p, REFERENCA, x)][j] for x in ss]))
                    db = np.mean([boot_k[(p, va, x)][:, j] - boot_k[(p, REFERENCA, x)][:, j] for x in ss], 0)
                    vrst_prim.append(dict(bolnik=p, nacin='kontrafaktno', kontrast='kri_po_kloni', mera=mera_ime, a=va,
                                          b=REFERENCA, seme=s, razlika=d, sp=interval(db)[0], zg=interval(db)[1],
                                          delez_boot_pod_0=float(np.mean(db < 0))))

    # sodbe po merilu: pomaga / škodi / razlika ni dokazana (za vsak kontrast in način; glavni je kri_po, kontrafaktno)
    sodbe = {}
    for (va, ime, nacin), pb in sorted(merila.items()):
        s = [x['sodba'] for x in pb.values()]
        skupna = ('pomaga' if all(x == 'boljse' for x in s) else 'skodi' if all(x == 'slabse' for x in s)
                  else 'razlika_ni_dokazana')
        sodbe[f'{va}|{ime}|{nacin}'] = {'sodba': skupna, 'bolniki': {str(k): v for k, v in pb.items()},
                                        'samo_en_bolnik': len(pb) < 2}
    glavna = {va: sodbe.get(f'{va}|{GLAVNI[0]}|{GLAVNI[1]}') for va in druge}
    povzetek['sodbe'] = sodbe
    povzetek['glavna_sodba'] = glavna
    povzetek['ponovitev_learn_emb'] = ponovitve
    povzetek['E_povprecje_semen'] = {
        f'{p}|{v}|{n}|{k}': float(np.mean([tocke[(p, v, s, n, k)] for s in list(a.semena) + [-1]
                                           if (p, v, s, n, k) in tocke]))
        for p, v, n, k in sorted({(k[0], k[1], k[3], k[4]) for k in tocke})}

    # zapis
    def zapisi(ime, vrstice):
        if vrstice:
            pd.DataFrame(vrstice).to_csv(os.path.join(izhod, ime), index=False, float_format='%.6g')

    zapisi('rezultati_rna.csv', vrst_rez)
    zapisi('primerjave.csv', vrst_prim)
    zapisi('kloni.csv', vrst_klon)
    zapisi('porazdelitve.csv', vrst_ses)
    zapisi('markerji.csv', vrst_mark)
    zapisi('preverbe.csv', vrst_prev)
    with open(os.path.join(izhod, 'povzetek.json'), 'w') as f:
        json.dump(povzetek, f, indent=1, ensure_ascii=False, default=str)
    nastavitve = {k: v for k, v in globals().items() if k.isupper() and isinstance(v, (int, float, str, list, dict, tuple))}
    nastavitve.update(argumenti=vars(a), python=sys.version.split()[0], platforma=platform.platform(),
                      verzije={'numpy': np.__version__, 'pandas': pd.__version__, 'scipy': scipy.__version__,
                               'sklearn': sklearn.__version__, 'torch': torch.__version__},
                      niti=torch.get_num_threads())
    with open(os.path.join(izhod, 'nastavitve.json'), 'w') as f:
        json.dump(nastavitve, f, indent=1, ensure_ascii=False, default=str)
    for va, g in glavna.items():
        log(f'GLAVNA SODBA {va} proti {REFERENCA} (kri_po, kontrafaktno):', None if g is None else g['sodba'])
    with open(os.path.join(izhod, 'dnevnik.txt'), 'w') as f:
        f.write('\n'.join(_DNEVNIK) + '\n')
    print('KONEC', izhod, flush=True)


if __name__ == '__main__':
    main()
