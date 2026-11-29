#!/usr/bin/env python3
"""Preizkus GNN na stehiometrijski matriki S: ali RNA in Human-GEM skupaj prineseta dodatno informacijo.

Nadaljuje preizkus_gem.py (isti izbor celic, ista oznaka, ocena na klonih z eno celico, AUC samo znotraj bolnika,
bootstrap po bolnikih). Glavno vprašanje je, ali vsi geni + GEM napovedo ekspanzijo bolje kot vsi geni sami.

Graf: vozlišča so reakcije Human-GEM 2.1.1 (brez izmenjalnih, umetnih in »pool« reakcij). Dve reakciji povežemo,
če si delita metabolit (iz matrike S). Izpustimo valutne metabolite (H2O, H+, ATP, NAD(P)H, ...) in metabolite
v več kot MAX_STOPNJA_MET reakcijah, sicer bi bil graf skoraj poln. Normalizacija GCN: D^-1/2 (A + I) D^-1/2.
Signal vozlišča za celico je RAS reakcije (pravilo GPR: OR = vsota, AND = povprečje), z-vrednost po reakciji;
reakcije brez GPR imajo 0.

Nabori (logistična regresija LOPO, kot v preizkus_gem.py, vsak nabor 30 glavnih komponent):
  vsi_geni, trim_rna_pca, programi   osnove in pozitivna kontrola združevanja
  gpr                                RAS vseh reakcij grafa (brez grafa)
  sgc                                linearni GNN brez učenja (SGC): RAS · Â^K
GNN z učenjem (PyTorch, GPU), za vsakega bolnika naučen na ostalih bolnikih, povprečje N_SEMEN semen:
  gnn                                2 sloja GCN na grafu reakcij, branje po podsistemih, logit
  skupni_vsi_gnn                     isti GNN + 30 glavnih komponent vseh genov v isti glavi (RNA in GEM skupaj)
  skupni_vsi                         ista glava in učenje samo na vseh genih (osnova za skupni model)
  (vozlišče: z-RAS · w + vgradnja reakcije; branje: povprečje vhodnega in razširjenega signala po podsistemih)
Pozno združevanje: vsi_geni+X = vsota z-vrednosti ocen obeh modelov znotraj bolnika (brez oznak).
Kontroli za vsak nabor z GEM:
  *_premesan    ista topologija grafa, vrednosti RAS naključno premešane med reakcijami z GPR
  *_nakljucni   ista pravila GPR in isti graf, geni zamenjani z naključnimi nemetabolnimi geni podobnega izražanja

Zagon (mapa --podatki kot pri preizkus_gem.py; preizkus_gem.py mora biti v isti mapi):
  python preizkus_gnn.py --podatki /content/data/processed --izhod /content/izhod_gnn
"""
import argparse
import collections
import hashlib
import json
import os
import platform
import re
import sys
import time

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy import sparse
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import preizkus_gem as pg  # noqa: E402
from preizkus_gem import log, beri_pkl  # noqa: E402

IZLOCENI_PODSISTEMI = {'Exchange/demand reactions', 'Artificial reactions', 'Pool reactions'}
VALUTNI_METABOLITI = {   # imena v Human-GEM; izpustimo jih v vseh predelkih
    'H+', 'H2O', 'CoA', 'acetyl-CoA', 'ATP', 'ADP', 'AMP', 'GTP', 'GDP', 'GMP', 'UTP', 'UDP', 'UMP', 'CTP', 'CDP', 'CMP',
    'ITP', 'IDP', 'NAD+', 'NADH', 'NADP+', 'NADPH', 'FAD', 'FADH2', 'Pi', 'PPi', 'O2', 'CO2', 'HCO3-', 'H2O2', 'NH3',
    'Na+', 'K+', 'chloride', 'sulfate', 'Fe2+', 'Fe3+', 'Ca2+', 'Mg2+', 'Zn2+', 'Cu2+', 'Mn2+', 'Co2+', 'iodide',
    'electron'}
MAX_STOPNJA_MET = 100     # metabolit v več reakcijah (v istem predelku) je središče, ne povezava
K_SGC = 2
N_NULL = 10               # ponovitve kontrol pri naborih brez učenja
N_SEMEN = 3               # semena GNN; ocene povprečimo
EPOHE = 15
VELIKOST_SVEZNJA = 256
SKRITE = 16
UCNA_HITROST = 2e-3
UTEZNI_RAZPAD = 1e-2
IZPUST = 0.2
SEME = 0


def nalozi_model(mapa):
    surovo = {}
    for ime, sha in pg.HUMANGEM_SHA256.items():
        if mapa:
            with open(os.path.join(mapa, ime), 'rb') as f:
                surovo[ime] = f.read()
        else:
            surovo[ime] = pg.prenesi(pg.HUMANGEM_URL + ime)
        if hashlib.sha256(surovo[ime]).hexdigest() != sha:
            raise RuntimeError(f'{ime} se ne ujema z Human-GEM {pg.HUMANGEM_VERZIJA}')
    import io
    import yaml
    model = dict(yaml.load(surovo['Human-GEM.yml'].decode('utf-8'), Loader=getattr(yaml, 'CSafeLoader', yaml.SafeLoader)))
    return model, pd.read_csv(io.BytesIO(surovo['genes.tsv']), sep='\t', dtype=str)


def podsistem(r):
    s = r.get('subsystem')
    return (s[0] if isinstance(s, list) and s else s) or ''


def graf_reakcij(model):
    ime = {m['id']: m['name'] for m in map(dict, model['metabolites'])}
    rxns = [dict(r) for r in model['reactions'] if podsistem(dict(r)) not in IZLOCENI_PODSISTEMI]
    stopnja = collections.Counter(m for r in rxns for m in dict(r['metabolites']))
    obdrzani = sorted(m for m, d in stopnja.items() if ime[m] not in VALUTNI_METABOLITI and d <= MAX_STOPNJA_MET)
    mi = {m: i for i, m in enumerate(obdrzani)}
    vr, st = [], []
    for j, r in enumerate(rxns):
        for m in dict(r['metabolites']):
            if m in mi:
                vr.append(j)
                st.append(mi[m])
    B = sparse.csr_matrix((np.ones(len(vr)), (vr, st)), shape=(len(rxns), len(mi)))
    A = (B @ B.T).tocsr()
    A.setdiag(0)
    A.eliminate_zeros()
    A.data[:] = 1
    A = A + sparse.eye(A.shape[0])
    d = np.asarray(A.sum(1)).ravel()
    Dm = sparse.diags(1 / np.sqrt(d))
    A_hat = (Dm @ A @ Dm).tocsr().astype(np.float32)
    from scipy.sparse.csgraph import connected_components
    nc, kom = connected_components(A, directed=False)
    info = {'reakcij': len(rxns), 'metabolitov_v_povezavah': len(mi), 'povezav': int((A.nnz - A.shape[0]) // 2),
            'komponent': int(nc), 'najvecja_komponenta': int(np.bincount(kom).max()),
            'osamljenih': int((np.diff(A.indptr) == 1).sum())}
    return rxns, A_hat, info


def main():
    global N_NULL, N_SEMEN, EPOHE
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', default=os.environ.get('PREIZKUS_PROC', '/content/drive/MyDrive/Diploma/data/processed'))
    ap.add_argument('--izhod', default=os.environ.get('PREIZKUS_IZHOD', 'preizkus_gnn_izhod'))
    ap.add_argument('--humangem', default='', help='lokalna mapa s Human-GEM.yml in genes.tsv (v2.1.1)')
    ap.add_argument('--brez-gnn', action='store_true', help='samo deli brez učenja (CPU)')
    ap.add_argument('--hitro', action='store_true', help='za preizkus skripte: 2 kontroli, 1 seme, 1 epoha, 3 bolniki')
    ap.add_argument('--epohe', type=int, default=None)
    ap.add_argument('--semena', type=int, default=None)
    ap.add_argument('--null', type=int, default=None, help='število ponovitev kontrol pri naborih brez učenja')
    ap.add_argument('--najvec-bolnikov', type=int, default=None, help='GNN samo za prvih k bolnikov (preizkus kode)')
    ap.add_argument('--gnn-nabori', default='', help='z vejico ločen izbor naborov GNN (privzeto vsi)')
    args = ap.parse_args()
    if args.hitro:
        N_NULL, N_SEMEN, EPOHE = 2, 1, 1
        args.najvec_bolnikov = args.najvec_bolnikov or 3
    N_NULL = args.null or N_NULL
    N_SEMEN = args.semena or N_SEMEN
    EPOHE = args.epohe or EPOHE
    out_dir = os.path.join(args.izhod, time.strftime('%Y%m%d-%H%M%S'))
    os.makedirs(os.path.join(out_dir, 'znacilke'), exist_ok=False)
    log(f'Python {platform.python_version()} | numpy {np.__version__} | scipy {scipy.__version__} | '
        f'sklearn {sklearn.__version__} | pandas {pd.__version__}')
    P = args.podatki

    # 1. izbor celic in oznaka (enako kot preizkus_gem.py)
    lab = beri_pkl(os.path.join(P, 'data_labels.pkl')).reset_index(drop=True)
    stevila = beri_pkl(os.path.join(P, 'df_all_tcrs.pkl')).fillna(0).values
    kri = lab['Tissue'] == 0
    bolniki_po = set(lab.loc[kri & (lab['Treatment Stage'] == 1), 'Patient'])
    izbor = kri & (lab['Treatment Stage'] == 0) & lab['Patient'].isin(bolniki_po) & (lab['CDR3(Beta1)'] != -1)
    idx = np.flatnonzero(izbor.to_numpy())
    tcr = lab['CDR3(Beta1)'].to_numpy()[idx].astype(int)
    rc = stevila[tcr]
    celice = pd.DataFrame({'vrstica': idx, 'bolnik': lab['Patient'].to_numpy()[idx].astype(int), 'tcr': tcr,
                           'cd8': lab['SubCellType'].to_numpy()[idx].astype(int),
                           'krv_pred': rc[:, 0].astype(int), 'krv_po': rc[:, 1].astype(int)})
    celice['eksp'] = (celice['krv_pred'] < celice['krv_po']).astype(int)
    celice['ena_celica'] = celice['krv_pred'] == 1
    y = celice['eksp'].to_numpy()
    b = celice['bolnik'].to_numpy()
    sing = celice['ena_celica'].to_numpy()
    counts = sparse.csr_matrix(beri_pkl(os.path.join(P, 'data_rna_counts.pkl')))
    counts.eliminate_zeros()
    geni = np.array([str(g) for g in beri_pkl(os.path.join(P, 'gene_names.pkl'))])
    assert counts.shape == (len(lab), len(geni))
    Xn, _ = pg.normaliziraj(counts[idx])
    del counts
    eval_bolniki = [p for p in np.unique(b[sing]) if 0 < y[sing & (b == p)].sum() < (sing & (b == p)).sum()]
    log(f'Izbranih celic {len(celice)}, z eno celico {sing.sum()}, ekspandiranih {int(y[sing].sum())}; '
        f'bolnikov z obema razredoma {len(eval_bolniki)}')

    # 2. graf reakcij in RAS
    model, geni_tsv = nalozi_model(args.humangem)
    rxns, A_hat, info = graf_reakcij(model)
    log(f'Graf: {info}')
    gem = pg.GEM([dict(r) for r in model['reactions']], geni_tsv, geni)   # preslikava genov Human-GEM na naše
    pravila, vozlisce_pravilo = {}, np.full(len(rxns), -1)
    for j, r in enumerate(rxns):
        gpr = (r.get('gene_reaction_rule') or '').strip()
        if gpr:
            vozlisce_pravilo[j] = pravila.setdefault(gpr, len(pravila))
    drevesa = [pg.razcleni_gpr(p) for p in pravila]
    ens = sorted(set().union(*(pg.geni_drevesa(d) for d in drevesa)) & set(gem.gen_stolpec))
    st = {g: i for i, g in enumerate(ens)}
    stolpci = np.array([gem.gen_stolpec[g] for g in ens])

    def ras_pravil(stolpci_genov):
        E = Xn[:, stolpci_genov].toarray(order='F').astype(np.float32)
        R = np.zeros((E.shape[0], len(drevesa)), dtype=np.float32)
        for k, d in enumerate(drevesa):
            v = pg.oceni(d, E, st)
            if v is not None:
                R[:, k] = v
        sd = R.std(0)
        ok = sd > 0
        Rz = np.zeros_like(R)
        Rz[:, ok] = (R[:, ok] - R[:, ok].mean(0)) / sd[ok]
        return Rz, ok

    Rz, ok = ras_pravil(stolpci)
    gpr_vozl = np.flatnonzero((vozlisce_pravilo >= 0) & ok[np.maximum(vozlisce_pravilo, 0)])
    log(f'Pravil GPR {len(drevesa)} (s signalom {ok.sum()}), reakcij z GPR in signalom {len(gpr_vozl)} od {len(rxns)}')

    def vozlisca(Rz_, indeks=None):
        """Celice × reakcije: z-RAS pravila reakcije, 0 za reakcije brez GPR; indeks = premešana dodelitev."""
        V = np.zeros((Rz_.shape[0], len(rxns)), dtype=np.float32)
        izvor = gpr_vozl if indeks is None else indeks
        V[:, gpr_vozl] = Rz_[:, vozlisce_pravilo[izvor]]
        return V

    # kontrole: premešane dodelitve in naključni geni (kot v preizkus_gem.py)
    rng = np.random.default_rng(SEME + 2)
    premesani = [rng.permutation(gpr_vozl) for _ in range(N_NULL)]
    povp_vsi = np.asarray(Xn.mean(0)).ravel()
    razred = np.full(len(geni), -1)
    poz = povp_vsi > 0
    razred[poz] = pd.qcut(povp_vsi[poz], 20, labels=False, duplicates='drop')
    nemet = np.setdiff1d(np.arange(len(geni)), gem.metabolni_stolpci)
    rng = np.random.default_rng(SEME + 1)
    nakljucni_Rz = []
    for r in range(N_NULL):
        nad = np.empty_like(stolpci)
        for k in np.unique(razred[stolpci]):
            mesta = np.flatnonzero(razred[stolpci] == k)
            kand = nemet[razred[nemet] == k]
            kand = kand if len(kand) else nemet
            nad[mesta] = rng.choice(kand, size=len(mesta), replace=len(kand) < len(mesta))
        nakljucni_Rz.append(ras_pravil(nad)[0])
    log('RAS in kontrole izračunani')

    # 3. nabori brez učenja
    znacilke = {'vsi_geni': pg.pca_redko(Xn[:, np.flatnonzero(Xn.getnnz(axis=0) >= pg.MIN_CELIC_GEN)])}
    pot = os.path.join(P, 'data_rna_pca.pkl')
    if os.path.exists(pot):
        znacilke['trim_rna_pca'] = np.asarray(beri_pkl(pot), dtype=np.float32)[idx][:, :pg.K_PCA]
    znacilke['programi'] = pg.pca_gosto(pg.ucell(Xn, pg.PROGRAMI, geni)[0])
    A_K = A_hat
    for _ in range(K_SGC - 1):
        A_K = (A_K @ A_hat).tocsr()

    def sgc(V):
        return np.asarray((A_K.T @ V.T).T, dtype=np.float32)

    V = vozlisca(Rz)
    znacilke['gpr'] = pg.pca_gosto(V[:, gpr_vozl])
    znacilke['sgc'] = pg.pca_gosto(sgc(V))
    for r in range(N_NULL):
        znacilke[f'sgc_premesan_{r}'] = pg.pca_gosto(sgc(vozlisca(Rz, premesani[r])))
        Vn = vozlisca(nakljucni_Rz[r])
        znacilke[f'gpr_nakljucni_{r}'] = pg.pca_gosto(Vn[:, gpr_vozl])
        znacilke[f'sgc_nakljucni_{r}'] = pg.pca_gosto(sgc(Vn))
    del V, Vn
    log('Nabori brez učenja izračunani: ' + ', '.join(f'{k} {v.shape[1]}' for k, v in znacilke.items()))

    def lopo(Z):
        s = np.full(len(y), np.nan)
        for p in eval_bolniki:
            test, ucna = sing & (b == p), sing & (b != p)
            sc = StandardScaler().fit(Z[ucna])
            m = LogisticRegression(C=pg.C_LOGREG, class_weight='balanced', max_iter=5000).fit(sc.transform(Z[ucna]), y[ucna])
            s[test] = m.decision_function(sc.transform(Z[test]))
        return s

    ocene = {ime: lopo(Z) for ime, Z in znacilke.items()}
    for ime in [k for k in znacilke if not re.search(r'_\d+$', k)]:
        np.save(os.path.join(out_dir, 'znacilke', f'X_{ime}.npy'), znacilke[ime])
    log('LOPO za nabore brez učenja končan')

    # 4. GNN z učenjem
    poteki = []
    if not args.brez_gnn:
        import torch
        from torch import nn
        dev = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        log(f'torch {torch.__version__}, naprava {dev}' + (f' ({torch.cuda.get_device_name(0)})' if dev.type == 'cuda' else ''))
        Ac = A_hat.tocoo()
        A_t = torch.sparse_coo_tensor(np.vstack([Ac.row, Ac.col]), Ac.data, Ac.shape, dtype=torch.float32,
                                      check_invariants=True).coalesce().to_sparse_csr().to(dev)
        N = len(rxns)
        pod = pd.Series([podsistem(r) or 'brez' for r in rxns])
        kode, imena_pod = pd.factorize(pod)
        n_pod = len(imena_pod)
        Pm = sparse.csr_matrix((1 / pod.map(pod.value_counts()).to_numpy(), (kode, np.arange(N))), shape=(n_pod, N))
        Pc = Pm.tocoo()
        P_t = torch.sparse_coo_tensor(np.vstack([Pc.row, Pc.col]), Pc.data, Pc.shape, dtype=torch.float32,
                                      check_invariants=True).coalesce().to_sparse_csr().to(dev)
        log(f'GNN: {N} vozlišč, branje po {n_pod} podsistemih')

        class GNN(nn.Module):
            def __init__(self, z_grafom, d_g):
                super().__init__()
                self.z_grafom = z_grafom
                d = 0
                if z_grafom:
                    self.w_x = nn.Parameter(0.1 * torch.randn(SKRITE))
                    self.c = nn.Parameter(0.1 * torch.randn(N, SKRITE))   # vgradnja reakcije
                    self.l1, self.l2 = nn.Linear(SKRITE, SKRITE), nn.Linear(SKRITE, SKRITE)
                    self.izpust = nn.Dropout(IZPUST)
                    d += 2 * SKRITE * n_pod
                self.glava = nn.Linear(d + d_g, 1)

            def sirjenje(self, h):
                Bn = h.shape[0]
                z = torch.sparse.mm(A_t, h.permute(1, 0, 2).reshape(N, Bn * SKRITE))
                return z.reshape(N, Bn, SKRITE).permute(1, 0, 2)

            def forward(self, x, g):
                deli = []
                if self.z_grafom:
                    h0 = x[..., None] * self.w_x + self.c
                    h = self.izpust(torch.relu(self.l1(self.sirjenje(h0))))
                    h = torch.relu(self.l2(self.sirjenje(h)))
                    hh = torch.cat([h0, h], -1)          # vhodni in razširjeni signal (skok čez sloje)
                    Bn = hh.shape[0]
                    z = torch.sparse.mm(P_t, hh.permute(1, 0, 2).reshape(N, Bn * 2 * SKRITE))   # povprečje po podsistemih
                    deli.append(self.izpust(z.reshape(n_pod, Bn, 2 * SKRITE).permute(1, 0, 2).reshape(Bn, -1)))
                if g is not None:
                    deli.append(g)
                return self.glava(torch.cat(deli, -1)).squeeze(-1)

        def gnn_lopo(ime, Rz_, indeks, z_grafom, z_geni):
            Rt = torch.tensor(Rz_, device=dev)
            izvor = torch.tensor(vozlisce_pravilo[gpr_vozl if indeks is None else indeks], device=dev)
            cilj = torch.tensor(gpr_vozl, device=dev)
            G_vsi = znacilke['vsi_geni']

            def x_za(ii):
                x = torch.zeros(len(ii), N, device=dev)
                x[:, cilj] = Rt[ii][:, izvor]
                return x

            s = np.full(len(y), np.nan)
            t0 = time.time()
            for p in eval_bolniki[:args.najvec_bolnikov]:
                ucna, test = np.flatnonzero(sing & (b != p)), np.flatnonzero(sing & (b == p))
                if z_geni:
                    sc = StandardScaler().fit(G_vsi[ucna])
                    G = torch.tensor(sc.transform(G_vsi), dtype=torch.float32, device=dev)
                yt = torch.tensor(y[ucna], dtype=torch.float32, device=dev)
                pw = torch.tensor(float((y[ucna] == 0).sum() / max((y[ucna] == 1).sum(), 1)), dtype=torch.float32, device=dev)
                vsota = np.zeros(len(test))
                for seme in range(N_SEMEN):
                    torch.manual_seed(1000 * seme + int(p))
                    m = GNN(z_grafom, pg.K_PCA if z_geni else 0).to(dev)
                    opt = torch.optim.AdamW(m.parameters(), lr=UCNA_HITROST, weight_decay=UTEZNI_RAZPAD)
                    izguba = nn.BCEWithLogitsLoss(pos_weight=pw)
                    gen = torch.Generator().manual_seed(1000 * seme + int(p))
                    m.train()
                    for ep in range(EPOHE):
                        red = torch.randperm(len(ucna), generator=gen).numpy()
                        skupaj = 0.0
                        for i in range(0, len(ucna), VELIKOST_SVEZNJA):
                            ii = red[i:i + VELIKOST_SVEZNJA]
                            ic = torch.tensor(ucna[ii], device=dev)
                            L = izguba(m(x_za(ic) if z_grafom else None, G[ic] if z_geni else None), yt[ii])
                            opt.zero_grad()
                            L.backward()
                            opt.step()
                            skupaj += float(L.detach()) * len(ii)
                        poteki.append({'nabor': ime, 'bolnik': int(p), 'seme': seme, 'epoha': ep, 'izguba': skupaj / len(ucna)})
                    m.eval()
                    with torch.no_grad():
                        o = []
                        for i in range(0, len(test), 4 * VELIKOST_SVEZNJA):
                            ic = torch.tensor(test[i:i + 4 * VELIKOST_SVEZNJA], device=dev)
                            o.append(m(x_za(ic) if z_grafom else None, G[ic] if z_geni else None).cpu().numpy())
                    vsota += np.concatenate(o)
                s[test] = vsota / N_SEMEN
            log(f'  {ime}: {time.time() - t0:.0f} s')
            return s

        izbor_gnn = set(args.gnn_nabori.split(',')) if args.gnn_nabori else None
        nastavitve_gnn = [('skupni_vsi', Rz, None, False, True)]
        for ime, R_, ind in [('', Rz, None), ('_premesan', Rz, premesani[0]), ('_nakljucni', nakljucni_Rz[0], None)]:
            nastavitve_gnn += [(f'gnn{ime}', R_, ind, True, False), (f'skupni_vsi_gnn{ime}', R_, ind, True, True)]
        for ime, R_, ind, zg, zgen in nastavitve_gnn:
            if izbor_gnn is None or ime in izbor_gnn:
                ocene[ime] = gnn_lopo(ime, R_, ind, zg, zgen)
        pd.DataFrame(poteki).to_csv(os.path.join(out_dir, 'gnn_izgube.csv'), index=False)

    # 5. pozno združevanje: vsota z-vrednosti ocen znotraj bolnika (brez oznak)
    def z_bolnik(s):
        o = np.full(len(s), np.nan)
        for p in eval_bolniki:
            m = sing & (b == p)
            o[m] = (s[m] - s[m].mean()) / (s[m].std() + 1e-12)
        return o

    zz = {k: z_bolnik(v) for k, v in ocene.items()}
    for k in list(ocene):
        if k != 'vsi_geni' and not k.startswith('skupni'):
            ocene[f'vsi_geni+{k}'] = zz['vsi_geni'] + zz[k]

    # 6. AUC po bolnikih in bootstrap
    def po_bolnikih(s):
        vrst = []
        for p in eval_bolniki:
            m = sing & (b == p)
            yp = y[m].astype(bool)
            n1, n0 = int(yp.sum()), int((~yp).sum())
            r = rankdata(s[m])
            vrst.append((p, r[yp].sum() - n1 * (n1 + 1) / 2, n1 * n0, n1, n0))
        return pd.DataFrame(vrst, columns=['bolnik', 'u', 'pari', 'n_eksp', 'n_neeksp'])

    imena = list(ocene)
    tabele = {k: po_bolnikih(ocene[k]) for k in imena}
    U = np.column_stack([tabele[k]['u'] for k in imena])
    W = tabele['vsi_geni']['pari'].to_numpy()
    rng = np.random.default_rng(SEME)
    C = rng.multinomial(len(W), np.full(len(W), 1 / len(W)), size=pg.N_BOOT)
    auc = U.sum(0) / W.sum()
    B = (C @ U) / (C @ W)[:, None]
    I = {k: i for i, k in enumerate(imena)}

    def vrednost(ime):
        if ime.endswith('_povp'):
            st_ = [I[i] for i in imena if re.fullmatch(re.escape(ime[:-5]) + r'_\d+', i)]
            return auc[st_].mean(), B[:, st_].mean(1)
        return auc[I[ime]], B[:, I[ime]]

    povp = sorted({re.sub(r'_\d+$', '_povp', k) for k in imena if re.search(r'_\d+$', k)})
    vrstice = [(k, *vrednost(k)) for k in imena + povp]
    rez = pd.DataFrame({'nabor': [v[0] for v in vrstice], 'auc': [v[1] for v in vrstice],
                        'boot_sp': [np.percentile(v[2], 2.5) for v in vrstice],
                        'boot_zg': [np.percentile(v[2], 97.5) for v in vrstice]})
    rez['n_bolnikov'], rez['n_eksp'] = len(W), int(tabele['vsi_geni']['n_eksp'].sum())
    rez['n_celic'] = int(tabele['vsi_geni'][['n_eksp', 'n_neeksp']].sum().sum())

    pari = [('gpr', 'gpr_nakljucni_povp'), ('sgc', 'gpr'), ('sgc', 'sgc_premesan_povp'), ('sgc', 'sgc_nakljucni_povp'),
            ('gnn', 'gnn_premesan'), ('gnn', 'gnn_nakljucni'), ('gnn', 'gpr'), ('gnn', 'vsi_geni'),
            ('vsi_geni+gpr', 'vsi_geni'), ('vsi_geni+gpr', 'vsi_geni+gpr_nakljucni_povp'),
            ('vsi_geni+sgc', 'vsi_geni'), ('vsi_geni+sgc', 'vsi_geni+sgc_premesan_povp'),
            ('vsi_geni+sgc', 'vsi_geni+sgc_nakljucni_povp'),
            ('vsi_geni+gnn', 'vsi_geni'), ('vsi_geni+gnn', 'vsi_geni+gnn_premesan'),
            ('vsi_geni+gnn', 'vsi_geni+gnn_nakljucni'),
            ('skupni_vsi_gnn', 'skupni_vsi'), ('skupni_vsi_gnn', 'skupni_vsi_gnn_premesan'),
            ('skupni_vsi_gnn', 'skupni_vsi_gnn_nakljucni'), ('skupni_vsi', 'vsi_geni'),
            ('vsi_geni+programi', 'vsi_geni'), ('vsi_geni+trim_rna_pca', 'vsi_geni')]
    prim = []
    for a, c in pari:
        if all(x in I or (x.endswith('_povp') and x in povp) for x in (a, c)):
            (aa, ab), (ca, cb) = vrednost(a), vrednost(c)
            db = ab - cb
            prim.append({'a': a, 'b': c, 'auc_a': aa, 'auc_b': ca, 'razlika': aa - ca,
                         'boot_sp': np.percentile(db, 2.5), 'boot_zg': np.percentile(db, 97.5),
                         'boot_p': min(1.0, 2 * min((db <= 0).mean(), (db >= 0).mean()))})
    df_prim = pd.DataFrame(prim)

    rez.to_csv(os.path.join(out_dir, 'rezultati_auc.csv'), index=False)
    df_prim.to_csv(os.path.join(out_dir, 'primerjave.csv'), index=False)
    pd.concat([t.assign(nabor=k, auc=t['u'] / t['pari']) for k, t in tabele.items()]).to_csv(
        os.path.join(out_dir, 'auc_po_bolnikih.csv'), index=False)
    pd.DataFrame(ocene).assign(vrstica=celice['vrstica']).to_csv(os.path.join(out_dir, 'ocene_lopo.csv.gz'), index=False)
    celice.to_csv(os.path.join(out_dir, 'celice.csv'), index=False)
    with open(os.path.join(out_dir, 'nastavitve.json'), 'w', encoding='utf-8') as f:
        json.dump({'humangem': pg.HUMANGEM_VERZIJA, 'graf': info, 'MAX_STOPNJA_MET': MAX_STOPNJA_MET, 'K_SGC': K_SGC,
                   'valutni_metaboliti': sorted(VALUTNI_METABOLITI), 'izloceni_podsistemi': sorted(IZLOCENI_PODSISTEMI),
                   'N_NULL': N_NULL, 'N_SEMEN': N_SEMEN, 'EPOHE': EPOHE, 'VELIKOST_SVEZNJA': VELIKOST_SVEZNJA,
                   'SKRITE': SKRITE, 'UCNA_HITROST': UCNA_HITROST, 'UTEZNI_RAZPAD': UTEZNI_RAZPAD, 'IZPUST': IZPUST,
                   'C_LOGREG': pg.C_LOGREG, 'N_BOOT': pg.N_BOOT, 'K_PCA': pg.K_PCA, 'eval_bolniki': [int(p) for p in eval_bolniki],
                   'verzije': {'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__,
                               'sklearn': sklearn.__version__, 'pandas': pd.__version__}}, f, indent=2, ensure_ascii=False)
    with pd.option_context('display.width', 200, 'display.max_rows', 300):
        print(rez[~rez['nabor'].str.contains(r'_\d+$')].round(3).to_string(index=False))
        print(df_prim.round(3).to_string(index=False))
    log(f'Shranjeno v {out_dir}')


if __name__ == '__main__':
    main()
