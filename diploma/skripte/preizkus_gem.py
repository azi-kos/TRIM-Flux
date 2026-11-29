#!/usr/bin/env python3
"""Hitri preizkus vhoda Human-GEM za TRIM na klonih z eno celico (CPU, brez modela TRIM).

Vprašanje: ali metabolne značilke, izpeljane iz Human-GEM in izražanja, napovedo ekspanzijo klona bolje kot
vsi geni, naključni nabori genov in stanja celic T. Oznaka in izbor celic sta ista kot v
colab_preizkus_genov.ipynb: celice krvi pred zdravljenjem pri bolnikih, ki imajo tudi kri po zdravljenju,
ekspanzija = klon ima v krvi po zdravljenju več celic kot pred njim, ocenjujemo samo klone z eno celico
(velikost klona je pri vseh enaka, zato ne more pojasniti napovedi).

Nabori značilk (vsak nabor z več kot 30 stolpci skrčimo na 30 glavnih komponent; PCA ne vidi oznak):
  geni         vsi zaznani, metabolni (vsi geni Human-GEM 2.1.1), ostali, 10 naključnih naborov z ujemajočim izražanjem
  gem_*        Human-GEM, splošni: ocene reakcij RAS (pravilo GPR: OR = vsota, AND = povprečje) in ocene podsistemov
  gem_*_T      isto, omejeno na reakcije, ki v naših celicah T obstajajo (približek csGEM: vsi geni pravila
               zaznani v vsaj PRAG_T celic CD4 ali CD8); gem_podsistemi_T_glajeno z glajenjem po sosedih
  gem_*_nakljucni_r   kontrola strukture: ista pravila GPR, geni Human-GEM zamenjani z naključnimi nemetabolnimi
               geni podobnega izražanja
  stanja       CellTypist (Immune_All_Low, odločitvene vrednosti) in ocene programov genov (UCell, kanonični označevalci)
  ostalo       vhod RNA modela TRIM (data_rna_pca.pkl), fluksi scFEA (povprečje treh zagonov), TCR, CD4/CD8, kakovost
  kombinacije  stanja+gem_podsistemi_T, vsi_geni+gem_podsistemi_T, vsi_geni+stanja

Ocena: logistična regresija, za vsakega bolnika naučena na ostalih bolnikih (LOPO). AUC štejemo samo v parih
celic istega bolnika in pare seštejemo čez bolnike; interval je bootstrap po bolnikih.

Poleg preizkusa skripta shrani ocene podsistemov za vse celice (splošne in za celice T), da se lahko, če preizkus
pokaže signal, uporabijo kot tretja veja TRIM namesto flux_runs/data_flux_seed*.pkl (oblika celice × podsistemi).

Zagon:
  python preizkus_gem.py --podatki /content/data/processed --izhod /content/izhod
Mapa --podatki ima enako zgradbo kot Diploma/data/processed na Drive: data_labels.pkl, df_all_tcrs.pkl,
data_rna_counts.pkl, gene_names.pkl, neobvezno data_rna_pca.pkl, tcr_ae/step_50100/data_tcr.pkl in
flux_runs/data_flux_seed{0,1,2}.pkl. Manjkajoče neobvezne datoteke skripta preskoči in to izpiše.
Obstoječih datotek ne spreminja, vse zapiše v novo mapo <izhod>/<čas>/.
"""
import argparse
import hashlib
import io
import json
import os
import pickle
import platform
import re
import subprocess
import sys
import time
import urllib.request

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, svds
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

# --- nastavitve -------------------------------------------------------------------------------------------------
HUMANGEM_VERZIJA = 'v2.1.1'
HUMANGEM_URL = f'https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/{HUMANGEM_VERZIJA}/model/'
HUMANGEM_SHA256 = {   # preverjeno 2026-11-28 na oznaki v2.1.1
    'Human-GEM.yml': 'daee00ca38930ffbfd2739b6c3be5e58dde4c11dd36b192b0b30ff7ee2c5a904',
    'genes.tsv': '3d56ce634b26f7d327702e0bee2b309533e9e4b75435b9d2b063af8238ccf0e4',
}
# podsistemi brez metabolne vsebine (transport, izmenjava, umetne reakcije, ...)
NEMETABOLNI_PODSISTEMI = {'Transport reactions', 'Exchange/demand reactions', 'Artificial reactions',
                          'Pool reactions', 'Miscellaneous', 'Isolated'}

K_PCA = 30                # glavnih komponent na nabor
N_NAKLJUCNIH = 10         # naključni nabori genov in naključne zamenjave genov v pravilih GPR
MIN_CELIC_GEN = 10        # gen mora biti zaznan v vsaj toliko izbranih celicah
MIN_DELEZ_PRAVILO = 0.01  # pravilo GPR obdržimo, če je RAS neničeln v vsaj 1 % izbranih celic
MIN_PRAVIL_POT = 3        # podsistem obdržimo, če ima vsaj 3 različna obdržana pravila
PRAG_T = 0.01             # gen je v celicah T prisoten, če je zaznan v vsaj 1 % celic CD4 ali CD8 (vse celice)
K_SOSEDOV = 20            # glajenje: povprečje celice in 19 najbližjih sosedov istega bolnika (PCA vseh genov)
UCELL_MAXRANK = 1500      # privzeta vrednost UCell
CELLTYPIST_MODEL = 'Immune_All_Low.pkl'
KOS_CELIC = 20000         # velikost kosa pri izračunu za vse celice
C_LOGREG = 0.1
N_BOOT = 2000
SEME = 0

# Programi genov: kanonični označevalci stanj celic T (niso izpeljani iz naših podatkov ali oznak ekspanzije).
PROGRAMI = {
    'naivne_cm': ['CCR7', 'SELL', 'LEF1', 'TCF7', 'IL7R'],
    'citotoksicnost': ['GZMA', 'GZMB', 'GZMH', 'GZMK', 'PRF1', 'NKG7', 'GNLY', 'CST7', 'CTSW'],
    'terminalni_efektor': ['CX3CR1', 'FGFBP2', 'FCGR3A', 'KLRG1', 'ADGRG1'],
    'tkivna_rezidencnost': ['ITGAE', 'ITGA1', 'CD69', 'CXCR6', 'ZNF683', 'CD101', 'RGS1'],
    'aktivacija': ['CD38', 'HLA-DRA', 'HLA-DRB1', 'IL2RA', 'TNFRSF9', 'ICOS'],
    'izcrpanost': ['PDCD1', 'HAVCR2', 'LAG3', 'TIGIT', 'CTLA4', 'TOX', 'ENTPD1', 'CXCL13'],
    'proliferacija': ['MKI67', 'TOP2A', 'TYMS', 'MCM2', 'PCNA', 'CDK1', 'CCNB1', 'STMN1'],
    'treg': ['FOXP3', 'IL2RA', 'CTLA4', 'IKZF2', 'TNFRSF18'],
    'ifn_odziv': ['ISG15', 'IFI6', 'IFIT1', 'IFIT3', 'MX1', 'OAS1', 'IFI44L', 'STAT1'],
    'mait': ['SLC4A10', 'KLRB1', 'ZBTB16', 'NCR3', 'RORC'],
    'stres': ['HSPA1A', 'HSPA1B', 'DNAJB1', 'HSPH1', 'FOS', 'JUN'],
}

T0 = time.time()


def log(sporocilo):
    print(f'[{time.strftime("%H:%M:%S")} +{time.time() - T0:5.0f} s] {sporocilo}', flush=True)


def beri_pkl(pot):
    with open(pot, 'rb') as f:
        return pickle.load(f)


# --- Human-GEM --------------------------------------------------------------------------------------------------
def prenesi(url, poskusi=4):
    for i in range(poskusi):
        try:
            return urllib.request.urlopen(url, timeout=300).read()
        except Exception as napaka:  # omrežje: poskusi znova
            if i == poskusi - 1:
                raise
            log(f'prenos {url} ni uspel ({napaka}), poskusim znova')
            time.sleep(5 * 2 ** i)


def nalozi_humangem(mapa):
    surovo = {}
    for ime, sha in HUMANGEM_SHA256.items():
        if mapa:
            with open(os.path.join(mapa, ime), 'rb') as f:
                surovo[ime] = f.read()
        else:
            surovo[ime] = prenesi(HUMANGEM_URL + ime)
        h = hashlib.sha256(surovo[ime]).hexdigest()
        if h != sha:
            raise RuntimeError(f'{ime}: sha256 {h} se ne ujema z Human-GEM {HUMANGEM_VERZIJA}')
    import yaml
    nalagalnik = getattr(yaml, 'CSafeLoader', yaml.SafeLoader)
    model = dict(yaml.load(surovo['Human-GEM.yml'].decode('utf-8'), Loader=nalagalnik))
    meta = dict(model['metaData'])
    reakcije = [dict(r) for r in model['reactions']]
    geni_tsv = pd.read_csv(io.BytesIO(surovo['genes.tsv']), sep='\t', dtype=str)
    return meta, reakcije, geni_tsv


_ZNAKI = re.compile(r'\(|\)|[^\s()]+')


def _zdruzi(op, deli):
    if len(deli) == 1:
        return deli[0]
    ploski = []
    for d in deli:
        ploski.extend(d[1] if d[0] == op else [d])   # (A and B) and C -> and[A, B, C]
    return (op, ploski)


def razcleni_gpr(pravilo):
    """Pravilo GPR -> drevo ('g', gen) | ('and', [...]) | ('or', [...]); AND veže močneje kot OR."""
    t = _ZNAKI.findall(pravilo)
    i = 0

    def izraz():
        nonlocal i
        deli = [clen()]
        while i < len(t) and t[i].lower() == 'or':
            i += 1
            deli.append(clen())
        return _zdruzi('or', deli)

    def clen():
        nonlocal i
        deli = [faktor()]
        while i < len(t) and t[i].lower() == 'and':
            i += 1
            deli.append(faktor())
        return _zdruzi('and', deli)

    def faktor():
        nonlocal i
        if t[i] == '(':
            i += 1
            v = izraz()
            if t[i] != ')':
                raise ValueError(f'neuravnotežen oklepaj v {pravilo!r}')
            i += 1
            return v
        if t[i].lower() in ('and', 'or', ')'):
            raise ValueError(f'nepričakovan {t[i]!r} v {pravilo!r}')
        i += 1
        return ('g', t[i - 1])

    v = izraz()
    if i != len(t):
        raise ValueError(f'odvečni znaki v {pravilo!r}')
    return v


def geni_drevesa(v):
    return {v[1]} if v[0] == 'g' else set().union(*(geni_drevesa(c) for c in v[1]))


def oceni(v, E, st):
    """RAS: list = izražanje gena (stolpec E), OR = vsota, AND = povprečje (mehki AND). Manjkajoči geni izpadejo."""
    if v[0] == 'g':
        j = st.get(v[1])
        return None if j is None else E[:, j]
    deli = [x for x in (oceni(c, E, st) for c in v[1]) if x is not None]
    if not deli:
        return None
    if len(deli) == 1:
        return deli[0]
    s = np.array(deli[0], dtype=np.float32, copy=True)
    for x in deli[1:]:
        s += x
    return s if v[0] == 'or' else s / np.float32(len(deli))


def prisotno(v, P):
    """Logično pravilo GPR: AND = vsi prisotni, OR = vsaj eden. Geni, ki jih v podatkih ni, izpadejo (None)."""
    if v[0] == 'g':
        return P.get(v[1])
    deli = [x for x in (prisotno(c, P) for c in v[1]) if x is not None]
    if not deli:
        return None
    return any(deli) if v[0] == 'or' else all(deli)


class GEM:
    """Metabolna pravila GPR iz Human-GEM, preslikana na naše gene."""

    def __init__(self, reakcije, geni_tsv, geni):
        indeks = {g: i for i, g in enumerate(geni)}
        prim = set(geni_tsv['geneSymbols'].dropna())
        self.gen_stolpec = {}   # ENSG -> stolpec v naših podatkih
        for ens, sim, sin in zip(geni_tsv['genes'], geni_tsv['geneSymbols'], geni_tsv['geneAliases']):
            if isinstance(sim, str) and sim in indeks:
                self.gen_stolpec[ens] = indeks[sim]
            elif isinstance(sin, str):   # stara imena v naših podatkih (npr. AARS za AARS1)
                zad = [a.strip() for a in sin.split(';') if a.strip() in indeks and a.strip() not in prim]
                if len(zad) == 1:
                    self.gen_stolpec[ens] = indeks[zad[0]]
        self.n_geni_gem = len(geni_tsv)
        self.metabolni_stolpci = np.array(sorted(set(self.gen_stolpec.values())), dtype=int)

        pravila, poti = {}, {}
        self.n_reakcij = len(reakcije)
        n_jedro = 0
        for r in reakcije:
            ps = r.get('subsystem')
            ps = ps[0] if isinstance(ps, list) and ps else ps
            gpr = (r.get('gene_reaction_rule') or '').strip()
            if not ps or ps in NEMETABOLNI_PODSISTEMI or not gpr:
                continue
            n_jedro += 1
            k = pravila.setdefault(gpr, len(pravila))
            poti.setdefault(ps, set()).add(k)
        self.n_reakcij_jedro = n_jedro
        self.pravila = list(pravila)
        self.drevesa = [razcleni_gpr(p) for p in self.pravila]
        self.poti = {p: sorted(k) for p, k in sorted(poti.items())}
        geni_pravil = set().union(*(geni_drevesa(d) for d in self.drevesa))
        self.n_geni_pravil = len(geni_pravil)
        self.ens = sorted(g for g in geni_pravil if g in self.gen_stolpec)   # leve stolpce E
        self.st = {g: j for j, g in enumerate(self.ens)}
        self.stolpci = np.array([self.gen_stolpec[g] for g in self.ens], dtype=int)

    def E(self, Xn, stolpci=None):
        """Gosta matrika izražanja genov pravil (celice × geni), stolpci zaporedno v pomnilniku."""
        return Xn[:, self.stolpci if stolpci is None else stolpci].toarray(order='F').astype(np.float32, copy=False)

    def ras(self, E, st, indeksi=None):
        indeksi = range(len(self.drevesa)) if indeksi is None else indeksi
        R = np.zeros((E.shape[0], len(indeksi)), dtype=np.float32)
        ok = np.zeros(len(indeksi), dtype=bool)
        for k, i in enumerate(indeksi):
            v = oceni(self.drevesa[i], E, st)
            if v is not None:
                R[:, k] = v
                ok[k] = True
        return R, ok

    def matrika_poti(self, ohrani):
        """Redka matrika pravila × podsistemi, ki povpreči obdržana pravila vsakega podsistema."""
        imena, n_pravil, vrst, stol, vred = [], [], [], [], []
        for p, idx in self.poti.items():
            k = [i for i in idx if ohrani[i]]
            if len(k) >= MIN_PRAVIL_POT:
                j = len(imena)
                imena.append(p)
                n_pravil.append(len(k))
                vrst += k
                stol += [j] * len(k)
                vred += [1.0 / len(k)] * len(k)
        A = sparse.csr_matrix((vred, (vrst, stol)), shape=(len(self.pravila), len(imena)), dtype=np.float32)
        return A, imena, n_pravil


def podsistemi(R, ohrani, A, mu=None, sd=None):
    """Z-vrednost po pravilu (samo obdržana pravila), nato povprečje pravil v podsistemu."""
    mu = R.mean(0) if mu is None else mu
    sd = R.std(0) if sd is None else sd
    Rz = np.zeros_like(R)
    Rz[:, ohrani] = (R[:, ohrani] - mu[ohrani]) / sd[ohrani]
    return np.asarray((A.T @ Rz.T).T, dtype=np.float32)


def filtriraj_pravila(R, ok, dodatno=None):
    ohrani = ok & ((R != 0).mean(0) >= MIN_DELEZ_PRAVILO) & (R.std(0) > 0)
    return ohrani if dodatno is None else ohrani & dodatno


# --- PCA --------------------------------------------------------------------------------------------------------
def pca_redko(Xs, k=K_PCA):
    """PCA na z-vrednostih genov (omejenih na +10), brez zgoščevanja: enako kot standardizacija + clip + PCA.

    Za nenegativne podatke je z = (x - mu)/sd; zgornja meja 10 ustreza x/sd <= 10 + mu/sd, kar velja le za
    neničelne vrednosti, zato matrika ostane redka. Centriranje je implicitno v linearnem operatorju.
    """
    Xs = sparse.csr_matrix(Xs, dtype=np.float32)
    n, g = Xs.shape
    mu = np.asarray(Xs.mean(0), dtype=np.float64).ravel()
    ex2 = np.asarray(Xs.multiply(Xs).mean(0), dtype=np.float64).ravel()
    sd = np.sqrt(np.maximum(ex2 - mu ** 2, 0))
    sd[sd == 0] = 1
    S = Xs.copy()
    S.data = np.minimum(S.data / sd[S.indices], (10 + mu / sd)[S.indices]).astype(np.float32)
    m = np.asarray(S.mean(0), dtype=np.float64).ravel()
    op = LinearOperator(
        (n, g), dtype=np.float64,
        matvec=lambda v: S @ np.ravel(v) - m @ np.ravel(v),
        rmatvec=lambda u: S.T @ np.ravel(u) - m * np.sum(u),
        matmat=lambda V: S @ V - m @ V,
        rmatmat=lambda U: S.T @ U - np.outer(m, U.sum(0)))
    k = min(k, g - 1, n - 1)
    U, s, _ = svds(op, k=k, random_state=SEME)
    red = np.argsort(s)[::-1]
    return (U[:, red] * s[red]).astype(np.float32)


def pca_gosto(Z, k=K_PCA):
    """Z-vrednosti po stolpcih (omejene na ±10) in PCA; nabori z največ k stolpci ostanejo cele."""
    Z = np.array(Z, dtype=np.float32, copy=True)
    Z -= Z.mean(0)
    sd = Z.std(0)
    sd[sd == 0] = 1
    Z /= sd
    np.clip(Z, -10, 10, out=Z)
    if Z.shape[1] <= k:
        return Z
    k = min(k, Z.shape[0] - 1)
    return PCA(n_components=k, svd_solver='randomized', random_state=SEME).fit_transform(Z).astype(np.float32)


# --- stanja celic T ---------------------------------------------------------------------------------------------
def ucell(Xn, programi, geni, max_rank=UCELL_MAXRANK, kos=5000):
    """Ocene UCell: rang genov v celici (padajoče, vezi povprečno), rang nad max_rank šteje kot max_rank + 1."""
    indeks = {g: i for i, g in enumerate(geni)}
    imena, vrst, stol = [], [], []
    for ime, gs in programi.items():
        prisotni = sorted({indeks[g] for g in gs if g in indeks})
        if len(prisotni) >= 3:
            vrst += prisotni
            stol += [len(imena)] * len(prisotni)
            imena.append(ime)
    M = sparse.csr_matrix((np.ones(len(vrst)), (vrst, stol)), shape=(len(geni), len(imena)))
    nP = np.asarray(M.sum(0)).ravel()
    out = np.zeros((Xn.shape[0], len(imena)), dtype=np.float32)
    for z in range(0, Xn.shape[0], kos):
        B = Xn[z:z + kos].tocsr()
        vr = np.repeat(np.arange(B.shape[0]), np.diff(B.indptr))
        red = np.lexsort((-B.data, vr))       # po vrsticah, znotraj vrstice padajoče
        r_s, v_s, c_s = vr[red], B.data[red], B.indices[red]
        poz = np.arange(len(v_s)) - B.indptr[r_s] + 1
        nova = np.r_[True, (r_s[1:] != r_s[:-1]) | (v_s[1:] != v_s[:-1])]
        sk = np.cumsum(nova) - 1
        rang = (poz[nova] + (np.bincount(sk) - 1) / 2)[sk]
        D = sparse.csr_matrix((np.where(rang <= max_rank, max_rank + 1 - rang, 0), (r_s, c_s)), shape=B.shape)
        vsota = nP * (max_rank + 1) - (D @ M).toarray()
        out[z:z + kos] = 1 - (vsota - nP * (nP + 1) / 2) / (nP * max_rank)
    return out, imena


def celltypist_odlocitve(Xn, geni, model_ime, kos=10000):
    try:
        import celltypist  # noqa: F401
    except ImportError:
        log('nameščam celltypist')
        subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'celltypist'], check=True)
    import anndata
    import celltypist
    from celltypist import models
    if os.path.isfile(model_ime):
        model = models.Model.load(model_ime)
    else:
        models.download_models(model=[model_ime], force_update=False)
        model = models.Model.load(model_ime)
    log(f'CellTypist {celltypist.__version__}, model {model_ime}: {len(model.cell_types)} tipov, '
        f'{np.isin(model.features, geni).sum()} od {len(model.features)} genov v naših podatkih')
    deli = []
    for z in range(0, Xn.shape[0], kos):
        ad = anndata.AnnData(X=sparse.csr_matrix(Xn[z:z + kos], dtype=np.float32),
                             obs=pd.DataFrame(index=[f'c{i}' for i in range(z, min(z + kos, Xn.shape[0]))]),
                             var=pd.DataFrame(index=list(geni)))
        rez = celltypist.annotate(ad, model=model, majority_voting=False)
        deli.append(rez.decision_matrix.to_numpy(np.float32))
    opis = {k: str(v) for k, v in dict(model.description).items()} if isinstance(model.description, dict) else {}
    return np.vstack(deli), [str(c) for c in model.cell_types], opis


# --- glavni potek -----------------------------------------------------------------------------------------------
def normaliziraj(C):
    """log1p(10 000 · c / N) po celicah; redka matrika float32."""
    C = sparse.csr_matrix(C, dtype=np.float32)
    C.eliminate_zeros()
    n_umi = np.asarray(C.sum(1)).ravel()
    Xn = sparse.csr_matrix(sparse.diags((1e4 / n_umi).astype(np.float32)) @ C)
    Xn.data = np.log1p(Xn.data)
    return Xn, n_umi


def main():
    global N_NAKLJUCNIH, N_BOOT
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', default=os.environ.get('PREIZKUS_PROC', '/content/drive/MyDrive/Diploma/data/processed'))
    ap.add_argument('--izhod', default=os.environ.get('PREIZKUS_IZHOD', 'preizkus_gem_izhod'))
    ap.add_argument('--humangem', default='', help='lokalna mapa s Human-GEM.yml in genes.tsv (v2.1.1)')
    ap.add_argument('--celltypist-model', default=CELLTYPIST_MODEL, help='ime modela ali pot do datoteke .pkl')
    ap.add_argument('--brez-celltypist', action='store_true')
    ap.add_argument('--brez-vseh-celic', action='store_true', help='ne računaj podsistemov za vse celice')
    ap.add_argument('--hitro', action='store_true', help='za preizkus skripte: 2 naključna nabora, 200 bootstrapov')
    args = ap.parse_args()
    if args.hitro:
        N_NAKLJUCNIH, N_BOOT = 2, 200

    out_dir = os.path.join(args.izhod, time.strftime('%Y%m%d-%H%M%S'))
    os.makedirs(os.path.join(out_dir, 'znacilke'), exist_ok=False)
    log(f'Python {platform.python_version()} | numpy {np.__version__} | scipy {scipy.__version__} | '
        f'sklearn {sklearn.__version__} | pandas {pd.__version__}')
    log(f'Podatki: {args.podatki} | izhod: {out_dir}')
    P = args.podatki
    tcr_pkl = os.path.join(P, 'tcr_ae', 'step_50100', 'data_tcr.pkl')
    flux_pkl = [os.path.join(P, 'flux_runs', f'data_flux_seed{s}.pkl') for s in range(3)]

    # 1. izbor celic in oznaka (enako kot colab_preizkus_genov.ipynb)
    lab = beri_pkl(os.path.join(P, 'data_labels.pkl')).reset_index(drop=True)
    stevila = beri_pkl(os.path.join(P, 'df_all_tcrs.pkl')).fillna(0).values   # kri pred, kri po, tumor pred, tumor po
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
    sing = celice['ena_celica'].to_numpy()
    pregled = celice[sing].groupby('bolnik').agg(celic=('eksp', 'size'), eksp=('eksp', 'sum'))
    log(f'Izbranih celic: {len(celice)} pri {celice["bolnik"].nunique()} bolnikih; iz klonov z eno celico: '
        f'{sing.sum()}, od tega ekspandiranih {int(celice.loc[sing, "eksp"].sum())} pri '
        f'{int((pregled["eksp"] > 0).sum())} bolnikih')

    # 2. RNA: izbrane celice in zaznavnost genov v vseh celicah CD4 in CD8
    counts = sparse.csr_matrix(beri_pkl(os.path.join(P, 'data_rna_counts.pkl')))
    counts.eliminate_zeros()
    geni = np.array([str(g) for g in beri_pkl(os.path.join(P, 'gene_names.pkl'))])
    assert counts.shape == (len(lab), len(geni)), f'counts {counts.shape}, data_labels {len(lab)}, geni {len(geni)}'
    tip = lab['SubCellType'].to_numpy().astype(int)
    zaznavnost = {}
    for t, ime in [(0, 'CD4'), (1, 'CD8')]:
        vr = np.flatnonzero(tip == t)
        zaznavnost[ime] = counts[vr].getnnz(axis=0) / max(len(vr), 1)
    Xn, n_umi = normaliziraj(counts[idx])
    celice['n_umi'] = n_umi.astype(int)
    celice['n_genov'] = np.diff(Xn.indptr)
    log(f'RNA: vse celice {counts.shape}, izbrane {Xn.shape}, {Xn.nnz / Xn.shape[0]:.0f} zaznanih genov na celico')

    # 3. Human-GEM
    meta, reakcije, geni_tsv = nalozi_humangem(args.humangem)
    gem = GEM(reakcije, geni_tsv, geni)
    log(f'Human-GEM {meta.get("version")} ({meta.get("date")}): {gem.n_reakcij} reakcij, {gem.n_geni_gem} genov; '
        f'metabolnih reakcij z GPR {gem.n_reakcij_jedro}, različnih pravil {len(gem.pravila)}, '
        f'podsistemov {len(gem.poti)}; genov v pravilih {gem.n_geni_pravil}, od tega v naših podatkih {len(gem.ens)}; '
        f'vseh genov Human-GEM v naših podatkih {len(gem.metabolni_stolpci)}')

    E = gem.E(Xn)
    R, ok = gem.ras(E, gem.st)
    ohrani_s = filtriraj_pravila(R, ok)
    A_s, poti_s, npr_s = gem.matrika_poti(ohrani_s)

    prisoten = {g: bool(max(zaznavnost['CD4'][c], zaznavnost['CD8'][c]) >= PRAG_T) for g, c in gem.gen_stolpec.items()}
    T_ok = np.array([prisotno(d, prisoten) is True for d in gem.drevesa])
    for prag in (0.005, 0.01, 0.02, 0.05):
        pp = {g: bool(max(zaznavnost['CD4'][c], zaznavnost['CD8'][c]) >= prag) for g, c in gem.gen_stolpec.items()}
        n_t = sum(prisotno(d, pp) is True for d in gem.drevesa)
        log(f'  prag zaznavnosti v celicah T {prag:.3f}: {sum(pp.values())} genov prisotnih, {n_t} pravil izvedljivih')
    st_T = {g: j for g, j in gem.st.items() if prisoten.get(g)}   # odsotni izoencimi izpadejo iz pravil
    R_T, ok_T = gem.ras(E, st_T)
    ohrani_T = filtriraj_pravila(R_T, ok_T, T_ok)
    A_T, poti_T, npr_T = gem.matrika_poti(ohrani_T)
    log(f'Splošni GEM: {ohrani_s.sum()} pravil, {len(poti_s)} podsistemov | celice T: {ohrani_T.sum()} pravil, '
        f'{len(poti_T)} podsistemov')
    pd.DataFrame({'pravilo': gem.pravila, 'n_genov': [len(geni_drevesa(d)) for d in gem.drevesa],
                  'podsistemi': ['; '.join(p for p, k in gem.poti.items() if i in k) for i in range(len(gem.pravila))],
                  'delez_nenicelnih': (R != 0).mean(0), 'splosni': ohrani_s, 'izvedljivo_T': T_ok, 'T': ohrani_T}
                 ).to_csv(os.path.join(out_dir, 'gem_pravila.csv'), index=False)
    pd.concat([pd.DataFrame({'podsistem': poti_s, 'n_pravil': npr_s, 'razlicica': 'splosni'}),
               pd.DataFrame({'podsistem': poti_T, 'n_pravil': npr_T, 'razlicica': 'T'})]
              ).to_csv(os.path.join(out_dir, 'gem_podsistemi.csv'), index=False)

    # 4. podsistemi za vse celice (vhod za tretjo vejo TRIM), dva prehoda po kosih
    if not args.brez_vseh_celic:
        n = counts.shape[0]
        razl = {'splosni': (gem.st, np.flatnonzero(ohrani_s), A_s), 'T': (st_T, np.flatnonzero(ohrani_T), A_T)}
        vsota = {k: np.zeros(len(v[1])) for k, v in razl.items()}
        vsota2 = {k: np.zeros(len(v[1])) for k, v in razl.items()}
        izhod = {k: np.zeros((n, v[2].shape[1]), dtype=np.float32) for k, v in razl.items()}
        for prehod in (1, 2):
            for z in range(0, n, KOS_CELIC):
                Ek = gem.E(normaliziraj(counts[z:z + KOS_CELIC])[0])
                for k, (st, ind, A) in razl.items():
                    Rk, _ = gem.ras(Ek, st, ind)
                    if prehod == 1:
                        vsota[k] += Rk.sum(0, dtype=np.float64)
                        vsota2[k] += (Rk.astype(np.float64) ** 2).sum(0)
                    else:
                        mu = vsota[k] / n
                        sd = np.sqrt(np.maximum(vsota2[k] / n - mu ** 2, 0))
                        sd[sd == 0] = 1
                        Rz = np.zeros((Rk.shape[0], len(gem.pravila)), dtype=np.float32)
                        Rz[:, ind] = (Rk - mu) / sd
                        izhod[k][z:z + KOS_CELIC] = np.asarray((A.T @ Rz.T).T)
            log(f'Vse celice: prehod {prehod} končan')
        os.makedirs(os.path.join(out_dir, 'vse_celice'))
        for k, ime in [('splosni', 'data_gem_podsistemi'), ('T', 'data_gem_podsistemi_T')]:
            with open(os.path.join(out_dir, 'vse_celice', f'{ime}.pkl'), 'wb') as f:
                pickle.dump(izhod[k], f, protocol=4)
            pd.Series(poti_s if k == 'splosni' else poti_T).to_csv(
                os.path.join(out_dir, 'vse_celice', f'{ime}_stolpci.txt'), index=False, header=False)
            log(f'  {ime}.pkl: {izhod[k].shape}')
        del izhod
    del counts

    # 5. nabori genov (kot colab_preizkus_genov.ipynb, metabolni geni iz Human-GEM 2.1.1)
    znacilke = {}
    zaznan = Xn.getnnz(axis=0) >= MIN_CELIC_GEN
    vsi = np.flatnonzero(zaznan)
    je_met = np.isin(vsi, gem.metabolni_stolpci)
    met, nemet = vsi[je_met], vsi[~je_met]
    nabori = {'vsi_geni': vsi, 'metabolni': met, 'nemetabolni': nemet}
    povp = np.asarray(Xn[:, vsi].mean(0)).ravel()
    razred = pd.qcut(povp, 20, labels=False, duplicates='drop')
    razred_met, razred_nemet = razred[je_met], razred[~je_met]
    rng = np.random.default_rng(SEME)
    for r in range(N_NAKLJUCNIH):
        izb = []
        for k in np.unique(razred_met):
            kand = nemet[razred_nemet == k]
            izb.append(rng.choice(kand, size=min((razred_met == k).sum(), len(kand)), replace=False))
        nabori[f'nakljucni_{r}'] = np.sort(np.concatenate(izb))
    for ime, st in nabori.items():
        znacilke[ime] = pca_redko(Xn[:, st])
    log('PCA naborov genov: ' + ', '.join(f'{k} {len(v)}' for k, v in nabori.items()))

    # 6. značilke Human-GEM
    znacilke['gem_ras'] = pca_gosto(R[:, ohrani_s])
    znacilke['gem_podsistemi'] = pca_gosto(podsistemi(R, ohrani_s, A_s))
    znacilke['gem_ras_T'] = pca_gosto(R_T[:, ohrani_T])
    pod_T = podsistemi(R_T, ohrani_T, A_T)
    znacilke['gem_podsistemi_T'] = pca_gosto(pod_T)
    znacilke['gem_podsistemi_T_vsi'] = pca_gosto(pod_T, k=pod_T.shape[1])   # brez PCA, vsi podsistemi
    del R

    # glajenje: povprečje celice in sosedov istega bolnika (vse izbrane celice so kri pred zdravljenjem)
    b_vse = celice['bolnik'].to_numpy()
    vr, st_ = [], []
    for p in np.unique(b_vse):
        ip = np.flatnonzero(b_vse == p)
        kk = min(K_SOSEDOV, len(ip))
        nn = NearestNeighbors(n_neighbors=kk).fit(znacilke['vsi_geni'][ip])
        sos = nn.kneighbors(znacilke['vsi_geni'][ip], return_distance=False)
        vr.append(np.repeat(ip, kk))
        st_.append(ip[sos].ravel())
    vr, st_ = np.concatenate(vr), np.concatenate(st_)
    W = sparse.csr_matrix((np.ones(len(vr), dtype=np.float32), (vr, st_)), shape=(len(celice), len(celice)))
    W = sparse.diags(1 / np.asarray(W.sum(1)).ravel()) @ W
    Eg = np.asfortranarray(W @ E, dtype=np.float32)
    R_g, _ = gem.ras(Eg, st_T)
    znacilke['gem_podsistemi_T_glajeno'] = pca_gosto(podsistemi(R_g, ohrani_T, A_T))
    del Eg, R_g, R_T

    # kontrola strukture: geni pravil zamenjani z naključnimi nemetabolnimi geni podobnega izražanja
    povp_vsi = np.asarray(Xn.mean(0)).ravel()
    razred_vsi = np.full(len(geni), -1)
    poz = povp_vsi > 0
    razred_vsi[poz] = pd.qcut(povp_vsi[poz], 20, labels=False, duplicates='drop')
    nemet_vsi = np.setdiff1d(np.arange(len(geni)), gem.metabolni_stolpci)
    rng = np.random.default_rng(SEME + 1)
    for r in range(N_NAKLJUCNIH):
        nadomestni = np.empty_like(gem.stolpci)
        for k in np.unique(razred_vsi[gem.stolpci]):
            mesta = np.flatnonzero(razred_vsi[gem.stolpci] == k)
            kand = nemet_vsi[razred_vsi[nemet_vsi] == k]
            kand = kand if len(kand) else nemet_vsi
            nadomestni[mesta] = rng.choice(kand, size=len(mesta), replace=len(kand) < len(mesta))
        R_n, ok_n = gem.ras(gem.E(Xn, nadomestni), gem.st)
        oh_n = filtriraj_pravila(R_n, ok_n)
        A_n, poti_n, _ = gem.matrika_poti(oh_n)
        znacilke[f'gem_ras_nakljucni_{r}'] = pca_gosto(R_n[:, oh_n])
        znacilke[f'gem_podsistemi_nakljucni_{r}'] = pca_gosto(podsistemi(R_n, oh_n, A_n))
        log(f'  naključna zamenjava {r}: {oh_n.sum()} pravil, {len(poti_n)} podsistemov')
    del E
    log('Značilke Human-GEM izračunane')

    # 7. stanja celic T
    prog, imena_prog = ucell(Xn, PROGRAMI, geni)
    znacilke['programi'] = pca_gosto(prog)
    pd.DataFrame(prog, columns=imena_prog).to_csv(os.path.join(out_dir, 'znacilke', 'programi_ucell.csv.gz'),
                                                   index=False, float_format='%.4f')
    log(f'Programi UCell: {imena_prog}')
    opis_ct = {}
    if not args.brez_celltypist:
        try:
            odl, tipi, opis_ct = celltypist_odlocitve(Xn, geni, args.celltypist_model)
            znacilke['celltypist'] = pca_gosto(odl)
            pd.DataFrame(odl, columns=tipi).to_csv(os.path.join(out_dir, 'znacilke', 'celltypist_odlocitve.csv.gz'),
                                                   index=False, float_format='%.3f')
            naj = pd.Series(np.array(tipi)[odl.argmax(1)]).value_counts()
            log('CellTypist, najpogostejši tipi: ' + ', '.join(f'{k} {v}' for k, v in naj.head(8).items()))
        except Exception as napaka:   # preizkus naj teče naprej tudi brez CellTypist
            log(f'CellTypist ni uspel: {napaka!r}; nadaljujem brez njega')
    znacilke['stanja'] = np.hstack([znacilke[k] for k in ('celltypist', 'programi') if k in znacilke])

    # 8. obstoječi vhodi
    pot = os.path.join(P, 'data_rna_pca.pkl')
    if os.path.exists(pot):
        znacilke['trim_rna_pca'] = np.asarray(beri_pkl(pot), dtype=np.float32)[idx][:, :K_PCA]
    fluksi = [np.asarray(beri_pkl(p), dtype=np.float32)[idx] for p in flux_pkl if os.path.exists(p)]
    if fluksi:
        znacilke['fluksi'] = pca_gosto(np.mean(fluksi, 0))
    if os.path.exists(tcr_pkl):
        znacilke['tcr'] = pca_gosto(np.asarray(beri_pkl(tcr_pkl), dtype=np.float32)[idx])
    znacilke['cd8'] = celice[['cd8']].to_numpy(np.float32)
    znacilke['kakovost'] = np.column_stack([np.log(celice['n_umi']), np.log(celice['n_genov'])]).astype(np.float32)
    manjka = [k for k in ('trim_rna_pca', 'fluksi', 'tcr') if k not in znacilke]
    log(f'Zagonov scFEA: {len(fluksi)}' + (f'; manjka: {manjka}' if manjka else ''))

    # 9. kombinacije
    for a, c in [('stanja', 'gem_podsistemi_T'), ('vsi_geni', 'gem_podsistemi_T'), ('vsi_geni', 'stanja')]:
        znacilke[f'{a}+{c}'] = np.hstack([znacilke[a], znacilke[c]])
    for ime, Z in znacilke.items():
        assert Z.shape[0] == len(celice) and np.isfinite(Z).all(), ime
        if not re.search(r'nakljucni_\d+$', ime):
            np.save(os.path.join(out_dir, 'znacilke', f'X_{ime}.npy'), Z)
    celice.to_csv(os.path.join(out_dir, 'celice.csv'), index=False)
    log('Značilke: ' + ', '.join(f'{k} {v.shape[1]}' for k, v in znacilke.items()))

    # 10. napoved z izpuščanjem po enega bolnika
    y = celice['eksp'].to_numpy()
    b = b_vse

    def lopo(Z, maska):
        s = np.full(len(y), np.nan)
        for p in np.unique(b[maska]):
            test, ucna = maska & (b == p), maska & (b != p)
            if y[ucna].sum() == 0:
                continue
            sc = StandardScaler().fit(Z[ucna])
            m = LogisticRegression(C=C_LOGREG, class_weight='balanced', max_iter=5000).fit(sc.transform(Z[ucna]), y[ucna])
            s[test] = m.decision_function(sc.transform(Z[test]))
        return s

    def po_bolnikih(s, maska):
        vrst = []
        for p in np.unique(b[maska]):
            m = maska & (b == p)
            yp = y[m].astype(bool)
            n1, n0 = int(yp.sum()), int((~yp).sum())
            if n1 == 0 or n0 == 0 or np.isnan(s[m]).any():
                continue
            r = rankdata(s[m])
            vrst.append((p, r[yp].sum() - n1 * (n1 + 1) / 2, n1 * n0, n1, n0))
        return pd.DataFrame(vrst, columns=['bolnik', 'u', 'pari', 'n_eksp', 'n_neeksp'])

    ocene, tabele = {}, {}
    for ime, Z in znacilke.items():
        ocene[ime] = lopo(Z, sing)
        tabele[ime] = po_bolnikih(ocene[ime], sing)
    log('LOPO končan')
    imena = list(ocene)
    bolniki_eval = tabele['vsi_geni']['bolnik'].to_numpy()
    for ime, t in tabele.items():
        assert np.array_equal(t['bolnik'].to_numpy(), bolniki_eval), ime
    U = np.column_stack([tabele[i]['u'].to_numpy() for i in imena])
    Wp = tabele['vsi_geni']['pari'].to_numpy()
    rng = np.random.default_rng(SEME)
    C = rng.multinomial(len(Wp), np.full(len(Wp), 1 / len(Wp)), size=N_BOOT)   # bootstrap po bolnikih
    auc = U.sum(0) / Wp.sum()
    B = (C @ U) / (C @ Wp)[:, None]
    I = {ime: i for i, ime in enumerate(imena)}

    def vrednost(ime):   # *_povp = povprečje naključnih ponovitev
        if ime.endswith('_povp'):
            st = [I[i] for i in imena if re.fullmatch(re.escape(ime[:-5]) + r'_\d+', i)]
            return auc[st].mean(), B[:, st].mean(1)
        return auc[I[ime]], B[:, I[ime]]

    vrstice = [(ime, auc[I[ime]], B[:, I[ime]]) for ime in imena]
    for sk in ('nakljucni_povp', 'gem_ras_nakljucni_povp', 'gem_podsistemi_nakljucni_povp'):
        a, bb = vrednost(sk)
        vrstice.append((sk, a, bb))
    rez = pd.DataFrame({'znacilke': [v[0] for v in vrstice], 'auc': [v[1] for v in vrstice],
                        'boot_sp': [np.percentile(v[2], 2.5) for v in vrstice],
                        'boot_zg': [np.percentile(v[2], 97.5) for v in vrstice]})
    rez['n_stolpcev'] = [znacilke[v[0]].shape[1] if v[0] in znacilke else np.nan for v in vrstice]
    rez['n_bolnikov'] = len(Wp)
    rez['n_eksp'] = int(tabele['vsi_geni']['n_eksp'].sum())
    rez['n_celic'] = int(tabele['vsi_geni'][['n_eksp', 'n_neeksp']].sum().sum())

    pari = [('metabolni', 'nakljucni_povp'), ('metabolni', 'vsi_geni'),
            ('gem_ras', 'gem_ras_nakljucni_povp'), ('gem_podsistemi', 'gem_podsistemi_nakljucni_povp'),
            ('gem_ras_T', 'gem_ras'), ('gem_podsistemi_T', 'gem_podsistemi'),
            ('gem_podsistemi_T_glajeno', 'gem_podsistemi_T'), ('gem_podsistemi_T_vsi', 'gem_podsistemi_T'),
            ('gem_ras_T', 'vsi_geni'), ('gem_podsistemi_T', 'vsi_geni'), ('gem_ras_T', 'metabolni'),
            ('gem_ras_T', 'fluksi'), ('gem_podsistemi_T', 'fluksi'), ('gem_podsistemi_T', 'stanja'),
            ('stanja', 'vsi_geni'), ('celltypist', 'programi'),
            ('stanja+gem_podsistemi_T', 'stanja'), ('vsi_geni+gem_podsistemi_T', 'vsi_geni'),
            ('vsi_geni+stanja', 'vsi_geni'), ('fluksi', 'nakljucni_povp'), ('vsi_geni', 'trim_rna_pca'),
            ('vsi_geni', 'kakovost'), ('vsi_geni', 'cd8')]
    prim = []
    for a, c in pari:
        if (a in I or a.endswith('_povp')) and (c in I or c.endswith('_povp')):
            (aa, ab), (ca, cb) = vrednost(a), vrednost(c)
            db = ab - cb
            prim.append({'a': a, 'b': c, 'auc_a': aa, 'auc_b': ca, 'razlika': aa - ca,
                         'boot_sp': np.percentile(db, 2.5), 'boot_zg': np.percentile(db, 97.5),
                         'boot_p': min(1.0, 2 * min((db <= 0).mean(), (db >= 0).mean()))})
    df_prim = pd.DataFrame(prim)

    # 11. shranjevanje
    po_b = pd.concat([t.assign(znacilke=ime, auc=t['u'] / t['pari']) for ime, t in tabele.items()], ignore_index=True)
    rez.to_csv(os.path.join(out_dir, 'rezultati_auc.csv'), index=False)
    df_prim.to_csv(os.path.join(out_dir, 'primerjave.csv'), index=False)
    po_b.to_csv(os.path.join(out_dir, 'auc_po_bolnikih.csv'), index=False)
    pd.DataFrame(ocene).assign(vrstica=celice['vrstica']).to_csv(os.path.join(out_dir, 'ocene_lopo.csv.gz'), index=False)
    with open(os.path.join(out_dir, 'nastavitve.json'), 'w', encoding='utf-8') as f:
        json.dump({'humangem': {'verzija': HUMANGEM_VERZIJA, 'url': HUMANGEM_URL, 'sha256': HUMANGEM_SHA256,
                                'metadata': {k: str(v) for k, v in meta.items()}},
                   'K_PCA': K_PCA, 'N_NAKLJUCNIH': N_NAKLJUCNIH, 'MIN_CELIC_GEN': MIN_CELIC_GEN,
                   'MIN_DELEZ_PRAVILO': MIN_DELEZ_PRAVILO, 'MIN_PRAVIL_POT': MIN_PRAVIL_POT, 'PRAG_T': PRAG_T,
                   'K_SOSEDOV': K_SOSEDOV, 'UCELL_MAXRANK': UCELL_MAXRANK, 'C_LOGREG': C_LOGREG, 'N_BOOT': N_BOOT,
                   'SEME': SEME, 'programi': PROGRAMI, 'celltypist': {'model': args.celltypist_model, **opis_ct},
                   'zagonov_scfea': len(fluksi), 'manjka': manjka,
                   'gem': {'pravil_splosni': int(ohrani_s.sum()), 'podsistemov_splosni': len(poti_s),
                           'pravil_T': int(ohrani_T.sum()), 'podsistemov_T': len(poti_T)},
                   'geni': {k: int(len(v)) for k, v in nabori.items()},
                   'verzije': {'python': platform.python_version(), 'numpy': np.__version__, 'scipy': scipy.__version__,
                               'sklearn': sklearn.__version__, 'pandas': pd.__version__}},
                  f, indent=2, ensure_ascii=False)
    with pd.option_context('display.width', 200, 'display.max_rows', 200):
        print(rez.round(3).to_string(index=False))
        print(df_prim.round(3).to_string(index=False))
    log(f'Shranjeno v {out_dir}')


if __name__ == '__main__':
    main()
