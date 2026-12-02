#!/usr/bin/env python3
"""Korak 2 načrta »ali tretja veja izboljša napoved RNA« v enem zagonu: vhod GEM, 6 učenj TRIM rna_gem_tcr, ocena.

Za runtime Colab z GPU, odprt v brskalniku, s priklopljenim Drive. Potek:
  1. vhod GEM: ocene podsistemov Human-GEM za celice T (69 930 × 106) izračuna znova iz data_rna_counts.pkl s
     funkcijami iz preizkus_gem.py (korak 4, različica T) in preveri, da se ujema z datoteko iz preizkusa
     2026-11-29 (vse_celice/data_gem_podsistemi_T.pkl)
  2. učenje s trim_gem.py: bolnika 23 in 24 × semena 0–2, po --vzporedno hkrati, lokalno v /content/gem/runs;
     končan zagon prekopira na Drive v runs/P{p}/seed{s}/rna_gem_tcr (zraven obstoječih rna_tcr in rna_flux_tcr)
  3. ocena z napoved_rna.py za rna_tcr, rna_flux_tcr in rna_gem_tcr; rezultati na Drive v gem_korak2/<čas>/ocena
Potek se sproti zapisuje tudi v gem_korak2/<čas>/dnevnik.txt na Drive. Ponoven zagon preskoči zagone, ki so na
Drive že končani (model.pth in preds.npz). Obstoječih datotek na Drive ne spreminja.

Celica v Colabu (runtime z GPU, npr. L4):
  from google.colab import drive
  drive.mount('/content/drive')
  !git clone -q -b claude/project-thread-jity8s https://github.com/azi-kos/TRIM-Flux /content/TRIM-Flux
  !pip -q install 'pandas>=2.3,<3'
  !python /content/TRIM-Flux/diploma/skripte/gem_colab.py
"""
import argparse
import hashlib
import os
import pickle
import re
import shutil
import subprocess
import sys
import time

import numpy as np

SKRIPTE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(SKRIPTE))
sys.path.insert(0, SKRIPTE)

VHOD = ['data_labels.pkl', 'data_rna_pca.pkl', 'df_all_tcrs.pkl', 'gene_names.pkl', 'rna_pca.pkl',
        os.path.join('tcr_ae', 'step_50100', 'data_tcr.pkl')]
VEJA = 'rna_gem_tcr'
# vse_celice/data_gem_podsistemi_T.pkl iz preizkusa 2026-11-29 (preizkus_gem.py na Colab CPU)
GEM_REF = dict(oblika=(69930, 106), md5='314696590e2839f1edb4f7ca72620323',
               md5_stolpci='2e51b5e715f8a93430eb2149ec41502c', vsota_kv=1503190.3380042568,
               vsota_abs=2480564.51523042)
DNEVNIK = None


def log(*a):
    s = time.strftime('%H:%M:%S ') + ' '.join(str(x) for x in a)
    print(s, flush=True)
    zapisi(s)


def zapisi(s):
    if DNEVNIK:
        try:
            with open(DNEVNIK, 'a') as f:
                f.write(s + '\n')
        except OSError as e:   # Drive občasno ni dosegljiv; potek se nadaljuje
            print('(zapis v dnevnik na Drive ni uspel:', e, ')', flush=True)


# --- 1. vhod GEM ------------------------------------------------------------------------------------------------
def izracunaj_gem(podatki, humangem=''):
    """Korak 4 iz preizkus_gem.py, samo različica T (splošna različica na T ne vpliva)."""
    import preizkus_gem as pg
    from scipy import sparse
    lab = pg.beri_pkl(os.path.join(podatki, 'data_labels.pkl')).reset_index(drop=True)
    kri = lab['Tissue'] == 0
    bolniki_po = set(lab.loc[kri & (lab['Treatment Stage'] == 1), 'Patient'])
    izbor = kri & (lab['Treatment Stage'] == 0) & lab['Patient'].isin(bolniki_po) & (lab['CDR3(Beta1)'] != -1)
    idx = np.flatnonzero(izbor.to_numpy())
    t = time.time()
    counts = sparse.csr_matrix(pg.beri_pkl(os.path.join(podatki, 'data_rna_counts.pkl')))
    counts.eliminate_zeros()
    geni = np.array([str(g) for g in pg.beri_pkl(os.path.join(podatki, 'gene_names.pkl'))])
    assert counts.shape == (len(lab), len(geni)), f'counts {counts.shape}, data_labels {len(lab)}, geni {len(geni)}'
    log(f'GEM: števci {counts.shape} prebrani v {time.time() - t:.0f} s, izbranih celic {len(idx)}')
    tip = lab['SubCellType'].to_numpy().astype(int)
    zaznavnost = {}
    for t_, ime in [(0, 'CD4'), (1, 'CD8')]:
        vr = np.flatnonzero(tip == t_)
        zaznavnost[ime] = counts[vr].getnnz(axis=0) / max(len(vr), 1)
    Xn, _ = pg.normaliziraj(counts[idx])

    meta, reakcije, geni_tsv = pg.nalozi_humangem(humangem)
    gem = pg.GEM(reakcije, geni_tsv, geni)
    E = gem.E(Xn)
    prisoten = {g: bool(max(zaznavnost['CD4'][c], zaznavnost['CD8'][c]) >= pg.PRAG_T)
                for g, c in gem.gen_stolpec.items()}
    T_ok = np.array([pg.prisotno(d, prisoten) is True for d in gem.drevesa])
    st_T = {g: j for g, j in gem.st.items() if prisoten.get(g)}
    R_T, ok_T = gem.ras(E, st_T)
    ohrani_T = pg.filtriraj_pravila(R_T, ok_T, T_ok)
    A_T, poti_T, _ = gem.matrika_poti(ohrani_T)
    log(f'GEM: Human-GEM {meta.get("version")}, celice T: {ohrani_T.sum()} pravil, {len(poti_T)} podsistemov')

    n, ind = counts.shape[0], np.flatnonzero(ohrani_T)
    vsota, vsota2 = np.zeros(len(ind)), np.zeros(len(ind))
    X = np.zeros((n, A_T.shape[1]), dtype=np.float32)
    for prehod in (1, 2):
        for z in range(0, n, pg.KOS_CELIC):
            Ek = gem.E(pg.normaliziraj(counts[z:z + pg.KOS_CELIC])[0])
            Rk, _ = gem.ras(Ek, st_T, ind)
            if prehod == 1:
                vsota += Rk.sum(0, dtype=np.float64)
                vsota2 += (Rk.astype(np.float64) ** 2).sum(0)
            else:
                mu = vsota / n
                sd = np.sqrt(np.maximum(vsota2 / n - mu ** 2, 0))
                sd[sd == 0] = 1
                Rz = np.zeros((Rk.shape[0], len(gem.pravila)), dtype=np.float32)
                Rz[:, ind] = (Rk - mu) / sd
                X[z:z + pg.KOS_CELIC] = np.asarray((A_T.T @ Rz.T).T)
    return X, [str(p) for p in poti_T]


def preveri_gem(X, stolpci):
    md5_s = hashlib.md5('\n'.join(stolpci).encode()).hexdigest()
    if X.shape != GEM_REF['oblika'] or md5_s != GEM_REF['md5_stolpci']:
        raise SystemExit(f'Vhod GEM se ne ujema s preizkusom 2026-11-29: oblika {X.shape}, stolpci {md5_s}')
    if hashlib.md5(np.ascontiguousarray(X).tobytes()).hexdigest() == GEM_REF['md5']:
        return 'enak do bita'
    kv, ab = float((X.astype(np.float64) ** 2).sum()), float(np.abs(X).sum(dtype=np.float64))
    r = max(abs(kv / GEM_REF['vsota_kv'] - 1), abs(ab / GEM_REF['vsota_abs'] - 1))
    if not r < 1e-5:
        raise SystemExit(f'Vhod GEM se ne ujema s preizkusom 2026-11-29 (relativna razlika vsot {r:.2e})')
    return f'enak do zaokrožitve (relativna razlika vsot {r:.1e})'


# --- 2. učenje --------------------------------------------------------------------------------------------------
def koncan(pot):
    return all(os.path.exists(os.path.join(pot, f)) for f in ('model.pth', 'preds.npz'))


def kopiraj(lok, cilj):
    """Na Drive brez vmesnega stanja; preds.npz zadnji, da njegov obstoj pomeni končano kopijo."""
    os.makedirs(cilj, exist_ok=True)
    imena = sorted(f for f in os.listdir(lok) if f != 'vmesno.pt')
    for ime in sorted(imena, key=lambda f: f == 'preds.npz'):
        shutil.copyfile(os.path.join(lok, ime), os.path.join(cilj, ime))


def zadnji_korak(pot):
    zadnji = None
    try:
        with open(pot, errors='replace') as f:
            for v in f:
                m = re.search(r'(\d+): avg loss: ([\d.]+|nan)', v)
                if m:
                    zadnji = (int(m.group(1)), m.group(2))
    except OSError:
        pass
    return zadnji


def uci_vse(a, opravila, podatki, gem_pkl, runs, drive_runs, n_korakov):
    logi = os.path.join(a.lokalno, 'logi')
    os.makedirs(logi, exist_ok=True)
    env = dict(os.environ)
    env['OMP_NUM_THREADS'] = env['MKL_NUM_THREADS'] = str(max(1, (os.cpu_count() or 2) // a.vzporedno))
    cakajo, tecejo, poskusi, neuspeli, porocilo = list(opravila), [], {}, [], time.time()
    while cakajo or tecejo:
        while cakajo and len(tecejo) < a.vzporedno:
            p, s = cakajo.pop(0)
            poskusi[(p, s)] = poskusi.get((p, s), 0) + 1
            lp = os.path.join(logi, f'P{p}_s{s}_{poskusi[(p, s)]}.log')
            f = open(lp, 'w')
            u = [sys.executable, os.path.join(SKRIPTE, 'trim_gem.py'), '--podatki', podatki, '--tretja', gem_pkl,
                 '--bolnik', str(p), '--seme', str(s), '--izhod', runs, '--nadaljuj'] + a.dodatno.split()
            tecejo.append(dict(p=p, s=s, f=f, lp=lp, t=time.time(),
                               proc=subprocess.Popen(u, stdout=f, stderr=subprocess.STDOUT, env=env)))
            log(f'začetek P{p} seme {s} (poskus {poskusi[(p, s)]})')
        time.sleep(a.premor)
        for o in list(tecejo):
            if o['proc'].poll() is None:
                continue
            o['f'].close()
            tecejo.remove(o)
            p, s = o['p'], o['s']
            with open(o['lp'], errors='replace') as f:
                rep = f.read().splitlines()[-3:]
            ok = o['proc'].returncode == 0 and any('KONEC' in v for v in rep)
            log(f'konec P{p} seme {s}: {"ok" if ok else "NAPAKA"} ({(time.time() - o["t"]) / 60:.0f} min) | '
                f'{rep[-1] if rep else ""}')
            if ok:
                cilj = os.path.join(drive_runs, f'P{p}', f'seed{s}', VEJA)
                kopiraj(os.path.join(runs, f'P{p}', f'seed{s}', VEJA), cilj)
                log(f'  prekopirano na Drive: {cilj}')
            elif poskusi[(p, s)] < 2:
                cakajo.append((p, s))
            else:
                neuspeli.append((p, s))
        if tecejo and time.time() - porocilo >= a.porocilo * 60:
            porocilo = time.time()
            deli = []
            for o in tecejo:
                z = zadnji_korak(o['lp'])
                if z is None:
                    deli.append(f'P{o["p"]} s{o["s"]}: priprava')
                    continue
                min_ = (time.time() - o['t']) / 60
                deli.append(f'P{o["p"]} s{o["s"]}: korak {z[0]}/{n_korakov}, izguba {z[1]}, '
                            f'še ~{min_ * (n_korakov - z[0]) / max(z[0], 1):.0f} min')
            log('stanje | ' + ' | '.join(deli) + f' | čaka še {len(cakajo)}')
    return neuspeli


# --- glavni program ---------------------------------------------------------------------------------------------
def main():
    global DNEVNIK
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--drive', default='/content/drive/MyDrive/Diploma')
    ap.add_argument('--podatki', default=None, help='privzeto <drive>/data/processed')
    ap.add_argument('--zagoni', default=None, help='privzeto <podatki>/runs')
    ap.add_argument('--porocilo-mapa', default=None, help='privzeto <podatki>/gem_korak2')
    ap.add_argument('--lokalno', default='/content/gem')
    ap.add_argument('--gem', default='', help='obstoječ pkl z vhodom GEM (namesto izračuna)')
    ap.add_argument('--humangem', default='', help='lokalna mapa s Human-GEM.yml in genes.tsv (v2.1.1)')
    ap.add_argument('--bolniki', type=int, nargs='+', default=[23, 24])
    ap.add_argument('--semena', type=int, nargs='+', default=[0, 1, 2])
    ap.add_argument('--pari', nargs='+', default=None, metavar='P:S',
                    help='samo ti zagoni (npr. 23:0 24:2), namesto vseh kombinacij --bolniki × --semena')
    ap.add_argument('--brez-ocene', action='store_true', help='samo učenje, brez napoved_rna.py')
    ap.add_argument('--vzporedno', type=int, default=3)
    ap.add_argument('--dodatno', default='', help='dodatni argumenti za trim_gem.py (samo za preizkus)')
    ap.add_argument('--ocena-dodatno', default='', help='dodatni argumenti za napoved_rna.py (samo za preizkus)')
    ap.add_argument('--premor', type=float, default=20, help='sekund med pregledi procesov')
    ap.add_argument('--porocilo', type=float, default=10, help='minut med izpisi stanja')
    a = ap.parse_args()
    podatki_drive = a.podatki or os.path.join(a.drive, 'data', 'processed')
    drive_runs = a.zagoni or os.path.join(podatki_drive, 'runs')
    for pot in (podatki_drive, drive_runs):
        if not os.path.isdir(pot):
            raise SystemExit(f'Ni mape {pot}. Je Drive priklopljen (drive.mount) in je pot prava (--drive)?')
    mapa = os.path.join(a.porocilo_mapa or os.path.join(podatki_drive, 'gem_korak2'), time.strftime('%Y%m%d-%H%M%S'))
    os.makedirs(mapa)
    DNEVNIK = os.path.join(mapa, 'dnevnik.txt')
    t0 = time.time()

    import torch
    cpu = '--naprava' in a.dodatno
    log(f'Poročilo na Drive: {mapa}')
    log(f'Python {sys.version.split()[0]}, torch {torch.__version__}, GPU '
        f'{torch.cuda.get_device_name(0) if torch.cuda.is_available() else "ni"}, CPU {os.cpu_count()}')
    if not cpu and not torch.cuda.is_available():
        raise SystemExit('Runtime nima GPU: v Colabu izberi Runtime → Change runtime type → L4 (ali A100) in '
                         'zaženi celico znova.')
    try:
        commit = subprocess.run(['git', '-C', REPO, 'rev-parse', '--short', 'HEAD'], capture_output=True,
                                text=True).stdout.strip()
    except OSError:
        commit = '?'
    log(f'Skripte iz {REPO} (commit {commit or "?"})')

    # vhodne datoteke lokalno (hitrejše branje za več hkratnih procesov)
    podatki = os.path.join(a.lokalno, 'podatki')
    for ime in VHOD:
        izv, cilj = os.path.join(podatki_drive, ime), os.path.join(podatki, ime)
        if os.path.exists(izv) and not os.path.exists(cilj):
            os.makedirs(os.path.dirname(cilj), exist_ok=True)
            shutil.copyfile(izv, cilj)
    log('Vhod lokalno:', ', '.join(f'{ime} {os.path.getsize(os.path.join(podatki, ime)) / 1e6:.0f} MB'
                                   for ime in VHOD if os.path.exists(os.path.join(podatki, ime))))

    # 1. vhod GEM
    gem_pkl = os.path.join(podatki, 'data_gem_podsistemi_T.pkl')
    if a.gem:
        shutil.copyfile(a.gem, gem_pkl)
        log(f'Vhod GEM iz {a.gem} (brez preverbe)')
    elif not os.path.exists(gem_pkl):
        t = time.time()
        X, stolpci = izracunaj_gem(podatki_drive, a.humangem)
        ujemanje = preveri_gem(X, stolpci)
        with open(gem_pkl, 'wb') as f:
            pickle.dump(X, f, protocol=4)
        with open(os.path.join(mapa, 'data_gem_podsistemi_T_stolpci.txt'), 'w') as f:
            f.write('\n'.join(stolpci) + '\n')
        log(f'Vhod GEM {X.shape} izračunan v {time.time() - t:.0f} s, s preizkusom 2026-11-29 {ujemanje}')

    # 2. učenje
    opravila = ([tuple(map(int, x.split(':'))) for x in a.pari] if a.pari
                else [(p, s) for p in a.bolniki for s in a.semena])
    narejeni = [(p, s) for p, s in opravila if koncan(os.path.join(drive_runs, f'P{p}', f'seed{s}', VEJA))]
    if narejeni:
        log('Na Drive že končani (preskočim):', ', '.join(f'P{p} s{s}' for p, s in narejeni))
    opravila = [o for o in opravila if o not in narejeni]
    m = re.search(r'--koraki\s+(\d+)', a.dodatno)
    n_korakov = int(m.group(1)) if m else 20000
    if opravila:
        log(f'Učenje {VEJA}: {len(opravila)} zagonov, po {a.vzporedno} hkrati')
        neuspeli = uci_vse(a, opravila, podatki, gem_pkl, os.path.join(a.lokalno, 'runs'), drive_runs, n_korakov)
        if neuspeli:
            log('NAPAKA: neuspeli zagoni', neuspeli, '- podrobnosti v', os.path.join(a.lokalno, 'logi'))
            for p, s in neuspeli:
                for f in sorted(os.listdir(os.path.join(a.lokalno, 'logi'))):
                    if f.startswith(f'P{p}_s{s}_'):
                        shutil.copyfile(os.path.join(a.lokalno, 'logi', f), os.path.join(mapa, f))
            raise SystemExit(1)
        log(f'Učenje končano v {(time.time() - t0) / 60:.0f} min')

    if a.brez_ocene:
        log(f'VSE KONČANO (brez ocene) v {(time.time() - t0) / 60:.0f} min')
        return

    # 3. ocena napovedi RNA (in ponovljen AUC ekspanzije)
    u = [sys.executable, os.path.join(SKRIPTE, 'napoved_rna.py'), '--podatki', podatki, '--zagoni', drive_runs,
         '--logi', os.path.join(REPO, 'results', 'logs', 'logs'), '--izhod', os.path.join(mapa, 'ocena'),
         '--bolniki', *map(str, a.bolniki), '--semena', *map(str, a.semena),
         '--razlicice', 'rna_tcr', 'rna_flux_tcr', VEJA] + a.ocena_dodatno.split()
    log('Ocena:', ' '.join(u[1:]))
    sodbe = []
    with subprocess.Popen(u, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1) as proc:
        for v in proc.stdout:
            v = v.rstrip('\n')
            print(v, flush=True)
            zapisi(v)
            if 'SODBA' in v:
                sodbe.append(v)
    if proc.returncode != 0:
        log(f'NAPAKA: ocena se je končala s kodo {proc.returncode}')
        raise SystemExit(1)
    log(f'VSE KONČANO v {(time.time() - t0) / 60:.0f} min. Rezultati: {mapa}')
    for v in sodbe:
        log(' ', v.strip())


if __name__ == '__main__':
    main()
