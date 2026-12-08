#!/usr/bin/env python3
"""Gonilnik v runtimeu Colab za ablacijo »samo TCR«: prenos, merjenje hitrosti, učenje trim_tcr.py in ocena.

  python tcr_colab.py prenos                    # podatki in obstoječi zagoni z Drive (gdown, ID-ji v
                                                # /content/drive_ids.json, ki ga naložimo prek proxyja)
  python tcr_colab.py hitrost N KORAKOV         # N hkratnih učenj (P24, semena 0..N-1), ms na korak
  python tcr_colab.py uci VZPOREDNO P:S ...     # zagoni trim_tcr.py (npr. 23:0 24:1), največ VZPOREDNO hkrati;
                                                # ob napaki enkrat znova z --nadaljuj
  python tcr_colab.py ocena [PONOVITVE [RAZL…]] # ekspanzija_mc.py (privzeto rna_tcr, rna_flux_tcr, flux_tcr, tcr);
                                                # zagone, ki se še učijo (vmesno.pt), preskoči
  python tcr_colab.py vrsta VZPOREDNO [P:S ...] # kot uci, a vrsto bere iz /content/tcr/vrsta.txt (lahko jo
                                                # med delom spremenimo, npr. ko zagone prestavimo drugam)
  python tcr_colab.py vse VZPOREDNO             # uci 23:0 … 24:2 in nato ocena
Kratko stanje sproti piše v /content/tcr/stanje.txt, podrobnosti so v dnevnikih zagonov in /content/tcr/logi/.
"""
import json
import os
import re
import subprocess
import sys
import time

KOREN = os.environ.get('TCR_KOREN', '/content')
POD = f'{KOREN}/podatki'
ZAGONI = f'{KOREN}/zagoni'
TCR = f'{KOREN}/tcr'
RUNS = f'{TCR}/runs'
LOGI = f'{TCR}/logi'
SKRIPTE = os.path.dirname(os.path.abspath(__file__))
DODATNO = os.environ.get('TCR_DODATNO', '').split()     # samo za preizkus (npr. --majhen --naprava cpu)
VSI = ['23:0', '23:1', '23:2', '24:0', '24:1', '24:2']


def stanje(s):
    vr = time.strftime('%H:%M:%S ') + s
    print(vr, flush=True)
    os.makedirs(TCR, exist_ok=True)
    with open(f'{TCR}/stanje.txt', 'a') as f:
        f.write(vr + '\n')


def prenos():
    import gdown
    ids = json.load(open(f'{KOREN}/drive_ids.json'))
    t0 = time.time()
    for k, fid in sorted(ids.items()):
        if not (k.startswith('podatki/') or re.match(r'zagoni/P2[34]/seed[012]/(rna_tcr|rna_flux_tcr|flux_tcr)/'
                                                     r'(model\.pth|preds\.npz)$', k)):
            continue
        pot = f'{KOREN}/{k}'
        if os.path.exists(pot):
            continue
        os.makedirs(os.path.dirname(pot), exist_ok=True)
        for poskus in range(3):
            try:
                gdown.download(id=fid, output=pot + '.tmp', quiet=True)
                os.replace(pot + '.tmp', pot)
                break
            except Exception as e:   # občasne napake Drive: poskusi znova
                print('prenos', k, 'ni uspel:', e, flush=True)
                time.sleep(10)
        print(k, os.path.getsize(pot) if os.path.exists(pot) else 'MANJKA', flush=True)
    stanje(f'prenos končan v {time.time() - t0:.0f} s')


def ukaz(p, s, koraki=None, nadaljuj=True, brez_napovedi=False, izhod=RUNS):
    u = [sys.executable, f'{SKRIPTE}/trim_tcr.py', '--podatki', POD, '--bolnik', str(p), '--seme', str(s),
         '--izhod', izhod] + DODATNO
    if koraki is not None:
        u += ['--koraki', str(koraki), '--vmesno', '0']
    if nadaljuj:
        u += ['--nadaljuj']
    if brez_napovedi:
        u += ['--brez-napovedi']
    return u


def okolje(n_proc):
    e = dict(os.environ)
    e['OMP_NUM_THREADS'] = e['MKL_NUM_THREADS'] = str(max(1, (os.cpu_count() or 2) // n_proc))
    return e


def hitrost(n_proc, koraki):
    os.makedirs(LOGI, exist_ok=True)
    pr = []
    for i in range(n_proc):
        log = open(f'{LOGI}/hitrost_{n_proc}_{i}.log', 'w')
        pr.append((subprocess.Popen(ukaz(24, i, koraki - 1, nadaljuj=False, brez_napovedi=True,
                                         izhod=f'{TCR}/hitrost_{n_proc}'), stdout=log, stderr=subprocess.STDOUT,
                                    env=okolje(n_proc)), log, i))
    t = time.time()
    for p, log, _ in pr:
        p.wait()
        log.close()
    skupaj = time.time() - t
    ms = []
    for _, _, i in pr:
        vrstice = open(f'{LOGI}/hitrost_{n_proc}_{i}.log').read().splitlines()
        casi = [float(m.group(1)) for v in vrstice if (m := re.search(r'avg loss: [\d.]+ \(([\d.]+) s\)', v))]
        ms.append(1000 * sum(casi[1:]) / (100 * len(casi[1:])) if len(casi) > 1 else float('nan'))
        konec = [v for v in vrstice if 'Učenje končano' in v or 'Error' in v or 'Traceback' in v]
        print(f'proces {i}: {ms[-1]:.0f} ms na korak | {konec[-1] if konec else vrstice[-1:]}', flush=True)
    os.system('nvidia-smi --query-gpu=name,memory.used,memory.total,utilization.gpu --format=csv,noheader')
    stanje(f'hitrost: {n_proc} procesov, {koraki} korakov v {skupaj:.0f} s, ms na korak {[round(m, 0) for m in ms]}, '
           f'pretok {n_proc * 1000 / max(sum(ms) / len(ms), 1e-9):.2f} korakov/s')


def uci(vzporedno, opravila):
    os.makedirs(LOGI, exist_ok=True)
    cakajo = [tuple(map(int, o.split(':'))) for o in opravila]
    tecejo, poskusi, t0 = [], {}, time.time()
    while cakajo or tecejo:
        while cakajo and len(tecejo) < vzporedno:
            p, s = cakajo.pop(0)
            koncan = os.path.exists(f'{RUNS}/P{p}/seed{s}/tcr/preds.npz') and \
                not os.path.exists(f'{RUNS}/P{p}/seed{s}/tcr/vmesno.pt')
            if koncan:
                stanje(f'P{p} seme {s}: že končan, preskočim')
                continue
            poskusi[(p, s)] = poskusi.get((p, s), 0) + 1
            log = open(f'{LOGI}/P{p}_s{s}_{poskusi[(p, s)]}.log', 'w')
            tecejo.append((subprocess.Popen(ukaz(p, s), stdout=log, stderr=subprocess.STDOUT, env=okolje(vzporedno)),
                           log, p, s, time.time()))
            stanje(f'začetek P{p} seme {s} (poskus {poskusi[(p, s)]})')
        time.sleep(20)
        for opr in list(tecejo):
            proc, log, p, s, tz = opr
            if proc.poll() is None:
                continue
            log.close()
            tecejo.remove(opr)
            rep = open(log.name).read().splitlines()[-3:]
            ok = proc.returncode == 0 and any('KONEC' in v for v in rep)
            stanje(f'konec P{p} seme {s}: {"ok" if ok else "NAPAKA"} ({(time.time() - tz) / 60:.1f} min) | '
                   f'{rep[-1][:200] if rep else ""}')
            if not ok and poskusi[(p, s)] < 2:
                cakajo.append((p, s))
    stanje(f'UČENJE KONČANO v {(time.time() - t0) / 60:.1f} min')


def vrsta(vzporedno, zacetna=None):
    """Kot uci, a opravila bere iz /content/tcr/vrsta.txt (vrstica »P:S«) vsakič, ko je prosto mesto.

    Datoteko lahko med delom spremenimo (prek proxyja), npr. odstranimo zagone, ki smo jih prestavili na drug
    runtime. Gonilnik konča, ko v vrsti ni več nezačetih zagonov in nobeden ne teče.
    """
    os.makedirs(LOGI, exist_ok=True)
    f_vrsta = f'{TCR}/vrsta.txt'
    if zacetna:
        with open(f_vrsta, 'w') as f:
            f.write('\n'.join(zacetna) + '\n')
    tecejo, poskusi, uspesni, t0 = [], {}, set(), time.time()

    def naslednji():
        try:
            vrstice = [v.strip() for v in open(f_vrsta) if v.strip()]
        except OSError:
            return None
        for v in vrstice:
            p, s = map(int, v.split(':'))
            if (p, s) in [(t[2], t[3]) for t in tecejo] or poskusi.get((p, s), 0) >= 2:
                continue
            koncan = os.path.exists(f'{RUNS}/P{p}/seed{s}/tcr/preds.npz') and \
                not os.path.exists(f'{RUNS}/P{p}/seed{s}/tcr/vmesno.pt')
            if koncan or (p, s) in uspesni:
                continue
            return p, s
        return None

    while True:
        while len(tecejo) < vzporedno:
            n = naslednji()
            if n is None:
                break
            p, s = n
            poskusi[(p, s)] = poskusi.get((p, s), 0) + 1
            log = open(f'{LOGI}/P{p}_s{s}_{poskusi[(p, s)]}.log', 'w')
            tecejo.append((subprocess.Popen(ukaz(p, s), stdout=log, stderr=subprocess.STDOUT, env=okolje(vzporedno)),
                           log, p, s, time.time()))
            stanje(f'začetek P{p} seme {s} (poskus {poskusi[(p, s)]})')
        if not tecejo:
            break
        time.sleep(20)
        for opr in list(tecejo):
            proc, log, p, s, tz = opr
            if proc.poll() is None:
                continue
            log.close()
            tecejo.remove(opr)
            rep = open(log.name).read().splitlines()[-3:]
            ok = proc.returncode == 0 and any('KONEC' in v for v in rep)
            if ok:
                uspesni.add((p, s))
            stanje(f'konec P{p} seme {s}: {"ok" if ok else "NAPAKA"} ({(time.time() - tz) / 60:.1f} min) | '
                   f'{rep[-1][:200] if rep else ""}')
    stanje(f'VRSTA KONČANA v {(time.time() - t0) / 60:.1f} min')


def ocena(ponovitve=10, razlicice=('rna_tcr', 'rna_flux_tcr', 'flux_tcr', 'tcr')):
    u = [sys.executable, f'{SKRIPTE}/ekspanzija_mc.py', '--podatki', POD, '--zagoni', ZAGONI, RUNS,
         '--razlicice', *razlicice, '--ponovitve', str(ponovitve),
         '--izhod', f'{TCR}/ocena', '--logi', f'{SKRIPTE}/../../results/logs/logs', '--preskoci-obstojece']
    if '--naprava' in DODATNO:
        u += ['--naprava', DODATNO[DODATNO.index('--naprava') + 1]]
    stanje('ocena: ' + ' '.join(u[1:]))
    with open(f'{LOGI}/ocena.log', 'a') as log:
        koda = subprocess.call(u, stdout=log, stderr=subprocess.STDOUT)
    stanje(f'OCENA KONČANA (koda {koda})')


if __name__ == '__main__':
    os.makedirs(LOGI, exist_ok=True)
    ukaz_ = sys.argv[1]
    if ukaz_ == 'prenos':
        prenos()
    elif ukaz_ == 'hitrost':
        hitrost(int(sys.argv[2]), int(sys.argv[3]))
    elif ukaz_ == 'uci':
        uci(int(sys.argv[2]), sys.argv[3:])
    elif ukaz_ == 'ocena':        # ocena [PONOVITVE [RAZLIČICA ...]]
        ocena(int(sys.argv[2]) if len(sys.argv) > 2 else 10, *([sys.argv[3:]] if len(sys.argv) > 3 else []))
    elif ukaz_ == 'vrsta':        # vrsta VZPOREDNO [P:S ...] (brez P:S uporabi obstoječo vrsta.txt)
        vrsta(int(sys.argv[2]), sys.argv[3:] or None)
    elif ukaz_ == 'vse':
        uci(int(sys.argv[2]), VSI)
        ocena()
        stanje('VSE KONČANO')
    else:
        raise SystemExit(__doc__)
