"""Raven klonov: izhodišče »regresija k povprečju« in razstavitev specifičnosti različic TRIM.

Dopolnilo k napoved_rna.py (korak 2, veja GEM). Pri P23 ima veja GEM pozitivno specifičnost na ravni klonov
(kosinus odklonov klonov od povprečnega premika), rna_tcr pa negativno. Skripta preveri, ali je to več kot
regresija k povprečju: kloni z netipičnimi celicami BB (pogosto ena sama celica) se po zdravljenju v povprečju
vrnejo proti povprečju bolnika že zaradi šuma vzorčenja.

Izhodišče (uporablja samo vhod BB izpuščenega bolnika in učne bolnike):
    Δ̂_c = δ_učni + a · (μ_BB − x̄_BB,c)
δ_učni je povprečni premik kri pred → po učnih bolnikov (kot izhodišče »povprečni premik«), μ_BB povprečje vseh
celic BB bolnika, x̄_BB,c povprečje celic BB klona. Specifičnost izhodišča je neodvisna od a > 0, E_klon ni.

Za vsak zagon iz napovedi/*.npz (izhod napoved_rna.py) izračuna še:
  - kosinus med odkloni klonov zagona in smerjo regresije (μ_BB − x̄_BB,c), oba centrirana po klonih,
  - specifičnost ostanka: odklonom odšteje komponento v smeri regresije (en skupni koeficient β po najmanjših
    kvadratih) in izračuna kosinus ostanka z resničnimi odkloni.
Intervali so 95-% bootstrap po klonih z istimi ponovitvami kot v napoved_rna.py.

Zagon (Colab, v isti mapi kot napoved_rna.py, po njegovem zagonu):
  python napoved_rna_regresija.py --podatki /content/gem/podatki --napovedi <izhod>/napovedi --izhod regresija.json
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import napoved_rna as nr  # noqa: E402


def centriraj(x):
    return x - x.mean(0)


def kosinus(a, b):
    den = np.sqrt((a ** 2).sum() * (b ** 2).sum())
    return float((a * b).sum() / den) if den > 0 else float('nan')


def razstavi(a, r, b):
    """Kosinus odklonov a s smerjo r, koeficient β in specifičnost ostanka a − β r (vse centrirano po klonih)."""
    ac, rc, bc = centriraj(a), centriraj(r), centriraj(b)
    beta = float((ac * rc).sum() / (rc ** 2).sum())
    return kosinus(ac, rc), beta, kosinus(ac - beta * rc, bc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--podatki', required=True)
    ap.add_argument('--napovedi', required=True)
    ap.add_argument('--izhod', required=True)
    ap.add_argument('--bolnik', type=int, default=23)
    ap.add_argument('--razlicice', nargs='+', default=['rna_tcr', 'rna_flux_tcr', 'rna_gem_tcr'])
    ap.add_argument('--semena', type=int, nargs='+', default=[0, 1, 2])
    ap.add_argument('--a', type=float, nargs='+', default=[1.0, 0.5, 0.25])
    args = ap.parse_args()
    t0 = time.time()

    P = nr.nalozi_podatke(args.podatki)
    B = nr.pripravi_bolnika(P, args.bolnik, nr.N_BOOT)
    if B['kloni'] is None:
        raise SystemExit(f'P{args.bolnik}: premalo klonov za raven klonov')
    X = P['rna'][B['ho']].astype(np.float64)
    kv, inv, C, n0 = B['kv'], B['inv'], B['C'], B['n'][0]
    e, Dc, R = B['kloni']['idx'], B['kloni']['delta'], B['kloni']['R']
    bb = kv == 0
    S_bb = np.zeros((C, X.shape[1]))
    np.add.at(S_bb, inv[bb], X[bb])
    x_bb = S_bb / np.maximum(n0, 1)[:, None]
    mu_bb = X[bb].mean(0)
    smer = mu_bb - x_bb                      # (C, d): premik klona proti povprečju BB bolnika
    d_ucni = B['delta_ucni']['kri_po']

    izid = {'bolnik': args.bolnik, 'n_klonov': int(len(e)), 'n_boot': int(len(R)),
            'norma_odklonov_resnica': float(np.linalg.norm(centriraj(Dc), axis=1).mean()),
            'izhodisce_regresija': {}, 'zagoni': []}
    for a in args.a:
        Pc = (d_ucni + a * smer) * n0[:, None]
        (E, sp), bt = nr.mere_klonov(Pc, B)
        izid['izhodisce_regresija'][str(a)] = {'E_klon': float(E), 'E_interval': nr.interval(bt[:, 0]),
                                               'specificnost': float(sp), 'spec_interval': nr.interval(bt[:, 1])}
        print(f'regresija a={a}: E_klon {E:.3f} {nr.interval(bt[:, 0])}, specifičnost {sp:.3f} '
              f'{nr.interval(bt[:, 1])}', flush=True)

    r = smer[e]
    for v in args.razlicice:
        for s in args.semena:
            f = os.path.join(args.napovedi, f'P{args.bolnik}_seed{s}_{v}.npz')
            if not os.path.exists(f):
                print('ni datoteke', f, flush=True)
                continue
            z = np.load(f)
            assert (z['celice_bb'] == B['ho'][bb]).all(), 'vrstni red celic BB se ne ujema'
            dif = z['pov'][1].astype(np.float64) - z['pov'][0]     # kri pred → po (kvadranta 0 → 1)
            Pc = np.zeros((C, dif.shape[1]))
            np.add.at(Pc, inv[bb], dif)
            (E, sp), bt = nr.mere_klonov(Pc, B)
            a_ = Pc[e] / n0[e][:, None]
            cos_r, beta, sp_ost = razstavi(a_, r, Dc)
            bt_ost = np.array([razstavi(a_[ix], r[ix], Dc[ix])[2] for ix in R])
            vrsta = {'razlicica': v, 'seme': s, 'E_klon': float(E), 'specificnost': float(sp),
                     'spec_interval': nr.interval(bt[:, 1]), 'cos_odklon_regresija': cos_r, 'beta': beta,
                     'norma_odklonov': float(np.linalg.norm(centriraj(a_), axis=1).mean()),
                     'spec_ostanka': sp_ost, 'spec_ostanka_interval': nr.interval(bt_ost)}
            izid['zagoni'].append(vrsta)
            print(f'{v} s{s}: E_klon {E:.3f}, spec {sp:.3f} {vrsta["spec_interval"]}, cos z regresijo {cos_r:.3f}, '
                  f'spec ostanka {sp_ost:.3f} {vrsta["spec_ostanka_interval"]}', flush=True)

    izid['cas_s'] = round(time.time() - t0, 1)
    with open(args.izhod, 'w') as fh:
        json.dump(izid, fh, indent=1, ensure_ascii=False)
    print('KONEC', args.izhod, flush=True)


if __name__ == '__main__':
    main()
