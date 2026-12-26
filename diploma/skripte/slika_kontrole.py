"""Slika: kontroli vzorčenja in obrnjenega časa ter ponovljivost premika klonov.

Vir: rezultati/kontrole/nicelni_model.csv in povzetek.json. Uporaba: python3 slika_kontrole.py
"""
import json
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

MAPA = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VIR = os.path.join(MAPA, 'rezultati', 'kontrole')
IZHOD = os.path.join(MAPA, 'slike', 'kontrole.png')
VEJICA = lambda x, _: f'{x:.1f}'.replace('.', ',')


def main():
    d = pd.read_csv(os.path.join(VIR, 'nicelni_model.csv'))
    p = json.load(open(os.path.join(VIR, 'povzetek.json')))
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(10.5, 3.6))

    izpusceni = d.bolnik.isin([23, 24])
    a.plot([0.5, 1], [0.5, 1], color='0.8', linewidth=1)
    a.plot(d.auc_nic[~izpusceni], d.auc_opaz[~izpusceni], 'o', color='0.45',
           markersize=5, label='ostali bolniki')
    a.plot(d.auc_nic[izpusceni], d.auc_opaz[izpusceni], 'o', color='#1f77b4',
           markersize=7, label='bolnika 23 in 24')
    a.set_xlabel('AUC v ničelnem modelu vzorčenja')
    a.set_ylabel('opažena AUC')
    a.set_xlim(0.5, 1.02)
    a.set_ylim(0.5, 1.02)
    a.legend(frameon=False, fontsize=8.5, loc='upper left')

    naloge = ['napoved naprej\n(ekspanzija)', 'napoved nazaj\n(krčenje)']
    vrednosti = [p['obrnjen_cas']['auc_naprej_ekspanzija'], p['obrnjen_cas']['auc_nazaj_krcenje']]
    b.bar(naloge, vrednosti, color=['#1f77b4', '#8c8c8c'], width=0.55)
    for x, v in zip(naloge, vrednosti):
        b.text(x, v + 0.015, f'{v:.3f}'.replace('.', ','), ha='center', fontsize=9.5)
    b.axhline(0.5, color='0.8', linewidth=1, linestyle=':')
    b.set_ylim(0.4, 1.05)
    b.set_ylabel('AUC')

    pcji = ['PC 1–5', 'PC 1–10', 'PC 1–20']
    kljuci = ['PC1-5', 'PC1-10', 'PC1-20']
    stanje = [p['premik_klonov']['stanje_klona_kosinus'][k] for k in kljuci]
    premik = [p['premik_klonov']['premik_klona_kosinus'][k] for k in kljuci]
    x = range(len(pcji))
    c.bar([i - 0.2 for i in x], stanje, width=0.38, color='#1f77b4', label='stanje klona')
    c.bar([i + 0.2 for i in x], premik, width=0.38, color='#d62728', label='premik klona')
    c.set_xticks(list(x))
    c.set_xticklabels(pcji)
    c.set_ylim(0, 1)
    c.set_ylabel('ujemanje polovic (kosinus)')
    c.legend(frameon=False, fontsize=8.5)

    for ax, crka in zip((a, b, c), 'ABC'):
        ax.grid(axis='y', color='0.93')
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(VEJICA)
        ax.text(-0.17, 1.06, crka, transform=ax.transAxes, fontsize=13, fontweight='bold')
    a.xaxis.set_major_formatter(VEJICA)
    fig.tight_layout()
    fig.savefig(IZHOD, dpi=200)
    print('shranjeno:', IZHOD)


if __name__ == '__main__':
    main()
