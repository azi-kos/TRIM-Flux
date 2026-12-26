"""Slika: AUC ansamblov vseh različic in številčnosti klona na treh ravneh.

Vir: rezultati/napoved_tcr/auc.csv. Uporaba: python3 slika_razlicice.py
"""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

MAPA = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VIR = os.path.join(MAPA, 'rezultati', 'napoved_tcr', 'auc.csv')
IZHOD = os.path.join(MAPA, 'slike', 'auc_razlicice.png')

OCENE = [
    ('krv_pred', 'številčnost klona', '0.35'),
    ('rna_tcr:ansambel', 'RNA + TCR', '#1f77b4'),
    ('rna_gem_tcr:ansambel', 'RNA + Human-GEM + TCR', '#17a2b8'),
    ('rna_flux_tcr:ansambel', 'RNA + fluksi + TCR', '#2ca02c'),
    ('flux_tcr:ansambel', 'fluksi + TCR', '#d62728'),
    ('tcr:ansambel', 'samo TCR', '#9467bd'),
]
RAVNI = [
    ('celice', 'vse', 'vse celice'),
    ('celice', 'pred=1', 'celice iz klonov z eno celico'),
    ('kloni', 'vse', 'raven klonov'),
]


def main():
    d = pd.read_csv(VIR)
    fig, osi = plt.subplots(2, 3, figsize=(10.5, 6.2), sharex=True)
    for vrstica, bolnik in enumerate([23, 24]):
        for stolpec, (raven, skupina, naslov) in enumerate(RAVNI):
            ax = osi[vrstica, stolpec]
            izbor = d[(d.bolnik == bolnik) & (d.raven == raven) & (d.skupina == skupina)]
            for i, (ocena, ime, barva) in enumerate(OCENE):
                v = izbor[izbor.ocena == ocena]
                if v.empty:
                    continue
                y = len(OCENE) - 1 - i
                auc = float(v.auc.iloc[0])
                sp = float(v.boot_sp.iloc[0] if raven == 'celice' else v.delong_sp.iloc[0])
                zg = float(v.boot_zg.iloc[0] if raven == 'celice' else v.delong_zg.iloc[0])
                ax.plot([sp, zg], [y, y], color=barva, linewidth=2, solid_capstyle='round')
                ax.plot([auc], [y], 'o', color=barva, markersize=6)
            ax.axvline(0.5, color='0.8', linewidth=1, linestyle=':')
            ax.set_xlim(0.2, 1.02)
            ax.set_ylim(-0.6, len(OCENE) - 0.4)
            ax.set_yticks(range(len(OCENE)))
            ax.set_yticklabels([ime for _, ime, _ in OCENE][::-1] if stolpec == 0 else [])
            ax.grid(axis='x', color='0.92')
            ax.set_axisbelow(True)
            if vrstica == 0:
                ax.set_title(naslov, fontsize=10)
            if vrstica == 1:
                ax.set_xlabel('AUC')
            if stolpec == 0:
                ax.text(-0.62, 1.04, 'AB'[vrstica], transform=ax.transAxes,
                        fontsize=13, fontweight='bold')
                ax.text(-0.54, 1.05, f'bolnik {bolnik}', transform=ax.transAxes,
                        fontsize=9.5, color='0.3')
    for ax in osi.ravel():
        ax.xaxis.set_major_formatter(lambda x, _: f'{x:.1f}'.replace('.', ','))
    fig.tight_layout()
    fig.savefig(IZHOD, dpi=200)
    print('shranjeno:', IZHOD)


if __name__ == '__main__':
    main()
