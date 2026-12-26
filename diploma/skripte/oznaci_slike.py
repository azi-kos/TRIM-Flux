"""Doda slovenske oznake na ilustraciji iz generativnega modela (slika 1 in slika 2).

Uporaba: python3 oznaci_slike.py <mapa_z_izvirniki> <izhodna_mapa>
"""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patheffects import withStroke
from PIL import Image

PISAVA = {'fontfamily': 'DejaVu Sans', 'fontsize': 15}
OBROBA = [withStroke(linewidth=3, foreground='white')]


def podlozi(pot, zgoraj=0.10, spodaj=0.10, ob_strani=0.0):
    im = Image.open(pot).convert('RGB')
    w, h = im.size
    rob = int(w * ob_strani)
    nova = Image.new('RGB', (w + 2 * rob, h + int(h * (zgoraj + spodaj))), 'white')
    nova.paste(im, (rob, int(h * zgoraj)))
    return nova


def oznaci(slika, oznake, pot_izhod, sirina=10.0):
    w, h = slika.size
    fig, ax = plt.subplots(figsize=(sirina, sirina * h / w))
    ax.imshow(slika)
    ax.set_axis_off()
    for besedilo, (tx, ty), tarca, poravnava in oznake:
        if tarca is None:
            ax.text(tx * w, ty * h, besedilo, ha=poravnava, va='center',
                    path_effects=OBROBA, **PISAVA)
        else:
            ax.annotate(besedilo, xy=(tarca[0] * w, tarca[1] * h), xytext=(tx * w, ty * h),
                        ha=poravnava, va='center', path_effects=OBROBA, **PISAVA,
                        arrowprops=dict(arrowstyle='-', color='0.35', linewidth=1.0,
                                        shrinkA=4, shrinkB=2))
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(pot_izhod, dpi=200)
    plt.close(fig)


def main(vhod, izhod):
    sinapsa = podlozi(f'{vhod}/sinapsa.png', 0.12, 0.12, ob_strani=0.02)
    oznaci(sinapsa, [
        ('limfocit T', (0.03, 0.05), None, 'left'),
        ('tumorska celica', (0.03, 0.95), None, 'left'),
        ('receptor celic T (TCR)', (0.30, 0.05), (0.19, 0.30), 'center'),
        ('peptid', (0.055, 0.44), (0.21, 0.44), 'left'),
        ('molekula MHC', (0.055, 0.60), (0.17, 0.60), 'left'),
        ('PD-1', (0.47, 0.05), (0.47, 0.30), 'center'),
        ('PD-L1', (0.47, 0.95), (0.47, 0.73), 'center'),
        ('PD-1', (0.70, 0.05), (0.715, 0.29), 'center'),
        ('protitelo proti PD-1', (0.84, 0.85), (0.82, 0.62), 'center'),
    ], f'{izhod}/sinapsa_oznacena.png', sirina=10.0)

    tcr = podlozi(f'{vhod}/tcr_pmhc.png', 0.04, 0.04, ob_strani=0.04)
    oznaci(tcr, [
        ('verigi α in β\nreceptorja celic T', (0.97, 0.20), (0.63, 0.25), 'right'),
        ('zanke CDR', (0.14, 0.44), (0.41, 0.44), 'left'),
        ('peptid', (0.14, 0.53), (0.45, 0.515), 'left'),
        ('molekula MHC', (0.14, 0.68), (0.41, 0.68), 'left'),
    ], f'{izhod}/tcr_pmhc_oznacena.png', sirina=7.0)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
