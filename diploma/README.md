# Diplomsko delo – TRIM-Flux

Vse, kar je povezano s pisanjem diplome, je v tej mapi. Koda in rezultati projekta ostanejo nespremenjeni v preostalem repozitoriju.

```
diploma/
├── metadata.yaml          naslov, avtor, mentor (PREVERI podatke)
├── poglavja/              besedilo, ena Markdown datoteka na poglavje (vrstni red = ime datoteke)
├── literatura/            literatura.bib (reference v besedilu)
├── skripte/               analize in slike (python)
├── rezultati/             izhodi skript: tabele CSV in povzetki JSON
├── slike/                 slike za besedilo, vstavi: ![Slika 1: opis](slike/ime.png)
├── predloga/              Word referenca po Vzorcu FKKT 2026 + razdelki.py (naslovnici, izjava, lihe strani)
├── pravila/               pravila FKKT/UL in citatni slog fkkt-ul.csl
├── *.md                   delovni zapisi posameznih analiz (vir številk za poglavja)
└── zgradi.sh              Markdown -> izhod/diploma.docx
```

Slike 1 in 2 sta ilustraciji, narejeni z generativnim modelom (slog molekulskega upodabljanja), oznake nanju doda `skripte/oznaci_slike.py`; izvirniki so zunaj repozitorija. Vse ostale slike so narejene iz podatkov s skriptami v `skripte/`.

## Gradnja

```bash
bash diploma/zgradi.sh                 # potrebuje pandoc (>= 3) in python-docx
```

Izhod sledi **Vzorcu UL FKKT 2026**: naslovnica, notranja naslovnica in izjava o avtorstvu (z alinejo o UI) se naredijo iz `metadata.yaml`; vsak del in vsako poglavje se začne na lihi strani; prvi odsek je brez številk strani, od Uvoda naprej so številke spodaj na sredini. Word ob odprtju vpraša, ali naj posodobi polja: potrdi, da se izpolni kazalo. Na koncu izvoz v PDF/A in elektronski podpis izjave.

V `metadata.yaml` nastavi `spol: m` ali `spol: ž`, da izjava uporabi pravilne oblike (podpisani/podpisana ...).

## Pisanje

- Citat: `... klonsko ekspanzijo [@kljuc2023].` V Wordu postane `[1]`, pred piko, oštevilčeno po vrstnem redu.
- Komentarji `<!-- ... -->` so delovne opombe in se ne izpišejo.
- Obseg: do 30 oštevilčenih strani brez literature in prilog (±20 %). Okvirno: Uvod 8–9 (največ 1/3), Namen 1–2, Materiali in metode 7–8, Rezultati 5, Razprava 4, Zaključek 1–2.
- Vrstni red poglavij po navodilih za Biokemijo: Uvod, Namen dela in hipoteze, Materiali in metode, Rezultati, Razprava, Zaključek, Literatura.
- Pred oddajo preveri [kontrolni seznam](pravila/wiki_biokemija.md#kontrolni-seznam-wiki-fkkt-biokemija). V Wordu nastavi, da se vsako poglavje začne na lihi strani (prelom razdelka »Liha stran«), in priloži seznam nebesedilnih sestavin (XLSX).
- Številke v rezultatih vpisujemo iz shranjenih logov v `results/logs/` in iz tabel v `rezultati/`, ne na pamet.
