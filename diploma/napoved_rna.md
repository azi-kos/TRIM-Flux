# Napoved stanja RNA po zdravljenju: ali tretja veja (scFEA) izboljša TRIM (1. 12. 2026)

**Vprašanje.** TRIM ne napoveduje samo ekspanzije klonov, ampak tudi stanje RNA po zdravljenju. Ali različica s tretjo vejo (fluksi scFEA, `rna_flux_tcr`) to stanje napove bolje kot `rna_tcr`? To je korak 1 načrta (Claude Doc »Načrt: ali tretja veja izboljša napoved RNA«): ocena obstoječih modelov brez novega učenja.

**Izvedba.** Skripta `skripte/napoved_rna.py`, zagon v Colabu na CPU (12 modelov, 4 min). Modeli in `preds.npz` so z Drive (`runs/P{23,24}/seed{0,1,2}/`).
- **Kontrafaktna napoved** (kot `our_expansion_prediction`, kjer se RNA zavrže): celice krvi pred zdravljenjem (BB) izpuščenega bolnika zakodiramo, vzorčimo z in iste z dekodiramo v pogojih kri/tumor × pred/po. Napovedani premik je povprečje parnih razlik.
- **Prior** (kot `preds_rna` in slika 4d–e v članku TRIM): z ~ N(0, I) z vložitvijo bolnika. `prior_npz` je isto iz shranjenega `preds.npz`.
- **Mera:** E = ‖Δ̂ − Δ‖ / ‖Δ‖ za premik povprečja v prostoru PCA-100 (vhod modela). E = 0 je popolna napoved, E = 1 napoved »brez spremembe«. Poročamo še kosinus med Δ̂ in Δ (smer) in razmerje ‖Δ̂‖/‖Δ‖ (velikost).
- **Izhodišči:** »brez spremembe« (E = 1) in »povprečni premik« učnih bolnikov (23 bolnikov z obema vzorcema krvi, za tumor 17).
- **Negotovost:** bootstrap po klonih (2000 ponovitev, iste za vse zagone bolnika, zato parne primerjave).
- **Merilo (kot H3):** veja pomaga, če je E nižji kot pri `rna_tcr` pri vseh semenih pri obeh bolnikih in je 95-% interval razlike povprečij semen pri obeh pod 0. Glavni kontrast je kri pred → po.

## Rezultati (E, povprečje treh semen; v oklepaju kosinus)

| Kontrast | Bolnik | Povprečni premik | `rna_tcr` | `rna_flux_tcr` | Razlika flux − rna [95-% interval] |
|---|---|---|---|---|---|
| **kri pred → po (glavni)** | P23 | 1,10 (0,61) | 1,20 (0,55) | 1,20 (0,64) | −0,002 [−0,070; 0,101] |
| | P24 | 1,08 (0,07) | 0,59 (0,85) | 0,57 (0,83) | −0,017 [−0,047; 0,013] |
| kri pred → tumor po | P23 | 0,63 (0,84) | 0,57 (0,87) | 0,62 (0,84) | +0,049 [0,037; 0,067] |
| | P24 | 0,74 (0,76) | 0,43 (0,92) | 0,51 (0,88) | +0,080 [0,066; 0,091] |
| tumor pred → po | P24 | 0,97 (0,41) | 0,95 (0,32) | 1,03 (0,15) | +0,078 [0,069; 0,088] |
| kri pred → tumor pred (kontrola tkiva) | P24 | 1,01 (0,56) | 0,61 (0,82) | 0,64 (0,81) | +0,037 [0,023; 0,050] |

Razlike po semenih, kri pred → po: P23 −0,172, −0,112, +0,279; P24 +0,020, −0,003, −0,068. Kri pred → tumor po: P23 −0,028, +0,028, +0,148; P24 +0,055, +0,114, +0,070.

**Sodba po merilu.** Glavni kontrast: razlika ni dokazana pri nobenem bolniku. Tumor po: pri P24 je `rna_flux_tcr` slabši pri vseh semenih, pri P23 je povprečje slabše, semena pa niso enotna. Prior da enake sklepe (kri pred → po: P23 +0,106 [0,020; 0,166], semena neenotna; P24 −0,030 [−0,065; 0,007]).

**Raven klonov (P23, 60 klonov z ≥ 1 celico BB in ≥ 2 celicama BA).** E na ravni klonov je pri obeh različicah nad 1 (`rna_tcr` 1,05–1,09, `rna_flux_tcr` 1,05–1,09; razlika +0,003 [−0,008; 0,016]). Za primerjavo: povprečni premik 1,04, pravi premik bolnika za vse klone 0,98. Kosinus odklonov klonov od povprečja je okoli 0 ali negativen (`rna_tcr` −0,10 do −0,05, `rna_flux_tcr` −0,03 do +0,01), zato nobena različica ne napove, kateri kloni se spremenijo drugače od ostalih. Pri P24 je takih klonov premalo.

**Sestava in označevalci** (`porazdelitve.csv`, `markerji.csv`). Pravi premik deleža CD8 je majhen (P23 −1,2 odstotne točke, P24 +4,2), napovedi so v istem razponu šuma. Pri P24 TRIM pravilno napove upad CCR7 (−0,09 do −0,13 proti −0,12) in porast HLA-DRA (+0,03 proti +0,04). Ti rezultati ne ločijo različic.

## Ugotovitve

1. **Fluksi scFEA napovedi stanja RNA po zdravljenju ne izboljšajo.** Pri glavnem kontrastu sta različici enaki pri obeh bolnikih. V tumorju je različica s fluksi slabša, najjasneje pri P24.
2. **TRIM sam pri P24 napove premik krvi dobro, pri P23 ne.** Pri P24 je E 0,59 (kosinus 0,85), povprečni premik drugih bolnikov pa ima skoraj pravokotno smer (kosinus 0,07). Pri P23 je premik krvi majhen (‖Δ‖ = 0,90 proti 2,56 pri P24; mediana 24 bolnikov 1,61) in šum je velik (bootstrap 0,26, to je 29 % ‖Δ‖). TRIM smer delno zadene (kosinus 0,55–0,64), premik pa precenjuje za faktor 1,4–1,6, zato je E nad 1. Enako velja za povprečni premik.
3. **Napoved tumorja po zdravljenju je predvsem učinek tkiva.** TRIM je boljši od povprečnega premika za kri pred → tumor po (P23 0,57 proti 0,63, P24 0,43 proti 0,74) in za kontrolo kri pred → tumor pred (0,61 proti 1,01). Učinka zdravljenja znotraj tumorja (tumor pred → po, P24) pa ne zajame (E 0,95, enako kot brez spremembe).
4. **Napovedani premik določajo vložitve pogojev, ne stanje celice.** Prior (z ~ N(0, I)) in kontrafaktna napoved dasta skoraj enak E. Tretja veja lahko napoved RNA spremeni samo posredno, prek vložitev in skupnega učenja.

**Posledica za vejo GEM.** Značilke Human-GEM so kot fluksi scFEA izpeljane iz izražanja, preizkusa `preizkus_gem.md` in `preizkus_gnn.md` pa sta pokazala, da ne nosijo signala onkraj transkriptoma. Ker niti scFEA napovedi RNA ne izboljša, veja GEM tega verjetno ne bo.

## Preverbe

- **Nalaganje modelov:** z, ponovno izračunani z enkoderji, se s shranjenimi ujemajo na 1,2·10⁻⁶ (relativno), vložitve pogojev na 1,3·10⁻⁷. Paket `learn_emb` iz učenja je ponovljiv (11 od 11 zagonov).
- **Rekonstrukcija:** R² celic BB 0,45–0,52, celic BA (niso bile v učenju) 0,39–0,60.
- **AUC ekspanzije, ponovljen s tem postopkom:** pri P23 se z logi ujema na ±0,016. Pri P24 so razlike večje (`rna_tcr` seme 0: 0,834 proti 0,916 v logu; `rna_flux_tcr` seme 2: 0,836 proti 0,785). Osem ponovitev z drugimi naključnimi števili da: P24 `rna_tcr` seme 0 0,828 ± 0,020 (razpon 0,81–0,87), seme 1 0,750 ± 0,009 (log 0,773), `rna_flux_tcr` seme 0 0,859 ± 0,013 (log 0,848), P23 `rna_tcr` seme 0 0,903 ± 0,007 (log 0,906). Oznake celic so enake kot v logu. Pri P24 `rna_tcr` je prag psevdoklonov na spodnji meji umerjanja (0,7694 = 10 · 0,95⁵⁰, `get_pseudoclones` ni konvergiral), zato dobi oceno nad 0 le okoli 50 od 523 celic, in to vsakič druge (presek z logom 26–29 celic; ekspandiranih med njimi 16–19 od 23, v logu 21). AUC je zato odvisen od naključja bolj, kot kažejo intervali. Zapisani 0,916 je nad vsemi 13 ponovitvami (največ 0,87; `mc_auc.json`, `primerjava_y_P24.json`).
- **P24 `rna_tcr` seme 2:** `model.pth` je enak `model_step20000.pth` (zagon se je ustavil po učenju, pred napovedmi). Vložitve pogojev smo zato izračunali iz ponovljenega paketa `learn_emb` (od shranjenih, učnih, se razlikujejo za 1,3·10⁻³), prag psevdoklonov pa umerili kot `get_pseudoclones`. AUC ekspanzije za ta zagon, ki ga v diplomi še ni bilo: 0,838 (z enakim raztrosom kot ostali zagoni P24, okoli ±0,02).
- **Mera E pri bootstrapu:** ker je E norma, je porazdelitev bootstrap premaknjena navzgor, ko je E majhen. Zato sklepamo iz parnih razlik med različicami. Ta premik razlike prej zmanjša kot poveča, zato je merilo konzervativno.

**Izhodi:** `rezultati/napoved_rna/` (tabele, `povzetek.json` s sodbami, `preverbe.csv`). Šum premika in raztros AUC izračuna `skripte/napoved_rna_dodatno.py` (`sum_premika.json`, `mc_auc.json`, `primerjava_y_P24.json`). Napovedi po celicah (`napovedi/*.npz`) so v mapi projekta `diploma-rezultati/napoved_rna/20261201-095221/`.
