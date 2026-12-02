# Napoved stanja RNA po zdravljenju: ali veja Human-GEM izboljša TRIM (2. 12. 2026)

**Vprašanje.** Korak 2 načrta (Claude Doc »Načrt: ali tretja veja izboljša napoved RNA«): ali različica s tretjo vejo iz podsistemov Human-GEM (`rna_gem_tcr`) napove stanje RNA po zdravljenju bolje kot `rna_tcr`? Korak 1 (`napoved_rna.md`) je pokazal, da fluksi scFEA (`rna_flux_tcr`) napovedi ne izboljšajo.

**Izvedba.**
- **Učenje:** `skripte/trim_gem.py` (enakovreden zvezku `03_trim_rnaflux`, namesto 168 modulov scFEA 106 podsistemov Human-GEM, omejenih na reakcije celic T) z gonilnikom `skripte/gem_colab.py`. Šest zagonov (P23 in P24 × semena 0–2), vsak 20 000 korakov z istimi hiperparametri, delitvijo in semeni kot `rna_tcr` in `rna_flux_tcr`. Učenje je teklo na GPU T4 v Colabu od 1. 12. do 2. 12. 2026 (~4 h na zagon). Končne izgube: P23 0,206, 0,204, 0,204; P24 0,183, 0,171, 0,176. Zagon P24 seme 1 je bil po izgubi runtimea nadaljevan iz vmesnega stanja v koraku 12 000.
- **Ocena:** `skripte/napoved_rna.py` brez sprememb, z enakimi merami, izhodišči, bootstrapom in merilom kot v koraku 1, za 18 modelov (6 × `rna_tcr`, `rna_flux_tcr`, `rna_gem_tcr`). Mera je E = ‖Δ̂ − Δ‖ / ‖Δ‖ za premik povprečja v prostoru PCA-100 (E = 1 je napoved »brez spremembe«). Glavni kontrast je kri pred → po, merilo za izboljšanje je E nižji pri vseh semenih pri obeh bolnikih in 95-% interval razlike povprečij semen pri obeh pod 0.
- **Raven klonov, dodatno:** `skripte/napoved_rna_regresija.py` (izhodišče »regresija k povprečju«, glej spodaj).

## Rezultati (E, povprečje treh semen; v oklepaju kosinus)

| Kontrast | Bolnik | Povprečni premik | `rna_tcr` | `rna_flux_tcr` | `rna_gem_tcr` | Razlika gem − rna [95-% interval] |
|---|---|---|---|---|---|---|
| **kri pred → po (glavni)** | P23 | 1,10 (0,61) | 1,20 (0,55) | 1,20 (0,64) | 1,32 (0,46) | +0,116 [0,085; 0,143] |
| | P24 | 1,08 (0,07) | 0,59 (0,85) | 0,57 (0,83) | 0,65 (0,76) | +0,068 [0,039; 0,092] |
| kri pred → tumor po | P23 | 0,63 (0,84) | 0,57 (0,87) | 0,62 (0,84) | 0,57 (0,87) | 0,000 [−0,011; 0,008] |
| | P24 | 0,74 (0,76) | 0,43 (0,92) | 0,51 (0,88) | 0,48 (0,91) | +0,045 [0,033; 0,055] |
| tumor pred → po | P24 | 0,97 (0,41) | 0,95 (0,32) | 1,03 (0,15) | 1,15 (0,10) | +0,201 [0,176; 0,229] |
| kri pred → tumor pred (kontrola tkiva) | P24 | 1,01 (0,56) | 0,61 (0,82) | 0,64 (0,81) | 0,69 (0,78) | +0,079 [0,063; 0,096] |

Razlike gem − rna po semenih, kri pred → po: P23 +0,059, +0,149, +0,141; P24 +0,097, +0,143, −0,034. Kri pred → tumor po: P23 −0,041, +0,020, +0,020; P24 −0,097, +0,072, +0,160. Tumor pred → po: +0,214, +0,348, +0,041. Kontrola tkiva: +0,073, +0,143, +0,021. Stolpca `rna_tcr` in `rna_flux_tcr` sta enaka kot v koraku 1.

**Sodba po merilu.** Glavni kontrast: izboljšanja ni pri nobenem bolniku (»razlika ni dokazana«). Pri P23 je `rna_gem_tcr` slabši pri vseh treh semenih (interval nad 0), pri P24 je v povprečju slabši, seme 2 pa je boljše (−0,034). V tumorju P24 je slabši pri vseh semenih (tumor pred → po in kontrola tkiva). Prior da enake sklepe (kri pred → po: P23 +0,097 [0,068; 0,119], P24 +0,046 [0,020; 0,067], semena pri obeh neenotna).

**Rekonstrukcija.** Veja GEM izboljša rekonstrukcijo celic krvi pred zdravljenjem, ki so bile v učni množici (R² BB 0,55–0,57; `rna_tcr` 0,45–0,47; `rna_flux_tcr` 0,49–0,52). Celice krvi po zdravljenju, ki jih model ni videl, pa rekonstruira slabše (R² BA pri P23 0,32–0,38 proti 0,43–0,45, pri P24 0,50–0,54 proti 0,56–0,60). Iz istega razloga je energijska razdalja med napovedanimi in pravimi celicami BA pri GEM manjša (P23 0,54–0,59 proti 0,74–0,82), a enako se zmanjša razdalja med rekonstruiranimi in pravimi celicami BB (0,36–0,38 proti 0,57–0,62). Razlika torej izvira iz ostrejše rekonstrukcije, ne iz boljšega premika. Vse različice so od pravih celic BA dlje kot celice BB same (»brez spremembe«: P23 0,11, P24 0,83).

**Raven klonov (P23, 60 klonov z ≥ 1 celico BB in ≥ 2 celicama BA).** E na ravni klonov je pri vseh različicah nad 1 (`rna_gem_tcr` 1,05–1,10; razlika do `rna_tcr` +0,011 [0,001; 0,022]). Specifičnost (kosinus odklonov klonov od povprečnega premika) je pri GEM pozitivna (0,09–0,14), pri `rna_tcr` negativna (−0,10 do −0,05; razlika +0,18 [0,12; 0,24]). Ali je to informacija o klonih, smo preverili z izhodiščem »regresija k povprečju«: vsak klon se premakne za povprečni premik učnih bolnikov in proti povprečju celic BB bolnika, Δ̂_c = δ_učni + a (μ_BB − x̄_BB,c). Izhodišče uporablja samo vhod in zajame šum vzorčenja (veliko klonov ima eno celico BB, zato se njihov naslednji vzorec vrne proti povprečju).
- Izhodišče doseže specifičnost 0,68 [0,63; 0,72] in E na ravni klonov 0,86–0,93 (a = 0,25–1), kar je bolje od vseh različic TRIM (1,05–1,10) in od povprečnega premika (1,04).
- Odkloni klonov pri GEM so delno usmerjeni proti povprečju (kosinus s smerjo regresije 0,15–0,20; `rna_tcr` −0,13 do −0,04, `rna_flux_tcr` −0,02 do 0,01).
- Ko to komponento odstranimo, je specifičnost ostanka pri vseh 9 zagonih okoli 0 (GEM −0,013, −0,012, +0,002, intervali vsebujejo 0; ostali zagoni od −0,04 do +0,01).

Pozitivna specifičnost GEM je torej šibka regresija k povprečju, ki jo preprosto izhodišče zajame veliko bolje. Informacije o tem, kateri kloni se spremenijo drugače od ostalih, ne doda nobena različica.

**Označevalci (P24, kri pred → po).** Upad CCR7 GEM napove šibkeje (−0,02 do −0,08 proti pravim −0,12; `rna_tcr` −0,07 do −0,10), porasta HLA-DRA ne zajame (−0,01 do +0,01 proti +0,04; `rna_tcr` +0,02 do +0,05). Napovedi deleža CD8 so pri vseh različicah v razponu šuma.

**AUC ekspanzije** (ponovljen s tem postopkom; za GEM ni loga za primerjavo):

| Bolnik | `rna_tcr` | `rna_flux_tcr` | `rna_gem_tcr` |
|---|---|---|---|
| P23 | 0,911; 0,781; 0,939 (povprečje 0,877) | 0,755; 0,913; 0,915 (0,861) | 0,926; 0,909; 0,859 (0,898) |
| P24 | 0,834; 0,749; 0,838 (0,807) | 0,841; 0,790; 0,836 (0,822) | 0,752; 0,757; 0,779 (0,763) |

Razlika povprečij gem − rna je pri P23 +0,021, pri P24 −0,044. Semena iste različice se razlikujejo za do 0,16 (P23 `rna_tcr`), ponovitve pri P24 pa za okoli ±0,02 (korak 1), zato razlika ni dosledna v nobeno smer. Pri P24 je prag psevdoklonov za GEM seme 0 spet na spodnji meji umerjanja (0,7694), za semeni 1 in 2 je 1,0467.

## Ugotovitve

1. **Veja Human-GEM napovedi stanja RNA po zdravljenju ne izboljša.** Merilo za izboljšanje ni izpolnjeno pri nobenem kontrastu. Pri glavnem kontrastu je v povprečju slabša pri obeh bolnikih (P23 pri vseh semenih), v tumorju P24 pri vseh semenih. Od fluksov scFEA je slabša (kri pred → po P23 1,32 proti 1,20; tumor pred → po 1,15 proti 1,03).
2. **Enak sklep za obe tretji veji.** Značilke, izpeljane iz izražanja (fluksi scFEA, podsistemi Human-GEM), modelu ne dajo informacije za napoved premika. To se ujema s preizkusoma `preizkus_gem.md` in `preizkus_gnn.md`, kjer značilke GEM niso nosile signala onkraj transkriptoma.
3. **Boljša rekonstrukcija učnih celic, slabša posplošitev.** GEM poveča R² za celice v učni množici in ga zmanjša za celice, ki jih model ni videl.
4. **Raven klonov: TRIM je pod preprostim izhodiščem.** Regresija k povprečju doseže E na ravni klonov 0,86–0,93, vse različice TRIM 1,05–1,10. Pozitivna specifičnost GEM je le del tega učinka. To dopolni ugotovitev iz koraka 1, da nobena različica ne napove, kateri kloni se spremenijo drugače.
5. **AUC ekspanzije:** brez dosledne razlike (v povprečju P23 +0,02, P24 −0,04, znotraj raztrosa semen).

**Posledica.** Obe tretji veji sta negativen rezultat. Kontrolni zagoni z naključnimi geni (načrt jih je predvidel le za primer, da GEM pomaga) niso potrebni.

## Preverbe

- **Nalaganje modelov GEM:** z, ponovno izračunani z enkoderji, se s shranjenimi ujemajo na 1,2·10⁻⁶ (relativno), vložitve pogojev na 1,6·10⁻⁷. Paket `learn_emb` iz učenja je ponovljiv pri vseh 17 zagonih s `preds.npz`, tudi pri vseh šestih zagonih GEM.
- **Primerjava s korakom 1:** za `rna_tcr` in `rna_flux_tcr` so sodbe in AUC enaki kot v koraku 1, vrednosti E, intervali in specifičnosti pa se razlikujejo največ za 10⁻⁶ (zaokrožitev na drugem računalniku; isti modeli, isti postopek, ista naključna števila).
- **Izhodišče regresije:** specifičnost modelov, izračunana iz shranjenih napovedi po celicah, se ujema z `kloni.csv`. Specifičnost izhodišča je neodvisna od a, kot mora biti.
- **Kopije modelov:** vseh šest zagonov GEM (model, `preds.npz`, logi) je shranjenih in preverjenih z MD5 proti runtimeu.

**Izhodi:** `rezultati/napoved_rna_gem/` (tabele kot v koraku 1, `povzetek.json` s sodbami, `regresija_kloni.json`). Napovedi po celicah (`napovedi/*.npz`) so v mapi projekta `diploma-rezultati/napoved_rna_gem/20261202-185424/`, modeli GEM v `diploma-rezultati/trim_gem/runs/`.
