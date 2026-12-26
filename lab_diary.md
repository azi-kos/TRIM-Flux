# Laboratorijski dnevnik — TRIM-Flux

Diplomska naloga, FKKT/FRI, Univerza v Ljubljani  
Mentor: prof. Miha Moškon  
Avtor: Aljaž Koš

---

## 28.4.2026 — Repozitorij
Fork uhlerlab/TRIM kot azi-kos/TRIM-Flux, veje `main`, `replicate-original`, `flux-extension` in `rna-flux`. Datotek `.mm`, ki jih bere originalna koda, na GEO ni, zato vhodne `.pkl` naredim sam iz surovih podatkov GSE200996 (`.h5`, kontigi TCR, metapodatki).

## 1.5.2026 — Priprava podatkov
Zvezek `01_preprocessing`: RNA iz `.h5`, povezava barkod z metapodatki, kontigi TCR, oznake. Ista barkoda se pojavi pri več bolnikih, zato je ključ (barkoda, bolnik). `data_labels` ima 8 stolpcev kot v originalu (dodani `SubCellType`, `tcr_v`, `tcr_j`, `treatment`). Vmes nekaj težav z RAM.

## 1.5.2026 — Vložitev TCR
`learn_tcr_embedding.py` prepisan v zvezek 02 in pognan na A100. UMAP vložitev ne loči tkiva in faze, kar je pričakovano.

## 13.5.2026 — Prvi zagon TRIM (bolnik 0)
`trim.py` prepisan v zvezek 03. Razdalje za psevdoklone na vseh celicah ne gredo v pomnilnik, zato sem prag umeril na vzorcu celic. `preds.npz` se prvič ni shranil, ponovljeno z naloženim modelom.

## 20.6.2026 — Popravki replikacije
- Bolnik 0 nima tumorja, za izpuščenega bolnika je boljši P24 (ima vse štiri kvadrante).
- TruncatedSVD zamenjan s centriranim PCA kot v originalu, shranim tudi objekt PCA.
- `df_all_tcrs` dobi štiri stolpce s številom celic klona po pogojih (kri/tumor, pred/po), kot v originalu. Brez tega ocena ekspanzije ne dela.
- Razdalje TCR računam samo na izpuščenem bolniku, za njegove celice je rezultat enak.
- Zvezek 04 za oceno ekspanzije (izhodiščni klasifikatorji in napoved TRIM), logika iz `analysis/HNSCC/helpers.py`.

## 27.6.2026 — Izbira orodja za flukse
Izbral sem scFEA (GNN na GPU, okoli 168 modulov, fluksi po celicah). Compass je za toliko celic prepočasen, ftINIT pa da model, ne fluksov po celicah. Fluksi scFEA so relativne ocene.

## 28.6.2026 — Prazne celice
Okoli 30 % celic je skoraj praznih, v krvi in v tumorju. Original bere že filtrirane podatke, zato sem dodal QC `min_genes = 200`.

## 28.6.2026 (zvečer) — TRIM deluje
Po QC je AUC pri P24 0,77, izhodišča okoli 0,5 (prej 0,52).

## 4.7.2026 — Normalizacija
RNA je bila samo log1p, original pa normalizira po celici (log, nato min-max), tako da so izraženi geni med 0,84 in 1. Popravljeno; surovi counti za scFEA so posebej v `data_rna_counts.pkl`. Ključ (barkoda, bolnik) ne loči tkiva in faze, zato ima lahko okoli 0,3 % celic napačno oznako. Ostaja nerešeno.

## 28.7.2026 — AUC 0,87
Z normalizacijo iz originala in filtrom mitohondrijskih genov (< 20 %) je AUC pri P24 0,87, najboljše izhodišče 0,66. To je en bolnik s 23 ekspandiranimi celicami, interval je širok. pandas 3 ne prebere picklov iz pandas 2, zato brez `--upgrade`.

## 30.7.2026 — Prvi fluksi
scFEA ni vzdrževan: popravil sem ga za pandas 3 in vektoriziral pripravo podatkov (na A100 z 18 ur na eno uro).

## 30.7.2026 — Fluksi + TCR
Izguba fluksov je bila skoraj 0, ker so fluksi v zelo majhni skali, zato jih standardiziram po modulih. P24: fluksi + TCR 0,70, RNA + TCR 0,87, izhodišče 0,61. Fluksi nekaj informacije nosijo, RNA pa ne nadomestijo.

## 11.8.2026 — RNA + fluksi + TCR
En zagon pri P24 je dal 0,954. Pregledal sem kodo: uhajanja oznak ni, razlika do 0,87 pa ni značilna. Dodal sem semena, mape `runs/P{bolnik}/seed{s}/{različica}/` in zvezek za izbor bolnikov. Prag psevdoklonov umerjam samo na izpuščenem bolniku (original na vseh učnih celicah).

---

## 12.11.2026 — Pregled kode
Pregled kode ob pisanju metod, popravki k prejšnjim vnosom:
- 18.–22. 8. je bilo pognanih 17 zagonov pri bolnikih 23 in 24 (tri različice, semena 0–2, manjka rna_tcr P24 seme 2). Zapisi so v `results/logs`. AUC 0,954 iz 11. 8. se ni ponovil (0,785–0,848).
- Končni nabor ima 69 930 celic.
- scFEA ima v kodi fiksno seme, zato se trije nabori fluksov razlikujejo le zaradi GPU. Teče po kosih po 5000 celic.
- Pri več kontigih TRB ostane prvi v datoteki, ne tisti z največ UMI.
- Pri 6 od 17 zagonov se umerjanje praga psevdoklonov ustavi na meji.

## 17.11.2026 — Številčnost klona
Število celic klona v krvi pred zdravljenjem samo doseže AUC 0,958 (P23) in 0,950 (P24), toliko kot ansambli TRIM. Model doda nekaj le pri klonih z eno celico (P23: RNA + fluksi + TCR 0,917, RNA + TCR 0,849, fluksi + TCR 0,443).

## 28.–29.11.2026 — Human-GEM kot vhod
Preizkus brez TRIM (logistična regresija na klonih z eno celico, 18 bolnikov): vsi geni 0,890, naključni geni 0,893, metabolni geni 0,868, podsistemi Human-GEM 0,705. GNN na grafu reakcij ne doda nič. Metabolne značilke niso boljše od naključnih genov.

## 1.–2.12.2026 — Napoved RNA po zdravljenju
Fluksi napovedi stanja krvi po zdravljenju ne izboljšajo. Šest modelov z vejo Human-GEM (106 podsistemov, Colab T4, okoli 4 h na zagon) napove slabše kot RNA + TCR. Signal na ravni klonov je regresija k povprečju.

## 7.–8.12.2026 — Samo TCR
Šest zagonov samo z vejo TCR: ansambel 0,894 (P23) in 0,853 (P24), pod številčnostjo klona, pri klonih z eno celico 0,44 in 0,59. Samo s TCR model pride do AUC le prek številčnosti klona.

## 13.12.2026 — Ali se da TRIM izboljšati
Ničelni model samega vzorčenja da skoraj toliko ekspandiranih klonov kot podatki (195 ± 10 proti 177), značilno ekspandiranih je le 10 klonov. RNA klonov z eno celico napove preteklost enako dobro kot prihodnost (0,919 proti 0,922). Oznaka je večinoma šum vzorčenja, RNA pove klonalnost. Na teh podatkih modela ni smiselno izboljševati.

## 26.12.2026 — Čiščenje repozitorija
Odstranjene slike iz zagonov, enkratni zvezki in skripte ter podvojeni dnevniki zagonov. Zapiski posameznih preizkusov so združeni v besedilo diplome.
