# Klonalna ekspanzija samo iz TCR: ablacija modela TRIM (7.–8. 12. 2026)

**Vprašanje.** Koliko napovedi klonalne ekspanzije modela TRIM ostane, če se model uči samo na zaporedjih TCR, brez transkriptoma, fluksov ali podsistemov Human-GEM? Preverba klonov (`preverba_klonov.md`) je pokazala, da številčnost klona v krvi pred zdravljenjem sama doseže AUC modela TRIM in da je signal onkraj številčnosti klona le v različicah z RNA. Ablacija to preveri neposredno z istim modelom.

**Izvedba.**
- **Učenje:** `skripte/trim_tcr.py`, različica `tcr` z eno vejo: enkoder in dekoder TCR ter MLP za vložitve pogojev iz TCR. Vhod je vložitev zaporedja CDR3β iz avtokodirnika TCR (100 dimenzij, `tcr_ae/step_50100`), enaka kot pri ostalih različicah. Hiperparametri, delitev (izpuščeni bolnik, njegove celice krvi pred zdravljenjem ostanejo v učni množici), semena in število korakov (20 000) so enaki kot pri `rna_tcr`. Izguba je povprečje KL, dveh kontrastnih členov TCR (L1, delta 10) in norme vložitev, kot v zvezku `03_trim_flux`. Paket `learn_emb` je pri istem semenu enak kot pri `rna_tcr` (preverjeno). Šest zagonov (P23 in P24 × semena 0–2) je teklo na dveh GPU T4 v Colabu, na vsakem po en zagon naenkrat (gonilnik `skripte/tcr_colab.py`), 3,1–3,4 h na zagon.
- **Vhod je enak za vse celice klona.** Podatki imajo natanko eno vložitev na zaporedje CDR3β (48 110 klonov), zato model `tcr` loči samo klone, celic istega klona v istem pogoju pa ne. Številčnost klona lahko »vidi« le prek števila enakih vhodov.
- **Ocena:** `skripte/ekspanzija_mc.py` je ocena ekspanzije iz zvezka 04 (vzorci iz posteriorja za celice krvi pred zdravljenjem, dekodiranje TCR v pogojih »kri pred« in »kri po«, psevdokloni s pragom thresh_fitted / 2, y = razmerje psevdoklonalnosti po / pred, y = 0, če je psevdoklon pred manjši od 2). Ocena je ponovljena 10-krat z različnimi naključnimi števili, ki so pri vseh različicah enaka (parna primerjava). Ena ocena ima namreč velik šum: AUC posameznega zagona se med ponovitvami razlikuje s sd 0,01–0,08. Z istim postopkom smo ponovno ocenili vseh 18 obstoječih zagonov (`rna_tcr`, `rna_flux_tcr`, `flux_tcr`; P23 in P24 × semena 0–2) in šest zagonov `rna_gem_tcr`.
- **Primerjava:** `skripte/primerjava_tcr.py`. Za vsak zagon povprečni AUC čez ponovitve ± sd in AUC povprečja rangov čez ponovitve; ansambel je povprečje rangov čez semena. Tri ravni: vse celice krvi pred zdravljenjem (interval bootstrap po klonih, 2000 ponovitev), celice iz klonov z eno celico pred zdravljenjem (številčnost klona jih ne loči) in raven klonov (vsak klon enkrat, DeLong). Izhodišče je številčnost klona v krvi pred zdravljenjem (`krv_pred`). Ali model nosi informacijo onkraj številčnosti klona, preveri ocena »številčnost klona, nato model« (razvrstitev po številčnosti klona, model uredi le celice iz klonov enake številčnosti).

## Rezultati

**AUC ekspanzije.** Ansambel je povprečje rangov čez semena; v oklepaju 95-% interval (celice in kloni z eno celico: bootstrap po klonih; raven klonov: DeLong). Pri P24 sta med 475 kloni z eno celico le 2 ekspandirana, zato je AUC v stolpcu »Kloni z eno celico« pri P24 zelo negotov.

#### P23

Celic krvi pred zdravljenjem 1159 (ekspandiranih 364), klonov 634 (ekspandiranih 27), klonov z eno celico 548 (ekspandiranih 10).

| Ocena | Celice | Kloni z eno celico | Raven klonov |
|---|---|---|---|
| številčnost klona (kri pred) | 0,958 (0,746–0,984) | 0,500 (0,500–0,500) | 0,766 (0,670–0,863) |
| RNA + TCR, ansambel | 0,963 (0,802–0,986) | 0,923 (0,851–0,972) | 0,912 (0,876–0,948) |
| RNA + fluksi + TCR, ansambel | 0,929 (0,783–0,962) | 0,938 (0,905–0,965) | 0,908 (0,879–0,938) |
| RNA + Human-GEM + TCR, ansambel | 0,961 (0,809–0,985) | 0,858 (0,698–0,979) | 0,892 (0,829–0,954) |
| fluksi + TCR, ansambel | 0,808 (0,611–0,867) | 0,453 (0,270–0,627) | 0,608 (0,491–0,724) |
| samo TCR, ansambel | 0,894 (0,701–0,941) | 0,442 (0,285–0,628) | 0,712 (0,596–0,829) |

Posamezni zagoni (AUC na celicah, povprečje ± sd čez ponovitve ocene; v oklepaju izvirni zapis):

| Različica | seme 0 | seme 1 | seme 2 |
|---|---|---|---|
| RNA + TCR | 0,903 ± 0,012 (0,906) | 0,796 ± 0,037 (0,782) | 0,885 ± 0,068 (0,923) |
| RNA + fluksi + TCR | 0,756 ± 0,042 (0,742) | 0,858 ± 0,052 (0,908) | 0,910 ± 0,009 (0,909) |
| RNA + Human-GEM + TCR | 0,905 ± 0,018 | 0,866 ± 0,024 | 0,876 ± 0,036 |
| fluksi + TCR | 0,747 ± 0,015 (0,745) | 0,550 ± 0,065 (0,476) | 0,659 ± 0,031 (0,780) |
| samo TCR | 0,859 ± 0,021 | 0,868 ± 0,013 | 0,784 ± 0,020 |

#### P24

Celic krvi pred zdravljenjem 523 (ekspandiranih 23), klonov 497 (ekspandiranih 7), klonov z eno celico 475 (ekspandiranih 2).

| Ocena | Celice | Kloni z eno celico | Raven klonov |
|---|---|---|---|
| številčnost klona (kri pred) | 0,950 (0,721–0,998) | 0,500 (0,500–0,500) | 0,846 (0,662–1,000) |
| RNA + TCR, ansambel | 0,963 (0,898–0,993) | 0,927 (0,838–1,000) | 0,953 (0,907–0,998) |
| RNA + fluksi + TCR, ansambel | 0,972 (0,890–0,995) | 0,899 (0,780–1,000) | 0,944 (0,885–1,000) |
| RNA + Human-GEM + TCR, ansambel | 0,930 (0,778–0,994) | 0,976 (0,958–0,989) | 0,956 (0,913–0,999) |
| fluksi + TCR, ansambel | 0,897 (0,651–0,976) | 0,470 (0,310–0,635) | 0,777 (0,597–0,957) |
| samo TCR, ansambel | 0,853 (0,451–0,968) | 0,591 (0,195–0,977) | 0,706 (0,466–0,946) |

Posamezni zagoni (AUC na celicah, povprečje ± sd čez ponovitve ocene; v oklepaju izvirni zapis):

| Različica | seme 0 | seme 1 | seme 2 |
|---|---|---|---|
| RNA + TCR | 0,852 ± 0,025 (0,916) | 0,758 ± 0,017 (0,773) | 0,850 ± 0,017 |
| RNA + fluksi + TCR | 0,858 ± 0,020 (0,848) | 0,792 ± 0,034 (0,806) | 0,821 ± 0,025 (0,785) |
| RNA + Human-GEM + TCR | 0,801 ± 0,034 | 0,765 ± 0,011 | 0,786 ± 0,016 |
| fluksi + TCR | 0,812 ± 0,015 (0,813) | 0,706 ± 0,038 (0,659) | 0,705 ± 0,076 (0,851) |
| samo TCR | 0,843 ± 0,026 | 0,729 ± 0,012 | 0,753 ± 0,024 |

**Zagoni samo TCR po ravneh** (povprečje rangov čez 10 ponovitev ocene):

| Zagon | Celice, povprečje ± sd | Celice, povprečje rangov | Kloni z eno celico | Raven klonov |
|---|---|---|---|---|
| P23 s0 | 0,859 ± 0,021 | 0,904 | 0,533 | 0,695 |
| P23 s1 | 0,868 ± 0,013 | 0,879 | 0,467 | 0,680 |
| P23 s2 | 0,784 ± 0,020 | 0,784 | 0,443 | 0,627 |
| P24 s0 | 0,843 ± 0,026 | 0,892 | 0,595 | 0,773 |
| P24 s1 | 0,729 ± 0,012 | 0,730 | 0,508 | 0,568 |
| P24 s2 | 0,753 ± 0,024 | 0,801 | 0,626 | 0,624 |

**Številčnost klona, nato model.** Celice so razvrščene po številčnosti klona, model pa uredi le celice iz klonov enake številčnosti. Če je taka ocena boljša od same številčnosti klona, model nosi informacijo onkraj številčnosti klona.

| Ocena | P23 celice | P23 kloni | P24 celice | P24 kloni |
|---|---|---|---|---|
| številčnost klona (kri pred) | 0,958 (0,746–0,984) | 0,766 (0,670–0,863) | 0,950 (0,721–0,998) | 0,846 (0,662–1,000) |
| številčnost klona, nato samo TCR | 0,958 (0,745–0,984) | 0,750 (0,631–0,869) | 0,955 (0,741–0,998) | 0,869 (0,653–1,000) |
| številčnost klona, nato RNA + TCR | 0,967 (0,798–0,988) | 0,907 (0,870–0,945) | 0,987 (0,930–0,999) | 0,966 (0,920–1,000) |

Razlika do same številčnosti klona na celicah: samo TCR P23 −0,001 [−0,010; 0,004], P24 +0,005 [−0,062; 0,106]; RNA + TCR P23 +0,008 [0,003; 0,053], P24 +0,037 [0,001; 0,215].

**Kako samo TCR pride do AUC.** Delež celic z y > 0 po številčnosti klona v krvi pred zdravljenjem (povprečje čez semena):

| Bolnik | Celic klona v krvi pred | Celic | Delež ekspandiranih | Delež y > 0, samo TCR | Delež y > 0, RNA + TCR |
|---|---|---|---|---|---|
| P23 | 1 | 548 | 0,02 | 0,07 | 0,07 |
| P23 | 2 | 68 | 0,18 | 0,18 | 0,44 |
| P23 | 3–5 | 119 | 0,17 | 0,56 | 0,71 |
| P23 | 6–10 | 115 | 0,11 | 0,98 | 0,94 |
| P23 | >10 | 309 | 1,00 | 1,00 | 1,00 |
| P24 | 1 | 475 | 0,00 | 0,07 | 0,03 |
| P24 | 2 | 26 | 0,12 | 0,26 | 0,26 |
| P24 | 3–5 | 10 | 0,60 | 0,43 | 0,41 |
| P24 | >10 | 12 | 1,00 | 1,00 | 1,00 |

Ker imajo vse celice klona enak vhod, so njihove vložitve pri modelu `tcr` skoraj enake in se v dekodiranem prostoru TCR združijo v isti psevdoklon. Psevdoklon pred zdravljenjem je tako približno klon sam, y > 0 pa je mogoč le, če ima psevdoklon pred vsaj dve celici. Delež celic z y > 0 zato raste s številčnostjo klona (P23: 0,07 pri klonih z eno celico, 0,98 in 1,00 pri klonih s 6–10 in več kot 10 celicami), kloni z več kot 10 celicami pa so pri obeh bolnikih v celoti ekspandirani. RNA + TCR ima pri velikih klonih enak vzorec. Razlika je pri klonih z eno celico: pri P23 imajo ekspandirane celice iz teh klonov pri RNA + TCR y > 0 v 28–64 % ponovitev ocene (neekspandirane v 5–8 %), pri samo TCR v 4–10 % (neekspandirane v 5–9 %).

## Ugotovitve

1. **Samo TCR ne preseže številčnosti klona.** Ansambel samo TCR doseže na celicah 0,894 (P23) in 0,853 (P24), številčnost klona 0,958 in 0,950 (razlika P23 −0,065 [−0,110; −0,025], P24 −0,096 [−0,385; 0,021]). Na ravni klonov 0,712 in 0,706 proti 0,766 in 0,846 (DeLong p = 0,16 in p = 0,29). Med celicami iz klonov z vsaj dvema celicama je samo TCR pri obeh bolnikih slabši od številčnosti klona (P23 −0,180 [−0,289; −0,034], P24 −0,174 [−0,467; −0,031]).
2. **Pri klonih z eno celico samo TCR nima signala:** P23 0,442 [0,285; 0,628], P24 0,591 [0,195; 0,977] (le dva ekspandirana klona). RNA + TCR tu doseže 0,923 in 0,927, razlika do samo TCR je P23 +0,482 [0,299; 0,652], P24 +0,336 [0,019; 0,666]. Fluksi + TCR se obnašajo kot samo TCR (0,453 in 0,470): fluksi scFEA brez transkriptoma signala ne dodajo.
3. **RNA + TCR je boljši od samo TCR tudi na vseh celicah in na ravni klonov:** na celicah P23 +0,069 [0,031; 0,129], P24 +0,110 [0,013; 0,476]; na ravni klonov 0,912 proti 0,712 (DeLong p < 0,001) in 0,953 proti 0,706 (p = 0,03).
4. **Samo TCR številčnosti klona ne doda ničesar, RNA + TCR doda.** Ocena »številčnost klona, nato model« je pri samo TCR enaka sami številčnosti klona (P23 −0,001 [−0,010; 0,004], P24 +0,005 [−0,062; 0,106]), pri RNA + TCR pa boljša na celicah (P23 +0,008 [0,003; 0,053], P24 +0,037 [0,001; 0,215]). Na ravni klonov je pri P23 0,907 (0,870–0,945) proti 0,766 (0,670–0,863), pri P24 (0,966 proti 0,846) se intervala prekrivata.
5. **Mehanizem.** Model iz samega TCR vidi številčnost klona le kot število enakih vhodov in ekspanzijo napove za celice velikih klonov. Napoved ekspanzije iz samega TCR je torej posredno merilo številčnosti klona, informacija onkraj številčnosti klona pa prihaja iz transkriptoma.
6. **Semena se precej razlikujejo.** AUC posameznih zagonov samo TCR na celicah je 0,73–0,87 (sd ponovitev ocene 0,01–0,03), pri RNA + TCR 0,76–0,90. Zato so sklepi narejeni na ansamblih in ravneh, ne na posameznih zagonih.

**Posledica.** Ablacija potrdi sklep preverbe klonov z istim modelom: AUC na celicah je pri vseh različicah večinoma številčnost klona, signal pri majhnih klonih pa ima le transkriptom. Samo TCR ni uporabna različica za napoved ekspanzije, je pa dobra kontrola za Rezultate (koliko AUC prinese samo identiteta klona).

## Preverbe

- **Ponovitev obstoječih ocen:** postopek `ekspanzija_mc.py` z naključnimi števili iz `napoved_rna.py` da enak AUC kot `napoved_rna.py` (zagon GEM P23 s0: 0,9259727693689958).
- **Paket `learn_emb`:** pri istem semenu enak kot pri `rna_tcr`; nadaljevanje učenja iz vmesnega stanja da enake izgube in uteži kot neprekinjeno učenje (preizkus na CPU).
- **Vmesni model:** P23 s0 po 10 000 korakih ima AUC 0,872 ± 0,038 (po 20 000 korakih 0,859 ± 0,021), daljše učenje rezultata ne spremeni.
- **AUC v logih je en sam vzorec.** Pri nekaterih zagonih je AUC iz loga nad vsemi desetimi ponovitvami ocene (`flux_tcr` P23 s2: log 0,780, ponovitve 0,659 ± 0,031; `flux_tcr` P24 s2: 0,851 proti 0,705 ± 0,076; `rna_tcr` P24 s0: 0,916 proti 0,852 ± 0,025). Primerjava zato uporablja ponovitve, ne logov.
- **`rna_tcr` P24 s2** nima `preds.npz`, zato je ocenjen iz enkoderjev (0,850 ± 0,017).
- **Varnostne kopije:** modeli, napovedi in ocene vseh šestih zagonov so v mapi projekta, preverjene z md5 proti datotekam na runtimeih.
- **Dve različici povzetka ocene.** Prvi runtime je ocenjeval s starejšo `ekspanzija_mc.py` (stolpec s povprečjem y), drugi z novejšo (povprečje rangov). Datoteke `ocene/*.npz` so pri obeh enake, `primerjava_tcr.py` povprečje rangov izračuna sama.

**Izhodi:** `rezultati/napoved_tcr/` (zagoni.csv, auc.csv, primerjave.csv, mehanizem_y.csv, tabele.md, povzetek.json). Modeli in ocene po celicah so v mapi projekta `diploma-rezultati/trim_tcr/` (`runs/`, `ocena_colab/`, `ocena_colab_druga/`, `ocena_vmesna/`, `primerjava/20261208-072716/`).
