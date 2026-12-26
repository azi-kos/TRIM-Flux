<!-- Samo rezultati (razprava je v ločenem poglavju, navodila Biokemija v1.2).
     Številke: rezultati/napoved_tcr/ (ponovljena ocena vseh različic), rezultati/tabele.md (izhodiščni klasifikatorji),
     rezultati/napoved_rna_gem/ (napoved stanja RNA), rezultati/preizkus_gem/ (logistična regresija),
     rezultati/kontrole/ (ničelni model, obrnjen čas, premik klonov).
     Kontrolni seznam: vsak prikazan rezultat opisan v besedilu s sklicem; opis POD sliko, pri tabeli NAD tabelo;
     decimalna vejica, ločilo tisočic nad 9999. -->

# Rezultati

## Opis podatkov in kontrola kakovosti

Po kontroli kakovosti je ostalo 69 930 celic 28 bolnikov, od tega 44 403 celic T CD4+ in 25 527 celic T CD8+. V krvi pred zdravljenjem je bilo 17 963 celic, v krvi po zdravljenju 15 342, v tumorju pred zdravljenjem 8702 in v tumorju po zdravljenju 27 923 (tabela P1 v Prilogi). Celice so imele 48 110 različnih zaporedij CDR3β. Vzorca krvi pred zdravljenjem in po njem je imelo 24 bolnikov, vse štiri kvadrante pa štirje bolniki (18, 19, 24 in 27). Merilo za izbiro izpuščenih bolnikov, vsaj 20 celic iz ekspandiranih klonov v krvi pred zdravljenjem, je izpolnilo 12 bolnikov. Pri 24 bolnikih z obema vzorcema krvi je bilo v krvi pred zdravljenjem 189 ekspandiranih klonov, od tega 70 z eno samo celico.

Pri bolniku 23 smo napoved vrednotili na 1159 celicah iz krvi pred zdravljenjem, od katerih jih je bilo 364 iz 27 ekspandiranih klonov; od 634 klonov jih je imelo 548 eno samo celico, med njimi je bilo 10 ekspandiranih. Pri bolniku 24 smo jo vrednotili na 523 celicah, od katerih jih je bilo 23 iz 7 ekspandiranih klonov; od 497 klonov jih je imelo 475 eno celico, ekspandirana pa sta bila dva.

## Ponovitev modela TRIM in primerjava z izhodiščnimi klasifikatorji

Različica RNA + TCR je ekspanzijo v posameznih zagonih napovedala z AUC med 0,796 in 0,903 pri bolniku 23 ter med 0,758 in 0,852 pri bolniku 24 (tabela P5 v Prilogi). Izhodiščni klasifikatorji na RNA, TCR ali obojem so pri bolniku 23 dosegli AUC med 0,397 in 0,518, pri bolniku 24 pa med 0,153 in 0,659 (tabela P4 v Prilogi). Najboljši izhodiščni klasifikator je bil pri bolniku 23 kNN na TCR (AUC 0,518), pri bolniku 24 pa kNN na RNA in TCR (AUC 0,659). Spodnja meja intervala bootstrap po klonih je bila nad AUC najboljšega izhodiščnega klasifikatorja v štirih od petih zagonov različice RNA + TCR; izjema je bil zagon s semenom 1 pri bolniku 24. Enako je veljalo na celicah, na katerih smo testirali izhodiščna klasifikatorja, to je na celicah z zaporedji CDR3β, ki jih v učni množici ni bilo (pri bolniku 23 1153 od 1159 celic, pri bolniku 24 507 od 523). Večplastni perceptron je imel pri bolniku 24 na RNA ter na RNA in TCR AUC pod 0,5 (0,153–0,348).

Pri pragu z največjim Youdenovim indeksom je različica RNA + TCR pri bolniku 23 kot ekspandirane prepoznala 84–92 % celic iz ekspandiranih klonov pri specifičnosti 0,78–0,94, pri bolniku 24 pa 91 % oziroma 57 % celic pri specifičnosti 0,94 oziroma 0,99.

## Ponovljivost med semeni in ponovitvami vrednotenja

AUC iste različice pri istem bolniku se je med semeni razlikovala do 0,107 pri različici RNA + TCR, do 0,154 pri različici RNA + fluksi + TCR, do 0,197 pri različici fluksi + TCR in do 0,114 pri ablaciji samo TCR (tabela P5). Razlike med semeni so bile torej večje od večine razlik med različicami. Standardni odklon desetih vrednotenj istega modela je bil med 0,009 in 0,076, kar kaže, da je del raztrosa posledica naključnosti same napovedi in ne učenja. Zapisana AUC enega vrednotenja je bila pri nekaterih zagonih nad vsemi desetimi ponovitvami (na primer 0,780 proti 0,659 ± 0,031 pri različici fluksi + TCR s semenom 2 pri bolniku 23), zato v nadaljevanju primerjamo ponovljene ocene in ansamble semen. Ponovljeni zagon različice fluksi + TCR pri bolniku 23 s semenom 0 je dal podobno razvrstitev celic kot prvi (Spearmanov koeficient korelacije ocen 0,97).

Model je velikemu deležu celic pripisal oceno $y_i = 0$ (enačba 4), ker je bila povprečna številčnost njihovega psevdoklona v krvi pred zdravljenjem manjša od 2. Pri različicah z RNA je bil ta delež pri bolniku 23 med 48 in 54 %, pri bolniku 24 pa med 90 in 96 %. Umerjanje praga psevdoklonov se je v 6 od 17 zagonov prvih treh različic ustavilo po 50 ponovitvah pri najmanjši vrednosti $\tau \approx 0{,}77$, ne da bi število psevdoklonov doseglo število klonov; to se je zgodilo v vseh treh zagonih različice fluksi + TCR pri bolniku 24 in v obeh zagonih različice RNA + TCR pri istem bolniku.

## Številčnost klona kot izhodišče

Številčnost klona v krvi pred zdravljenjem je ekspanzijo napovedala z AUC 0,958 pri bolniku 23 in 0,950 pri bolniku 24 (slika 6). To je več kot v katerem koli posameznem zagonu modela (tabela P5). Ansambli semen različic z RNA so jo dosegli, ne pa presegli: pri bolniku 23 je bila razlika do ansambla različice RNA + TCR 0,005 (95-odstotni interval od −0,007 do 0,060), pri bolniku 24 pa 0,014 (od −0,059 do 0,216). Število celic klona samo pri izpuščenem bolniku je dalo skoraj enako AUC kot število prek vseh bolnikov (0,959 in 0,929), število celic klona v tumorju pred zdravljenjem pa ekspanzije pri bolniku 24 ni napovedalo (0,535).

Ekspandirane celice so izvirale iz malo klonov. Pri bolniku 23 je bilo od 364 celic iz ekspandiranih klonov 309 iz štirih klonov z več kot 10 celicami v krvi pred zdravljenjem. Delež ekspandiranih klonov je naraščal s številčnostjo klona: med kloni z eno celico je bil 1,8 % pri bolniku 23 in 0,4 % pri bolniku 24, vsi kloni z več kot 10 celicami pa so bili ekspandirani (slika 7A, B).

Delež celic iz ekspandiranih klonov se je med 24 bolniki z obema vzorcema krvi gibal od 0 do 31 % in je bil povezan z razmerjem med številom celic, zajetih v krvi po zdravljenju in pred njim (Spearmanov ρ = 0,58, *p* = 0,003; slika 7C). Pri oznaki iz deležev je bila povezava šibkejša (ρ = 0,32, *p* = 0,13). Pri bolniku 23 je oznaka iz deležev spremenila oznako 62 od 1159 celic (302 ekspandirani namesto 364), številčnost klona je pri njej dosegla AUC 0,931, ansambel različice RNA + TCR pa 0,894. Bolnik 23 je bil med vsemi bolniki najbolj klonalen: v klonih z eno celico je bilo le 47 % njegovih celic iz krvi pred zdravljenjem, pri ostalih bolnikih z obema vzorcema krvi pa od 63 do 99 %.

## Primerjava vseh različic na treh ravneh

Ansamble vseh petih različic in številčnost klona smo primerjali na vseh celicah, na celicah iz klonov z eno celico in na ravni klonov (slika 6, tabela P3 v Prilogi).

Na vseh celicah so bile različice z RNA blizu številčnosti klona (0,929–0,963 pri bolniku 23 in 0,930–0,972 pri bolniku 24), različici brez transkriptoma pa pod njo: fluksi + TCR 0,808 in 0,897, samo TCR 0,894 in 0,853. Razlika do številčnosti klona je bila statistično značilna pri različici fluksi + TCR (bolnik 23: −0,150, *p* = 0,002) in pri ablaciji samo TCR (−0,065, *p* = 0,005).

Med celicami iz klonov z eno celico, kjer številčnost klona ne loči celic (AUC 0,500), so ekspandirane klone prepoznale samo različice s transkriptomom. Pri bolniku 23 je ansambel različice RNA + fluksi + TCR dosegel AUC 0,938, RNA + TCR 0,923 in RNA + Human-GEM + TCR 0,858, medtem ko sta bili različici brez transkriptoma na ravni naključnega ugibanja (fluksi + TCR 0,453, samo TCR 0,442). Razlika med različicami z RNA in ablacijo samo TCR je bila od 0,417 do 0,496 (*p* ≤ 0,001). Pri bolniku 24 so bile vrednosti podobne (0,899–0,976 proti 0,470 in 0,591), vendar sta bila med kloni z eno celico ekspandirana le dva.

Na ravni klonov so različice z RNA pri bolniku 23 presegle številčnost klona (0,892–0,912 proti 0,766; parni DeLongov test *p* ≤ 0,006), različica fluksi + TCR pa je bila pod njo (0,608; *p* = 0,005). Ablacija samo TCR se od številčnosti klona ni statistično značilno razlikovala (0,712; *p* = 0,16). Pri bolniku 24 se od številčnosti klona ni razlikovala nobena različica (*p* ≥ 0,13), razlike do ablacije samo TCR pa so bile značilne pri vseh treh različicah z RNA (*p* ≤ 0,028).

Ali model informacijo dodaja ali le ponavlja številčnost klona, smo preverili tudi tako, da smo celice razvrstili najprej po številčnosti klona in celice iz klonov enake številčnosti še po oceni modela. Pri bolniku 23 se je AUC z 0,958 povečala na 0,967 z ansamblom različice RNA + TCR (razlika 0,008; interval od 0,003 do 0,053; *p* < 0,001), podobno pri obeh ostalih različicah z RNA (0,966 in 0,967), pri različici fluksi + TCR in pri ablaciji samo TCR pa se ni spremenila (−0,001). Pri bolniku 24 je bila razlika pri različicah z RNA 0,034–0,039 (interval nad 0 pri RNA + TCR in RNA + fluksi + TCR).

![Slika 6: AUC ansamblov semen vseh petih različic modela TRIM in izhodišča iz številčnosti klona pri izpuščenem bolniku 23 (A) in 24 (B) na treh ravneh. Točka je AUC ansambla, črta pa njen 95-odstotni interval zaupanja (na celicah bootstrap po klonih, na ravni klonov po DeLongu). Pikčasta črta označuje naključno ugibanje. Med celicami iz klonov z eno celico številčnost klona celic ne loči, zato je njena AUC 0,500.](slike/auc_razlicice.png){width=88%}

![Slika 7: Ekspanzija klonov glede na številčnost klona in globino vzorčenja. A, B: delež ekspandiranih klonov med kloni izpuščenega bolnika 23 (A) in 24 (B), razvrščenimi po številu celic v krvi pred zdravljenjem; nad stolpcem je število ekspandiranih in vseh klonov, »–« pomeni, da v skupini ni bilo klonov. C: delež celic iz ekspandiranih klonov v krvi pred zdravljenjem in razmerje med številom celic v krvi po zdravljenju in pred njim pri 24 bolnikih z obema vzorcema krvi; ρ je Spearmanov koeficient korelacije, modri točki sta izpuščena bolnika.](slike/velikost_klona.png){width=78%}

## Kako model pride do napovedi

Ker ima ablacija samo TCR enak vhod za vse celice istega klona, se njene celice v generiranem prostoru TCR združijo v isti psevdoklon in ocena $y_i > 0$ je mogoča le, kadar ima psevdoklon pred zdravljenjem vsaj dve celici. Delež celic z oceno nad 0 je zato pri tej ablaciji naraščal s številčnostjo klona: pri bolniku 23 je bil 0,07 med kloni z eno celico, 0,56 med kloni s 3–5 celicami in 1,00 med kloni z več kot 10 celicami. Različica RNA + TCR je imela pri velikih klonih enak vzorec (0,98–1,00), razlikovala pa se je pri klonih z eno celico: tam so celice iz ekspandiranih klonov dobile oceno nad 0 v 28–64 % ponovitev vrednotenja (neekspandirane v 5–8 %), pri ablaciji samo TCR pa v 4–10 % (neekspandirane v 5–9 %).

## Napoved stanja RNA po zdravljenju

Napoved premika stanja RNA iz krvi pred zdravljenjem v kri po zdravljenju je bila pri bolniku 23 slabša od napovedi »brez spremembe« pri vseh različicah (napaka $E$ iz enačbe 5 od 1,20 do 1,32; tabela P6 v Prilogi), pri bolniku 24 pa boljša ($E$ od 0,57 do 0,65) in boljša tudi od povprečnega premika učnih bolnikov (1,08). Razlika med različicama s fluksi in brez njih pri glavnem kontrastu ni bila dokazana pri nobenem bolniku. Različica z Human-GEM je bila slabša od različice RNA + TCR pri obeh bolnikih (bolnik 23: +0,116; 95-odstotni interval od 0,085 do 0,143; bolnik 24: +0,068; od 0,039 do 0,092) in pri bolniku 23 pri vseh treh semenih.

Napoved prehoda iz krvi pred zdravljenjem v tumor po zdravljenju je bila boljša od povprečnega premika ($E$ 0,57 proti 0,63 pri bolniku 23 in 0,43 proti 0,74 pri bolniku 24), enako pa je veljalo za kontrolni prehod iz krvi v tumor pred zdravljenjem (0,61 proti 1,01), ki zdravljenja ne vključuje. Učinka zdravljenja znotraj tumorja model ni zajel ($E$ od 0,95 do 1,15, pri napovedi »brez spremembe« pa 1,00), napoved iz naključnih latentnih vektorjev pa je dala skoraj enake vrednosti kot napoved iz celic bolnika.

Na ravni klonov pri bolniku 23 (60 klonov) je bila napaka pri vseh različicah nad 1 ($E$ od 1,05 do 1,10), preprosto izhodišče regresije k povprečju pa je doseglo 0,86–0,93. Ujemanje odklonov klonov od skupnega premika bolnika je bilo pri izhodišču 0,68 (interval od 0,63 do 0,72), pri različicah z RNA + TCR in RNA + fluksi + TCR okoli 0 ali negativno (od −0,10 do 0,01), pri različici z Human-GEM pa 0,09–0,14; ko smo iz napovedi odstranili komponento regresije k povprečju, je bilo pri vseh devetih zagonih okoli 0.

## Ali metabolne značilke nosijo informacijo o ekspanziji

Preizkus z logistično regresijo na celicah iz klonov z eno celico (9694 celic 18 bolnikov, 70 ekspandiranih) je pokazal, da metabolne značilke ne presežejo transkriptoma (tabela P7). Vsi geni so dosegli AUC 0,890, naključno izbrani nabori genov enake velikosti pa v povprečju 0,893. Metabolni geni modela Human-GEM so bili nekoliko slabši od naključnih naborov (0,868; razlika −0,025, interval od −0,042 do −0,001). Ocene RAS so dosegle 0,817, povprečje podsistemov 0,705 in fluksi scFEA 0,627, kar je bil najšibkejši vhod poleg vložitev TCR (0,522). Omejitev pravil GPR na reakcije, izvedljive v celicah T, rezultata ni spremenila (+0,002). Sam podatek, ali je celica CD4+ ali CD8+, je dal AUC 0,792, število molekul UMI in genov pa 0,753; nad tema dvema sta vsi geni dodali 0,092 (interval od 0,024 do 0,163), fluksi scFEA pa 0,005 (od −0,051 do 0,079).

Izhodiščni klasifikator kNN na fluksih je pri semenih 0 in 1 dal enako AUC (bolnik 23: 0,515; bolnik 24: 0,486), pri semenu 2 pa drugačno. Ker je kNN determinističen, sta bili matriki fluksov iz prvih dveh zagonov scFEA enaki ali skoraj enaki, zato semena modela TRIM niso zajela negotovosti same ocene fluksov.

## Koliko informacije nosi oznaka ekspanzije

V ničelnem modelu, v katerem se noben klon ne spremeni in celice med vzorca razdeli samo globina vzorčenja, bi bilo pri 24 bolnikih ekspandiranih 195 ± 10 klonov, opazili pa smo jih 177 (slika 8A); med kloni z eno celico bi jih bilo 84 ± 8, opazili smo jih 67. Ekspanzija je bila statistično značilna le pri 10 klonih, od tega pri dveh z eno celico. Pri bolniku 23 je številčnost klona v ničelnem modelu dosegla AUC 0,903 (interval od 0,59 do 0,96), opažena pa je bila 0,959 (*p* = 0,09); pri bolniku 24 sta bili vrednosti 0,931 in 0,949 (*p* = 0,53). AUC ničelnega modela je sledila razmerju med številom celic, zajetih po zdravljenju in pred njim (Spearmanov ρ = 0,85).

Logistična regresija na vhodu RNA je ekspanzijo klonov z eno celico napovedala z AUC 0,922, krčenje v obrnjenem času pa z 0,919 (razlika 0,003; interval od −0,041 do 0,049; slika 8B); pri bolniku 23 sta bili obe vrednosti 0,947.

Premika stanja RNA posameznega klona med vzorcema ni bilo mogoče ponoviti: ujemanje dveh neodvisnih polovic celic istega klona je bilo od 0,04 do 0,06, ujemanje stanja klona pred zdravljenjem, ki je služilo kot pozitivna kontrola, pa od 0,70 do 0,86 (257 klonov; slika 8C).

![Slika 8: Koliko informacije o odzivu na zdravljenje nosita oznaka ekspanzije in signal RNA. A: opažena AUC številčnosti klona v primerjavi z AUC v ničelnem modelu vzorčenja pri 24 bolnikih; črta označuje enakost. B: AUC logistične regresije na vhodu RNA za napoved ekspanzije naprej in za napoved krčenja v obrnjenem času (kloni z eno celico). C: ujemanje dveh polovic celic istega klona za stanje klona pred zdravljenjem in za premik klona med vzorcema, za prvih 5, 10 in 20 glavnih komponent.](slike/kontrole.png){width=78%}
