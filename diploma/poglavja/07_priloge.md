<!-- Priloge (neobvezne; ne štejejo v obseg 30 strani ±20 %).
     Vira tabele P1: data_labels.pkl in df_all_tcrs.pkl; tabela P3: rezultati/napoved_tcr/auc.csv. -->

# Priloge

Table: Tabela P1: Število celic po bolnikih in kvadrantih po kontroli kakovosti. GEO je oznaka bolnika v zbirki GEO. Kloni so različna zaporedja CDR3β pri bolniku. Zadnja stolpca navajata celice in klone v krvi pred zdravljenjem, ki so po zdravljenju ekspandirani (razdelek 3.2). Ker smo celice klonov šteli prek vseh bolnikov, imata nekaj ekspandiranih celic tudi bolnika 16 in 20, ki nimata vzorca krvi po zdravljenju. Bolnika, ki smo ju izpustili pri učenju, sta označena krepko.

| Bolnik | GEO | Kri pred | Kri po | Tumor pred | Tumor po | Skupaj | Kloni | Eksp. celice | Eksp. kloni |
|--------|------|-------:|-------:|-------:|-------:|-------:|-------:|--------:|--------:|
| 0 | P01 | 571 | 449 | 0 | 0 | 1020 | 911 | 18 | 7 |
| 1 | P02 | 341 | 369 | 0 | 0 | 710 | 642 | 10 | 4 |
| 2 | P04 | 846 | 800 | 0 | 0 | 1646 | 1395 | 41 | 8 |
| 3 | P05 | 676 | 683 | 0 | 0 | 1359 | 1058 | 75 | 8 |
| 4 | P08 | 447 | 460 | 0 | 0 | 907 | 779 | 26 | 5 |
| 5 | P09 | 854 | 788 | 0 | 0 | 1642 | 1457 | 22 | 12 |
| 6 | P10 | 804 | 473 | 0 | 0 | 1277 | 1118 | 14 | 5 |
| 7 | P12 | 1021 | 1150 | 0 | 0 | 2171 | 1888 | 76 | 22 |
| 8 | P13 | 1088 | 1219 | 0 | 321 | 2628 | 2319 | 2 | 2 |
| 9 | P14 | 409 | 503 | 0 | 1088 | 2000 | 1358 | 54 | 4 |
| 10 | P15 | 842 | 1056 | 0 | 2034 | 3932 | 2583 | 49 | 13 |
| 11 | P16 | 334 | 401 | 0 | 1985 | 2720 | 1553 | 26 | 6 |
| 12 | P17 | 380 | 343 | 0 | 0 | 723 | 709 | 0 | 0 |
| 13 | P18 | 803 | 0 | 2942 | 1781 | 5526 | 2161 | 0 | 0 |
| 14 | P19 | 468 | 421 | 0 | 1602 | 2491 | 2202 | 7 | 6 |
| 15 | P20 | 824 | 537 | 0 | 2425 | 3786 | 2158 | 2 | 2 |
| 16 | P21 | 464 | 0 | 0 | 1950 | 2414 | 1597 | 1 | 1 |
| 17 | P22 | 540 | 494 | 0 | 1915 | 2949 | 2268 | 0 | 0 |
| 18 | P23 | 600 | 918 | 33 | 1600 | 3151 | 2263 | 102 | 24 |
| 19 | P24 | 674 | 467 | 1338 | 464 | 2943 | 2389 | 5 | 4 |
| 20 | P25 | 1196 | 0 | 0 | 604 | 1800 | 1566 | 2 | 2 |
| 21 | P26 | 636 | 228 | 0 | 778 | 1642 | 1376 | 1 | 1 |
| 22 | P27 | 0 | 0 | 1462 | 1379 | 2841 | 1828 | 0 | 0 |
| **23** | **P28** | **1159** | **1290** | **0** | **1811** | **4260** | **2384** | **364** | **27** |
| **24** | **P29** | **523** | **709** | **1888** | **2791** | **5911** | **3947** | **23** | **7** |
| 25 | P30 | 445 | 311 | 0 | 597 | 1353 | 1062 | 8 | 2 |
| 26 | P31 | 580 | 723 | 0 | 1695 | 2998 | 1623 | 133 | 19 |
| 27 | P32 | 438 | 550 | 1039 | 1103 | 3130 | 2194 | 1 | 1 |
| skupaj | | 17 963 | 15 342 | 8702 | 27 923 | 69 930 | | 1062 | 192 |

Table: Tabela P2: Hiperparametri avtokodirnika TCR (razdelek 3.3), scFEA (razdelek 3.4) in modela TRIM (razdelek 3.6). Pri modelu TRIM so enaki za vse različice in bolnike. Vsi uporabljajo optimizator Adam.

| Hiperparameter | Vrednost |
|---|---:|
| **avtokodirnik TCR** | |
| število kanalov konvolucijskih plasti (jedro 3, korak 2) | 512, 256, 128 |
| razsežnost vložitve | 100 |
| število korakov učenja | 50 100 |
| velikost paketa | 1024 |
| hitrost učenja | 0,001 |
| utež kazni za velikost vložitve | 0,001 |
| **scFEA** | |
| število epoh (vse celice kosa v vsaki epohi) | 100 |
| hitrost učenja | 0,008 |
| seme v izvorni kodi | 16 |
| največje število celic v kosu | 5000 |
| **model TRIM** | |
| število korakov učenja | 20 000 |
| velikost paketa | 4096 |
| hitrost učenja | 0,001 |
| razsežnost latentnega prostora $d$ | 1024 |
| razsežnost vektorja pogoja | 128 |
| število celic za vektorje pogojev | 5120 |
| utež $\lambda_{\mathrm{KL}}$ | 15 |
| uteži $\lambda_{\mathrm{RNA}}$, $\lambda_{\mathrm{fluks}}$, $\lambda_{\mathrm{TCR}}$ | 1 |
| utež $\lambda_{\mathrm{vl}}$ | 10 |
| rob kontrastne izgube $\delta$ | 10 |
| **značilke Human-GEM** | |
| najmanjši delež celic z neničelno oceno pravila | 1 % |
| najmanjši delež celic T z zaznanim genom | 1 % |
| število podsistemov na celico | 106 |

Table: Tabela P3: AUC ansamblov semen vseh različic in izhodišča iz številčnosti klona na treh ravneh (slika 6). V oklepaju je 95-odstotni interval zaupanja: na ravni celic bootstrap po klonih, na ravni klonov po DeLongu. Pri bolniku 24 sta bila med kloni z eno celico ekspandirana le dva, zato je interval v tem stolpcu zelo širok.

| Ocena | Vse celice | Celice iz klonov z eno celico | Raven klonov |
|---|---|---|---|
| **bolnik 23** | 1159 celic (364 ekspandiranih) | 548 celic (10) | 634 klonov (27) |
| številčnost klona | 0,958 (0,746–0,984) | 0,500 | 0,766 (0,670–0,863) |
| RNA + TCR | 0,963 (0,802–0,986) | 0,923 (0,851–0,972) | 0,912 (0,876–0,948) |
| RNA + fluksi + TCR | 0,929 (0,783–0,962) | 0,938 (0,905–0,965) | 0,908 (0,879–0,938) |
| RNA + Human-GEM + TCR | 0,961 (0,809–0,985) | 0,858 (0,698–0,979) | 0,892 (0,829–0,954) |
| fluksi + TCR | 0,808 (0,611–0,867) | 0,453 (0,270–0,627) | 0,608 (0,491–0,724) |
| samo TCR | 0,894 (0,701–0,941) | 0,442 (0,285–0,628) | 0,712 (0,596–0,829) |
| **bolnik 24** | 523 celic (23) | 475 celic (2) | 497 klonov (7) |
| številčnost klona | 0,950 (0,721–0,998) | 0,500 | 0,846 (0,662–1,000) |
| RNA + TCR | 0,963 (0,898–0,993) | 0,927 (0,838–1,000) | 0,953 (0,907–0,998) |
| RNA + fluksi + TCR | 0,972 (0,890–0,995) | 0,899 (0,780–1,000) | 0,944 (0,885–1,000) |
| RNA + Human-GEM + TCR | 0,930 (0,778–0,994) | 0,976 (0,958–0,989) | 0,956 (0,913–0,999) |
| fluksi + TCR | 0,897 (0,651–0,976) | 0,470 (0,310–0,635) | 0,777 (0,597–0,957) |
| samo TCR | 0,853 (0,451–0,968) | 0,591 (0,195–0,977) | 0,706 (0,466–0,946) |

Table: Tabela P4: AUC izhodiščnih klasifikatorjev kNN in večplastnega perceptrona (razdelek 3.8). Pri vhodih, ki smo jih uporabili v več zagonih z različnimi rezultati, je naveden razpon vrednosti.

| Klasifikator | Vhod | Bolnik 23 | Bolnik 24 |
|---|---|---|---|
| kNN | RNA | 0,485 | 0,652 |
| kNN | TCR | 0,518 | 0,419 |
| kNN | RNA in TCR | 0,488 | 0,659 |
| kNN | fluksi | 0,506–0,515 | 0,461–0,486 |
| kNN | fluksi in TCR | 0,464 | 0,206 |
| NN | RNA | 0,472 | 0,348 |
| NN | TCR | 0,476–0,481 | 0,457–0,477 |
| NN | RNA in TCR | 0,397–0,444 | 0,153–0,191 |
| NN | fluksi | 0,541–0,548 | 0,437–0,496 |
| NN | fluksi in TCR | 0,628–0,733 | 0,206–0,503 |

Table: Tabela P5: AUC napovedi klonske ekspanzije posameznih zagonov na vseh celicah iz krvi pred zdravljenjem. Navedeno je povprečje desetih vrednotenj istega modela ± standardni odklon; »–« pomeni, da zagona nismo izvedli.

| Različica | Bolnik | Seme 0 | Seme 1 | Seme 2 |
|---|---|---|---|---|
| RNA + TCR | 23 | 0,903 ± 0,012 | 0,796 ± 0,037 | 0,885 ± 0,068 |
|  | 24 | 0,852 ± 0,025 | 0,758 ± 0,017 | 0,850 ± 0,017 |
| RNA + fluksi + TCR | 23 | 0,756 ± 0,042 | 0,858 ± 0,052 | 0,910 ± 0,009 |
|  | 24 | 0,858 ± 0,020 | 0,792 ± 0,034 | 0,821 ± 0,025 |
| RNA + Human-GEM + TCR | 23 | 0,905 ± 0,018 | 0,866 ± 0,024 | 0,876 ± 0,036 |
|  | 24 | 0,801 ± 0,034 | 0,765 ± 0,011 | 0,786 ± 0,016 |
| fluksi + TCR | 23 | 0,747 ± 0,015 | 0,550 ± 0,065 | 0,659 ± 0,031 |
|  | 24 | 0,812 ± 0,015 | 0,706 ± 0,038 | 0,705 ± 0,076 |
| samo TCR | 23 | 0,859 ± 0,021 | 0,868 ± 0,013 | 0,784 ± 0,020 |
|  | 24 | 0,843 ± 0,026 | 0,729 ± 0,012 | 0,753 ± 0,024 |

Table: Tabela P6: Napaka napovedi premika stanja RNA $E$ (enačba 5) za glavni kontrast kri pred zdravljenjem → kri po zdravljenju in za prehode v tumor. Navedeno je povprečje treh semen, v oklepaju kosinus kota med napovedanim in pravim premikom. Vrednost $E = 1$ ustreza napovedi »brez spremembe«. Bolnik 23 nima vzorca tumorja pred zdravljenjem.

| Kontrast | Bolnik | Povprečni premik | RNA + TCR | RNA + fluksi + TCR | RNA + Human-GEM + TCR |
|---|---|---|---|---|---|
| kri pred → kri po | 23 | 1,10 (0,61) | 1,20 (0,55) | 1,20 (0,64) | 1,32 (0,46) |
|  | 24 | 1,08 (0,07) | 0,59 (0,85) | 0,57 (0,83) | 0,65 (0,76) |
| kri pred → tumor po | 23 | 0,63 (0,84) | 0,57 (0,87) | 0,62 (0,84) | 0,57 (0,87) |
|  | 24 | 0,74 (0,76) | 0,43 (0,92) | 0,51 (0,88) | 0,48 (0,91) |
| tumor pred → tumor po | 24 | 0,97 (0,41) | 0,95 (0,32) | 1,03 (0,15) | 1,15 (0,10) |
| kri pred → tumor pred | 24 | 1,01 (0,56) | 0,61 (0,82) | 0,64 (0,81) | 0,69 (0,78) |

Table: Tabela P7: AUC logistične regresije za napoved ekspanzije klonov z eno celico pri 18 bolnikih, po naborih značilk. V oklepaju je 95-odstotni interval bootstrap po bolnikih. Naključni nabori genov so povprečje desetih ponovitev.

| Nabor značilk | AUC |
|---|---|
| vhod RNA modela TRIM (100 komponent PCA) | 0,902 (0,845–0,937) |
| naključni nabori genov | 0,893 (0,837–0,929) |
| vsi geni (30 komponent PCA) | 0,890 (0,814–0,936) |
| programi aktivacije in citotoksičnosti | 0,881 (0,824–0,930) |
| metabolni geni Human-GEM | 0,868 (0,815–0,904) |
| ocene RAS, reakcije celic T | 0,817 (0,766–0,861) |
| CD4+ ali CD8+ | 0,792 (0,730–0,847) |
| kakovost celice (število UMI in genov) | 0,753 (0,650–0,825) |
| podsistemi Human-GEM, celice T | 0,705 (0,624–0,769) |
| fluksi scFEA | 0,627 (0,540–0,708) |
| vložitve TCR | 0,522 (0,459–0,596) |

## Dodatne metode

**Izračun fluksov scFEA (razdelek 3.4).** Izvorno kodo scFEA smo prilagodili novejšim različicam knjižnic in počasno zanko za sestavo vhoda mreže zamenjali z vektoriziranim izračunom, katerega ujemanje smo preverili na manjšem vzorcu. Celice smo v vrstnem redu iz predobdelave razdelili na 14 kosov; skupno izražanje celic, izračunano samo iz genov modulov, je scFEA normaliziral s povprečjem znotraj kosa. scFEA vhodno matriko logaritmira ($\log_2(x+1)$), kadar njena največja vrednost preseže 50. Ker metoda nastavi lastno fiksno seme, se zagoni z različnimi semeni razlikujejo le zaradi nedeterminističnih operacij na grafičnem procesorju.

**Umerjanje praga psevdoklonov (razdelek 3.7).** Začeli smo z vrednostjo $\tau = \delta = 10$, vektorje TCR, ki jih je model generiral iz naključnih latentnih vektorjev in pogojev celic izpuščenega bolnika, združili v psevdoklone znotraj istega tkiva in jih prešteli. Če jih je bilo premalo, smo prag pomnožili z 0,95, če preveč, pa z 1,05, in postopek ponavljali, dokler se število psevdoklonov od števila klonov ni razlikovalo za največ 2,5 %, oziroma največ 50-krat.

**Vložitve TCR (razdelek 3.3).** Avtokodirnik smo učili s povprečno kvadratno napako rekonstrukcije in majhno kaznijo za velikost vložitev; kot v izvirni kodi smo vložitve pomnožili z 10, kadar je bila manj kot polovica njihovih razsežnosti po absolutni vrednosti večja od 1.

**Trk sestavljenih ključev (razdelek 3.2).** Par (črtna koda, bolnik) ne loči tkiva in časa vzorčenja istega bolnika: 102 para v metapodatkih kažeta na kri in tumor hkrati, 141 pa na več časov vzorčenja. Obdržali smo prvo oznako, zato ima lahko napačno oznako tkiva ali časa največ okoli 0,3 % celic.

**Merila primerjave (razdelek 3.12).** AUC modela TRIM smo šteli za višjo od AUC izhodiščnega klasifikatorja, če je bila spodnja meja njenega 95-odstotnega intervala zaupanja nad AUC najboljšega izhodiščnega klasifikatorja iz istega zagona; ker smo klasifikatorja testirali le na celicah z zaporedji CDR3β, ki jih v učni množici ni bilo, smo AUC modela izračunali tudi na teh celicah. Napovedi izhodiščnih klasifikatorjev nismo shranili, zato parni test zanje ni bil mogoč. Za hipotezo H3 smo pred delom določili, da izboljšanje pomeni statistično značilno višjo AUC različice s fluksi, ki je istega predznaka pri vseh semenih in obeh bolnikih. Primerjave med zagoni z različnimi semeni so opisne, zato jih nismo popravili za večkratno testiranje.

**Napoved stanja RNA (razdelek 3.9).** Poleg napake $E$ (enačba 5) smo poročali kosinus kota med napovedanim in pravim premikom. Glavnemu kontrastu kri pred zdravljenjem → kri po zdravljenju smo dodali še prehode v tumor in znotraj tumorja. Na ravni klonov smo za vsak klon z vsaj eno celico pred zdravljenjem in vsaj dvema po njem izračunali enako mero in kosinus med napovedanimi ter pravimi odkloni klonov od skupnega premika bolnika; izhodišče je bila regresija k povprečju, pri kateri se klon premakne za povprečni premik učnih bolnikov in proti povprečju celic bolnika pred zdravljenjem.

**Nabori značilk v logistični regresiji (razdelek 3.10).** Primerjali smo vse gene, metabolne gene modela Human-GEM, naključne nabore genov enake velikosti, ocene RAS, podsisteme, flukse scFEA, vložitve TCR, vhod RNA modela TRIM (100 komponent PCA), stanja celic T iz metapodatkov avtorjev in mere kakovosti celice. Regresijo smo učili na celicah vseh bolnikov razen enega in jo ovrednotili na izpuščenem bolniku; skupno je bilo 9694 celic 18 bolnikov, med njimi 70 celic iz klonov, ki so se po zdravljenju namnožili.

**Značilnost ekspanzije posameznih klonov (razdelek 3.11).** V ničelnem modelu vzorčenja smo za vsak klon z enostranskim binomskim testom preverili, ali je število njegovih celic v krvi po zdravljenju večje, kot bi ga pričakovali glede na globino obeh vzorcev; vrednosti $p$ nismo popravili za večkratno testiranje.

**Ponovljivost premika klonov (razdelek 3.11).** Celice vsakega klona z vsaj dvema celicama v obeh vzorcih krvi smo naključno razdelili na dve polovici in premik klona brez skupnega premika bolnika med polovicama primerjali s kosinusom. Enako smo izračunali za stanje klona pred zdravljenjem, ki je služilo kot pozitivna kontrola.
