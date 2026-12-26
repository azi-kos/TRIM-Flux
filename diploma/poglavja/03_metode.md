<!-- Materiali in metode (Navodila 2026 + Biokemija v1.2): dovolj natančno za ponovitev, logični vrstni red,
     vsaka metoda iz literature z virom, verzije programske opreme in strojna oprema.
     Številke so iz kode (notebooks*/, diploma/skripte/), zapisov zagonov (results/logs/) in lab_diary.md.
     Zgradba: podatki (3.1–3.2), modalitete (3.3–3.5), model (3.6), napoved (3.7), vrednotenje (3.8),
     napoved stanja RNA (3.9), preizkus značilk (3.10), kontroli (3.11), statistika (3.12), oprema (3.13).
     Tabela celic po bolnikih in hiperparametri so v Prilogi (P1, P2). -->

# Materiali in metode

Potek dela od surovih podatkov do vrednotenja prikazuje slika 5. Vso analizo smo izvedli v jeziku Python, učenje modelov v okolju Google Colab; koda je v repozitoriju TRIM-Flux (razdelek 3.13).

![Slika 5: Potek dela od surovih podatkov do vrednotenja napovedi. Iz istih celic smo pripravili štiri predstavitve (transkriptom, TCR, metabolne flukse in podsisteme Human-GEM), ki smo jih v različnih kombinacijah dali v model TRIM. Številke v oklepajih so razdelki tega poglavja.](slike/potek_dela.png){width=70%}

## Podatki

Uporabili smo javno dostopne podatke raziskave Luome in sodelavcev [@luoma2022] iz zbirke Gene Expression Omnibus (GEO) z oznako GSE200996 [@barrett2013], v kateri so bolniki s HNSCC pred operacijo prejeli neoadjuvantno imunoterapijo. Prenesli smo matrike štetij prepisov (datoteke `.h5`), anotacije kontigov TCR (datoteke `filtered_contig_annotations`) in metapodatke celic T CD4+ in CD8+ iz krvi in tumorja, ki za vsako celico navajajo bolnika, tkivo, podtip in oznako vzorca.

Vzorce z oznakama B1 (kri) in Pre-Tx (tumor) smo obravnavali kot vzorce pred zdravljenjem, vzorce z oznakama B2 (kri) in Post-Tx (tumor) pa kot vzorce po zdravljenju; vzorcev z oznako B3 nismo uporabili, ker zanje zbirka ne vsebuje matrik štetij. Kombinacijo tkiva (kri ali tumor) in časa vzorčenja (pred zdravljenjem ali po njem) imenujemo kvadrant. Bolnike smo oštevilčili od 0 do 27 po abecednem vrstnem redu njihovih oznak v zbirki GEO in jih v nadaljevanju navajamo s temi indeksi; oznake GEO in število celic po kvadrantih so v tabeli P1 v Prilogi.

## Predobdelava podatkov ter določitev klonov in ekspanzije

Podatke smo predobdelali s paketom scanpy [@wolf2018] po splošnih priporočilih za analizo podatkov scRNA-seq [@luecken2019]. Ker surove matrike štetij poleg celic vsebujejo tudi prazne mikrokapljice in poškodovane celice, smo kontrolo kakovosti izvedli za vsako datoteko posebej: obdržali smo celice z vsaj 200 izraženimi geni, ki so bile v metapodatkih avtorjev [@luoma2022], in odstranili celice z 20 % ali več štetij mitohondrijskih genov (imena z začetkom MT-) [@luecken2019]. Ker so avtorji vzorce več bolnikov sekvencirali skupaj, smo celico vedno označili s parom (črtna koda, bolnik). Iz anotacij kontigov TCR smo obdržali produktivne in visoko zanesljive verige β (TRB) z določenim zaporedjem CDR3, pri celicah z več kontigi pa prvega; celice brez zaporedja CDR3β smo izločili. Po vseh korakih je ostalo 69 930 celic s 36 601 genom (razdelek 4.1).

Ker par (črtna koda, bolnik) ne loči tkiva in časa vzorčenja istega bolnika, ima lahko napačno oznako tkiva ali časa največ okoli 0,3 % celic (razdelek 8.1).

Štetja smo normalizirali enako kot avtorji modela TRIM [@he2026trim]. Za vsako celico $i$ smo štetja $x_{ig}$ logaritmirali in jih preslikali na interval od 0 do 1:

$$\tilde{x}_{ig} = \frac{\ln(x_{ig} + \varepsilon) - \ln \varepsilon}{\ln\left(\max_{g} x_{ig} + \varepsilon\right) - \ln \varepsilon}, \qquad \varepsilon = 10^{-6} \qquad (2)$$

Gen brez štetij ima po enačbi 2 vrednost 0, najbolj izražen gen v celici pa vrednost 1. Ker je $\lvert\ln \varepsilon\rvert$ velik v primerjavi z logaritmi štetij, so vrednosti vseh izraženih genov blizu 1, zato normalizirana matrika v veliki meri zapiše le, ali je gen v celici izražen. Matriko smo z analizo glavnih komponent (angl. *principal component analysis*, PCA) iz paketa scikit-learn [@pedregosa2011] skrčili na 100 komponent, kot v izvirnem modelu [@he2026trim]; PCA smo izračunali na vseh celicah, ker ne uporablja oznak ekspanzije. Surova štetja smo shranili posebej, ker jih potrebujeta scFEA (razdelek 3.4) in izračun značilk Human-GEM (razdelek 3.5).

Klon smo definirali kot skupino celic z enakim zaporedjem CDR3β. Za vsak klon smo v vsakem kvadrantu prešteli celice; to število imenujemo številčnost klona (angl. *clone size*). Enako kot v izvirni kodi modela TRIM številčnosti klona nismo ločevali po bolnikih, zato celice redkih klonov z enakim zaporedjem CDR3β pri več bolnikih štejemo skupaj [@he2026trim]. Klon je ekspandiran, če ima v krvi po zdravljenju več celic kot v krvi pred zdravljenjem; vsaka celica dobi oznako svojega klona. Oznako smo prevzeli iz izvirne kode, ki primerja surova števila celic. V članku avtorji ekspanzijo opišejo s števili, normaliziranimi s številom vseh celic ob vsakem času [@he2026trim], zato smo v naknadni analizi preizkusili tudi oznako iz deležev (razdelek 4.9).

## Vložitev zaporedij TCR

Zaporedja CDR3β smo v vektorje pretvorili (vložili) s konvolucijskim avtokodirnikom iz izvirne kode modela TRIM [@he2026trim]. Zaporedja smo podaljšali na dolžino najdaljšega in vsako aminokislino zapisali s petimi Atchleyjevimi faktorji, ki povzemajo njene fizikalno-kemijske lastnosti [@atchley2005]. Kodirnik s tremi enodimenzionalnimi konvolucijskimi plastmi in polno povezano plastjo zaporedje preslika v vektor s 100 razsežnostmi, dekodirnik z obratno zgradbo pa iz vektorja rekonstruira Atchleyjeve faktorje. Avtokodirnik smo učili na enoličnih zaporedjih CDR3β, tako da je vsak klon prispeval en primer (tabela P2 v Prilogi). Vsaka celica je dobila vložitev svojega klona, zato je vhod TCR enak za vse celice istega klona.

## Ocenjevanje metabolnih fluksov s scFEA

Flukse smo ocenili z metodo scFEA (razdelek 1.7) [@alghamdi2021] in njenim modelom metabolizma s 168 moduli, povezanimi prek 70 presnovkov. Grafovska nevronska mreža se uči brez oznak, z minimizacijo neravnovesja presnovkov med moduli, kazni za negativne flukse in odstopanja fluksov od izražanja genov modulov [@alghamdi2021]. Na vhod smo dali surova štetja 658 od 663 genov modulov, ki so bili v naših podatkih; imputacije manjkajočih vrednosti nismo uporabili, ostale nastavitve pa so bile privzete (tabela P2).

Vseh celic ni bilo mogoče obdelati naenkrat, zato smo jih razdelili na 14 kosov po največ 5000 celic, vsak kos pa je dobil svojo naučeno mrežo (razdelek 8.1). Izračun smo izvedli trikrat (semena 0, 1 in 2) in vsak zagon uporabili pri učenju modela TRIM z istim semenom. Rezultat je za vsako celico vektor 168 fluksov. Ker jih scFEA oceni samo iz izražanja genov, brez meritev hitrosti reakcij, so relativni in odvisni od modela; ne razlagamo jih kot absolutne hitrosti reakcij. Njihove vrednosti so bile majhne (povprečje okoli 0,006), zato je bila v razvojnih zagonih napaka njihove rekonstrukcije v funkciji izgube modela TRIM (razdelek 3.6) zanemarljiva in model je flukse prezrl. Vsak modul $m$ smo zato standardizirali na vseh celicah:

$$\tilde{f}_{im} = \frac{f_{im} - \bar{f}_m}{s_m + 10^{-8}} \qquad (3)$$

kjer sta $\bar{f}_m$ in $s_m$ povprečje in standardni odklon fluksa modula $m$ prek vseh celic. Standardizirane flukse (enačba 3) smo v model dali neposredno, brez PCA.

## Metabolne značilke iz modela Human-GEM

Ker scFEA metabolno mrežo poenostavi v module, smo metabolno stanje celice opisali še neposredno iz genomskega metabolnega modela Human-GEM 2.1.1 [@robinson2020], iz katerega smo vzeli metabolne reakcije s pravilom GPR in njihove podsisteme (razdelek 1.7). Za vsako pravilo smo iz normaliziranega izražanja (enačba 2) izračunali oceno aktivnosti reakcije (angl. *reaction activity score*, RAS): izoencime, povezane z operatorjem ALI, smo sešteli, podenote kompleksa, povezane z operatorjem IN, pa povprečili, podobno kot pri metodi METAFlux [@huang2023]. Ker Human-GEM vsebuje reakcije vseh človeških celic, smo obdržali pravila, ki so bila neničelna v vsaj 1 % celic in izpolnjiva z geni, zaznanimi v vsaj 1 % celic T CD4+ ali CD8+. Ocene RAS smo za vsako pravilo standardizirali prek vseh celic in za vsak podsistem povprečili standardizirane ocene njegovih pravil, tako da celico opiše 106 podsistemov, kar je primerljivo s 168 moduli scFEA. Značilke smo uporabili kot tretjo modaliteto (razdelek 3.6) in kot vhod v preizkusu z logistično regresijo (razdelek 3.10).

## Model TRIM in njegove različice

Model TRIM [@he2026trim] se nauči opisati vsako celico z latentnim vektorjem (stisnjenim opisom celice), iz katerega lahko nato generira celice v drugih pogojih, na primer po zdravljenju. Iz izvirne kode smo ga prenesli v zvezke Jupyter za okolje Google Colab; zgradbo, funkcijo izgube in hiperparametre smo ohranili (tabela P2 v Prilogi), razlike od izvirnika pa opisujemo v razdelkih 3.7 in 3.8.

Za vsako modaliteto ima model svoj kodirnik in dekodirnik; oba sta polno povezani nevronski mreži s tremi skritimi plastmi (2048, 1024 in 512 nevronov), normalizacijo paketa in aktivacijo LeakyReLU. Kodirnik na vhodu dobi podatke modalitete in tri vektorje pogojev (tkivo, čas vzorčenja in bolnik, vsak s 128 razsežnostmi), na izhodu pa parametra latentne porazdelitve s 1024 razsežnostmi. Izhode kodirnikov vseh modalitet model povpreči v skupno latentno porazdelitev, iz nje vzorči latentni vektor $z$ in ga skupaj z vektorji pogojev preda dekodirnikom. Vektorje pogojev se nauči sproti: pomožna mreža stalnega vzorca 5120 učnih celic preslika v vektorje, ki jih model povpreči po celicah istega tkiva, časa vzorčenja oziroma bolnika [@he2026trim].

Funkcija izgube je povprečje petih uteženih členov (uteži so v tabeli P2): Kullback-Leiblerjeve divergence latentne porazdelitve od standardne normalne, povprečne kvadratne napake rekonstrukcije 100 komponent PCA, povprečnega kvadrata vektorjev pogojev in dveh kontrastnih členov za TCR. Prvi približa rekonstruirane vektorje TCR celic istega klona, drugi pa razmakne pare celic iz različnih klonov, katerih razdalja je manjša od roba $\delta$ [@he2026trim]. Model se torej ne uči rekonstruirati vložitve TCR, temveč razdalje med kloni.

Primerjali smo pet različic modela, ki se razlikujejo samo po vhodnih modalitetah (tabela 1); različica RNA + TCR je izvirni model [@he2026trim]. Pri različici s fluksi namesto transkriptoma smo kodirnik in dekodirnik RNA zamenjali z enako zgrajenima za 168 standardiziranih fluksov, pri ablaciji pa pustili samo vejo TCR; v obeh primerih smo ustrezno zamenjali tudi člen rekonstrukcije v funkciji izgube. Različici s tremi modalitetami imata tri kodirnike in tri dekodirnike, njihove izhode model povpreči v skupno latentno porazdelitev, funkcija izgube pa ima dodaten člen za rekonstrukcijo tretje modalitete. Vse ostale nastavitve so enake (tabela P2).

Model smo učili 20 000 korakov s paketi po 4096 celic in optimizatorjem Adam [@kingma2014adam] v knjižnici PyTorch [@paszke2019]; shranili smo ga po 10 000 in 20 000 korakih ter za napovedi uporabili končnega.

Table: Tabela 1: Različice modela TRIM. Vse imajo vejo TCR in enake hiperparametre, razlikujejo se po preostalih vhodih.

| Različica | Vhodne modalitete | Namen |
|---|---|---|
| RNA + TCR | RNA (100 komponent PCA), TCR (100) | ponovitev izvirnega modela |
| fluksi + TCR | fluksi scFEA (168), TCR (100) | fluksi namesto transkriptoma (H2) |
| RNA + fluksi + TCR | RNA (100), fluksi (168), TCR (100) | fluksi poleg transkriptoma (H3) |
| RNA + Human-GEM + TCR | RNA (100), podsistemi (106), TCR (100) | druga metabolna predstavitev |
| samo TCR | TCR (100) | ablacija: koliko napovedi da sam klon |

## Napoved ekspanzije s psevdokloni

Model napove ekspanzijo tako, da za celice bolnika iz krvi pred zdravljenjem generira njihove »različice« po zdravljenju in primerja številčnost klonov, ki jih tvorijo generirani receptorji pred zdravljenjem in po njem; napoved smo izračunali po postopku iz izvirne kode [@he2026trim]. Za vsako celico $i$ izpuščenega bolnika iz krvi pred zdravljenjem smo s kodirniki izračunali parametra njene latentne porazdelitve in iz nje $K$-krat vzorčili latentni vektor, kjer je $K$ celi del količnika $10\,000/n$ ($n$ je število celic, najmanj 1). Vsak vzorec smo dekodirali v vseh štirih kvadrantih, tako da smo zamenjali vektorja tkiva in časa, vektor bolnika pa ohranili. Generirane vektorje TCR vsakega kvadranta smo združili v psevdoklone (angl. *pseudoclones*): naključno izbrana še nerazvrščena celica in vse nerazvrščene celice, ki so ji bližje od $\tau/2$ v razdalji L1, tvorijo nov psevdoklon, dokler niso razvrščene vse celice. Za vsako celico smo nato v vsakem kvadrantu določili številčnost njenega psevdoklona in jo povprečili po vzorcih, iz povprečnih številčnosti $\bar{p}_i$ v krvi pred zdravljenjem in po njem pa izračunali oceno ekspanzije:

$$y_i = \begin{cases} \bar{p}_i^{\,\mathrm{po}} / \bar{p}_i^{\,\mathrm{pred}}, & \bar{p}_i^{\,\mathrm{pred}} \geq 2 \\ 0, & \text{sicer} \end{cases} \qquad (4)$$

Ocena 0 pomeni, da model celico pred zdravljenjem uvrsti v psevdoklon z manj kot dvema celicama, kar kaže na neekspandiran klon.

Prag $\tau$ smo umerili tako, da je bilo število psevdoklonov med celicami izpuščenega bolnika iz krvi pred zdravljenjem čim bližje številu resničnih klonov med njimi (razdelek 8.1). Izvirna koda prag umeri na učnih celicah vseh bolnikov hkrati [@he2026trim], za kar bi matrika razdalj pri naših podatkih zasedla več kot 100 GB pomnilnika, zato smo ga umerili samo na celicah izpuščenega bolnika. Umerjanje uporablja le število klonov v krvi pred zdravljenjem, ne pa podatkov o ekspanziji.

Napoved je naključna, ker model latentne vektorje vzorči, psevdoklone pa gradi v naključnem vrstnem redu, zato ima AUC enega vrednotenja poleg negotovosti zaradi vzorca celic še lastni raztros (standardni odklon od 0,01 do 0,08). Vsak zagon smo zato ovrednotili desetkrat z različnimi naključnimi števili, enakimi pri vseh različicah, in ocene združili (razdelek 3.12).

## Shema vrednotenja in izhodišča

**Shema »izpusti enega bolnika«.** Učna množica je obsegala vse celice ostalih 27 bolnikov in celice izpuščenega bolnika iz krvi pred zdravljenjem, ki jih model potrebuje za vektor bolnika in so izhodišče napovedi, oznak ekspanzije pa ne vsebujejo; celic izpuščenega bolnika iz krvi po zdravljenju in iz tumorja model med učenjem ni videl (pri bolniku 23 je imela učna množica 66 829 celic, izpuščenih pa je bilo 3101 celic). Napoved smo vrednotili na vseh celicah izpuščenega bolnika iz krvi pred zdravljenjem.

**Izbira izpuščenih bolnikov.** AUC je zanesljiva le, če ima izpuščeni bolnik dovolj pozitivnih primerov, zato smo zahtevali vsaj 20 celic v krvi pred zdravljenjem, katerih klon se po zdravljenju namnoži. Zaradi računske zahtevnosti smo poskuse izvedli za dva taka bolnika: bolnika 24, ki je imel celice v vseh štirih kvadrantih, in bolnika 23, ki je imel največ celic iz ekspandiranih klonov v krvi pred zdravljenjem.

**Izhodiščni klasifikatorji.** Kot v izvirnem delu [@he2026trim] smo napoved modela primerjali z metodo $k$ najbližjih sosedov (angl. *k-nearest neighbours*, kNN; $k = 20$) in večplastnim perceptronom (NN) iz paketa scikit-learn [@pedregosa2011]. Učili smo ju na celicah iz krvi vseh ostalih bolnikov z oznako, ali je klon celice ekspandiran, testirali pa na celicah izpuščenega bolnika iz krvi pred zdravljenjem, katerih zaporedje CDR3β se v učni množici ne pojavi. Vhodi so bili RNA, TCR ali oboje skupaj, pri različici s fluksi pa fluksi namesto RNA.

**Izhodišče iz številčnosti klona.** Ker oznaka ekspanzije primerja število celic klona v krvi po zdravljenju in pred njim, smo kot izhodišče dodali oceno, ki je za vsako celico kar številčnost njenega klona v krvi pred zdravljenjem, prešteta prek vseh bolnikov kot pri oznaki; za primerjavo smo izračunali tudi oceni iz števila celic klona samo pri izpuščenem bolniku in iz števila celic klona v tumorju pred zdravljenjem. Da bi preverili, ali model razlikuje med kloni enake številčnosti, smo celice razvrstili po številčnosti klona in celice z enako številčnostjo razvrstili še po oceni modela.

**Ravni vrednotenja.** AUC smo izračunali na treh ravneh: na vseh celicah iz krvi pred zdravljenjem, samo na celicah iz klonov z eno celico v krvi pred zdravljenjem (teh številčnost klona ne loči) in na ravni klonov, kjer je vsak klon štel enkrat, s povprečno oceno svojih celic.

**Semena in ponovitve.** Vsako kombinacijo bolnika in različice smo učili s tremi semeni (0, 1 in 2); seme določi začetne uteži, vrstni red celic v paketih in vzorčenje latentnih vektorjev, nekatere operacije na grafičnem procesorju pa niso deterministične. Izvedli smo 29 zagonov: 17 od 18 načrtovanih za prve tri različice (pri bolniku 24 manjka zagon različice RNA + TCR s semenom 2), 6 za različico z Human-GEM in 6 za ablacijo samo TCR; zagon različice fluksi + TCR pri bolniku 23 s semenom 0 smo ponovili in drugega uporabili za oceno ponovljivosti pri istem semenu.

## Napoved stanja RNA po zdravljenju

TRIM poleg ekspanzije napoveduje tudi stanje celic po zdravljenju, zato smo različice primerjali še po tej napovedi. Celice izpuščenega bolnika iz krvi pred zdravljenjem smo zakodirali, iz latentne porazdelitve vzorčili in vzorce dekodirali s pogoji drugega kvadranta. Napovedani premik $\hat{\Delta}$ je povprečje razlik med napovedano in vhodno celico v prostoru 100 komponent PCA, pravi premik $\Delta$ pa razlika povprečij pravih celic obeh kvadrantov. Napako smo merili z relativno normo razlike:

$$E = \frac{\lVert \hat{\Delta} - \Delta \rVert}{\lVert \Delta \rVert} \qquad (5)$$

Vrednost $E = 0$ pomeni popolno napoved, $E = 1$ pa je enako dobra kot napoved »brez spremembe«, ki je bila skupaj s povprečnim premikom učnih bolnikov tudi naše izhodišče. Glavni kontrast je bil kri pred zdravljenjem → kri po zdravljenju, enako mero pa smo izračunali tudi na ravni posameznih klonov, kjer je bilo izhodišče regresija k povprečju (razdelek 8.1). Izboljšanje je pomenilo nižji $E$ pri vseh semenih obeh bolnikov in 95-odstotni interval razlike povprečij pod 0.

## Preizkus značilk z logistično regresijo

Da bi preverili, ali metabolne značilke sploh nosijo informacijo o ekspanziji, smo jih primerjali brez učenja modela TRIM. Pri 24 bolnikih z obema vzorcema krvi smo vzeli celice iz krvi pred zdravljenjem in se omejili na celice iz klonov z eno celico, pri katerih številčnost klona ne pomaga. Za vsak nabor značilk, od vseh genov in metabolnih genov modela Human-GEM do ocen RAS, podsistemov, fluksov scFEA in vložitev TCR, smo naučili logistično regresijo s shemo »izpusti enega bolnika« in izračunali AUC; primerjali smo le celice istega bolnika, negotovost pa ocenili z ponovnim vzorčenjem po bolnikih. Celoten seznam naborov je v razdelku 8.2.

## Kontroli vzorčenja in obrnjenega časa

Ker je oznaka ekspanzije odvisna od tega, koliko celic smo ob vsakem času zajeli, smo naredili dve kontroli, ki ne potrebujeta modela.

**Ničelni model vzorčenja.** Za vsak klon smo ohranili skupno število celic v obeh vzorcih krvi, celice pa med vzorca razdelili naključno, samo glede na globino vzorčenja (binomska porazdelitev); tak klon se v resnici ne spremeni. Postopek smo pri vsakem bolniku ponovili 1000-krat in prešteli, koliko klonov bi bilo po naši oznaki »ekspandiranih« in kolikšno AUC bi dosegla številčnost klona.

**Obrnjen čas.** Z logistično regresijo na vhodu RNA modela TRIM in shemo »izpusti enega bolnika« smo napovedovali dvoje: ali ima klon celice z eno celico v krvi pred zdravljenjem po zdravljenju vsaj dve celici (ekspanzija) in ali je imel klon celice z eno celico v krvi po zdravljenju pred njim vsaj dve celici (obrnjen čas). Če je signal RNA posledica odziva na zdravljenje, mora biti napoved naprej boljša od napovedi nazaj.

Preverili smo tudi, ali je premik posameznega klona med vzorcema sploh ponovljiv, in sicer s primerjavo premikov dveh naključnih polovic celic istega klona (razdelek 8.1).

## Statistična analiza

Glavno merilo uspešnosti je bila AUC (razdelek 1.5) [@hanley1982], izračunana iz resnične oznake in ocene $y_i$. Za vsak zagon smo poročali povprečje AUC desetih vrednotenj, zagone istega bolnika in različice pa združili v ansambel tako, da smo za vsako celico povprečili range njenih ocen. Za opis napovedi pri enem pragu smo uporabili prag z največjim Youdenovim indeksom [@youden1950], izbran na istih celicah, zato so te vrednosti optimistične.

Interval zaupanja za AUC smo izračunali na dva načina. DeLongova metoda [@delong1988] predpostavi neodvisne celice, celice istega klona pa imajo isto oznako in podobne ocene, zato smo na ravni celic interval izračunali s ponovnim vzorčenjem s ponavljanjem (angl. *bootstrap*) po klonih [@field2007]: 2000-krat smo izbrali toliko klonov, kot jih je imel bolnik, vzeli vse njihove celice in iz porazdelitve AUC odčitali 2,5. in 97,5. percentil. Pred delom smo predvideli DeLongov interval; ker ga odvisnost celic istega klona močno zoži, smo za sklepe uporabili interval bootstrap po klonih. Na ravni klonov so celice neodvisne, zato smo tam uporabili DeLongov interval in parni DeLongov test.

Različice in izhodišča smo primerjali na istih celicah z razliko v AUC, njenim 95-odstotnim intervalom in vrednostjo $p$ parnega bootstrapa po klonih; merila za primerjavo z izhodiščnimi klasifikatorji in za potrditev hipoteze H3 so v razdelku 8.1. Podobnost razvrstitve celic med zagoni in povezavo med deležem ekspandiranih celic ter globino vzorčenja smo ocenili s Spearmanovim koeficientom korelacije [@spearman1904], negotovost logistične regresije in ničelnega modela pa z bootstrapom po bolnikih (2000 oziroma 1000 ponovitev).

## Programska in strojna oprema

Analizo smo izvedli v programskem jeziku Python s knjižnicami scanpy [@wolf2018], PyTorch [@paszke2019], scikit-learn [@pedregosa2011], NumPy, pandas in SciPy ter z izvorno kodo scFEA [@alghamdi2021]. Modele smo učili v okolju Google Colab z grafičnima procesorjema NVIDIA A100 in T4 (en zagon 2 do 3,5 ure), ocene brez učenja pa na procesorju. Koda, zapisi zagonov in dnevnik dela so v repozitoriju <https://github.com/azi-kos/TRIM-Flux> (veja `flux-extension`).
