<!--
PRVI ODSEK po Vzorcu 2026: naslovnico, notranjo naslovnico in Izjavo o avtorstvu naredi zgradi.sh samodejno
iz metadata.yaml (predloga/razdelki.py). Zahvala (neobvezna) bi prišla tukaj, pred povzetek.
Vsak naslov s slogom »Naslov povzetka« ali »Naslov brez stevilke« začne novo liho stran in NI v kazalu.
Povzetek: ½ do 1 stran (področje, namen, metodološki pristop, ključni rezultati, kratek zaključek), brez slik in citatov,
razumljiv samostojno, 3–5 ključnih besed. Abstract: največ 1 stran, s prevedenim naslovom, 3–5 keywords.
Napišemo ga ZADNJEGA.
-->

::: {custom-style="Naslov povzetka"}
Napovedovanje klonske ekspanzije limfocitov T z združevanjem transkriptoma, receptorjev T in metabolnih fluksov
:::

**Povzetek**

Imunoterapija z zaviralci imunskih kontrolnih točk je učinkovita le pri delu bolnikov z rakom. Odziv nanjo spremlja klonska ekspanzija limfocitov T, zato bi napoved, kateri kloni se bodo po zdravljenju namnožili, pomagala razumeti odziv. Model TRIM, pogojni variacijski avtokodirnik, ekspanzijo napove iz transkriptoma in receptorja celic T (TCR) posameznih celic pred zdravljenjem. Namen dela je bil ugotoviti, ali metabolno stanje celic, ocenjeno iz podatkov sekvenciranja RNA posameznih celic, napovedi doda novo informacijo. Model TRIM smo ponovili na javnih podatkih 28 bolnikov s ploščatoceličnim karcinomom glave in vratu, zdravljenih z neoadjuvantno imunoterapijo (69 930 celic T po kontroli kakovosti), z lastno predobdelavo. Razširili smo ga z metabolnimi fluksi skozi 168 metabolnih modulov, ocenjenimi z metodo scFEA, in z značilkami, izpeljanimi iz genomskega metabolnega modela Human-GEM. Pet različic modela smo ovrednotili s shemo »izpusti enega bolnika« pri dveh bolnikih, vsako s tremi ponovitvami učenja. Različica RNA + TCR je ekspanzijo v krvi napovedala s ploščino pod krivuljo ROC (AUC) od 0,76 do 0,90, kar je več kot izhodiščni klasifikatorji. Številčnost klona pred zdravljenjem, ki jo model lahko razbere iz TCR, pa je dosegla AUC 0,96 in 0,95, torej več kot vsak posamezen zagon modela. Ablacija, ki dobi samo TCR, je pokazala, da model to številčnost res uporablja: med kloni z eno celico je padla na naključno ugibanje, medtem ko so različice s transkriptomom tam dosegle AUC od 0,86 do 0,94. Fluksi niso pomagali ne namesto transkriptoma ne poleg njega, enako velja za značilke modela Human-GEM in za napoved stanja RNA po zdravljenju. Logistična regresija je pokazala, da metabolni geni ekspanzije ne napovedo bolje od naključno izbranih genov. Dve kontroli pojasnita, zakaj: v ničelnem modelu, v katerem se noben klon ne spremeni, bi bilo ekspandiranih celo nekoliko več klonov, kot smo jih opazili, signal transkriptoma pa enako dobro napove preteklost kot prihodnost. Sklepamo, da pri uporabljeni oznaki AUC na celicah v veliki meri odraža številčnost klona in globino vzorčenja, metabolne značilke, izpeljane iz transkriptoma, pa napovedi ne izboljšajo.

**Ključne besede:** limfociti T, klonska ekspanzija, sekvenciranje posameznih celic, metabolni fluks, variacijski avtokodirnik

::: {custom-style="Naslov povzetka"}
Predicting T-cell clonal expansion by integrating transcriptome, T-cell receptors and metabolic fluxes
:::

**Abstract**

Immune checkpoint inhibitor therapy is effective in only a subset of cancer patients. Response is accompanied by clonal expansion of T cells, so predicting which clones will expand after treatment could help to understand the response. The TRIM model, a conditional variational autoencoder, predicts expansion from the transcriptome and the T-cell receptor (TCR) of single cells before treatment. The aim of this work was to determine whether the metabolic state of cells, estimated from single-cell RNA sequencing data, adds new information to the prediction. We reproduced the TRIM model on public data from 28 patients with head and neck squamous cell carcinoma treated with neoadjuvant immunotherapy (69,930 T cells after quality control), using our own preprocessing. We extended it with metabolic fluxes through 168 metabolic modules estimated with scFEA, and with features derived from the genome-scale metabolic model Human-GEM. Five model variants were evaluated with a leave-one-patient-out scheme in two patients, each trained with three random seeds. The RNA + TCR variant predicted clonal expansion in blood with an area under the ROC curve (AUC) of 0.76 to 0.90, which is higher than the baseline classifiers. However, clone size before treatment, which the model can infer from the TCR, reached an AUC of 0.96 and 0.95, higher than every individual model run. An ablation that receives only the TCR confirmed that the model does rely on clone size: among clones with a single cell it dropped to random guessing, whereas the variants that include the transcriptome reached AUCs of 0.86 to 0.94 there. Fluxes helped neither instead of nor alongside the transcriptome, and the same held for the Human-GEM features and for the prediction of the post-treatment RNA state. Logistic regression showed that metabolic genes do not predict expansion better than randomly chosen genes. Two controls explain why: under a null model in which no clone changes, slightly more clones would be labelled expanded than we observed, and the transcriptome signal predicts the past as well as the future. We conclude that, with the label used, cell-level AUC largely reflects clone size and sampling depth, and that metabolic features derived from the transcriptome do not improve the prediction.

**Keywords:** T cells, clonal expansion, single-cell sequencing, metabolic flux, variational autoencoder

::: {custom-style="Naslov brez stevilke"}
Kazalo
:::

```{=openxml}
<w:p><w:r><w:fldChar w:fldCharType="begin" w:dirty="true"/></w:r><w:r><w:instrText xml:space="preserve"> TOC \o "1-3" \h \z \u </w:instrText></w:r><w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>Kazalo se izpolni, ko Word posodobi polja (desni klik → Posodobi polje).</w:t></w:r><w:r><w:fldChar w:fldCharType="end"/></w:r></w:p>
```

::: {custom-style="Naslov brez stevilke"}
Seznam uporabljenih kratic in simbolov
:::

<!-- abecedno, razlaga slovensko (angleško le, če je sicer nejasno); vse kratice iz besedila.
     NE: SI enote, kemijske formule, uveljavljene kratice (DNA, RNA, PCR ...), kratice, uporabljene samo enkrat. -->

| Kratica | Pomen |
|---|---|
| AUC | ploščina pod krivuljo ROC (angl. *area under the curve*) |
| CDR3 | tretja regija, ki določa komplementarnost (angl. *complementarity-determining region 3*) |
| GEM | genomski metabolni model (angl. *genome-scale metabolic model*) |
| GEO | zbirka podatkov o izražanju genov (angl. *Gene Expression Omnibus*) |
| GPR | gen–protein–reakcija (angl. *gene–protein–reaction*) |
| HPV | humani papilomavirus (angl. *human papillomavirus*) |
| HNSCC | ploščatocelični karcinom glave in vratu (angl. *head and neck squamous cell carcinoma*) |
| kNN | metoda $k$ najbližjih sosedov (angl. *k-nearest neighbours*) |
| NN | nevronska mreža, tu večplastni perceptron (angl. *neural network*) |
| PCA | analiza glavnih komponent (angl. *principal component analysis*) |
| PD-1 | receptor programirane celične smrti 1 (angl. *programmed cell death protein 1*) |
| RAS | ocena aktivnosti reakcije (angl. *reaction activity score*) |
| ROC | krivulja delovanja sprejemnika (angl. *receiver operating characteristic*) |
| scFEA | analiza fluksov v posameznih celicah (angl. *single-cell flux estimation analysis*) |
| scRNA-seq | sekvenciranje RNA posameznih celic (angl. *single-cell RNA sequencing*) |
| scTCR-seq | sekvenciranje receptorjev celic T posameznih celic (angl. *single-cell T-cell receptor sequencing*) |
| TCR | receptor celic T (angl. *T-cell receptor*) |
| TRB | veriga β receptorja celic T (angl. *T-cell receptor beta chain*) |
| TRIM | model za združevanje TCR in RNA (angl. *TCR-RNA Integrating Model*) |
| UMI | edinstveni molekulski identifikator (angl. *unique molecular identifier*) |
| VAE | variacijski avtokodirnik (angl. *variational autoencoder*) |

| Simbol | Pomen |
|---|---|
| $\delta$ | najmanjša želena razdalja med vektorji TCR celic različnih klonov |
| $\Delta$ | premik povprečnega stanja RNA med kvadrantoma (enačba 5) |
| $E$ | relativna napaka napovedi premika stanja RNA (enačba 5) |
| $\varepsilon$ | majhna konstanta pri normalizaciji štetij (enačba 2) |
| $f_{im}$ | fluks skozi metabolni modul $m$ v celici $i$ (enačba 3) |
| $\bar{p}_i$ | povprečna številčnost psevdoklona celice $i$ (enačba 4) |
| $\rho$ | Spearmanov koeficient korelacije |
| $S$ | stehiometrična matrika (enačba 1) |
| $\tau$ | prag razdalje za združevanje vektorjev TCR v psevdoklone |
| $v$ | vektor metabolnih fluksov (enačba 1) |
| $x_{ig}$ | število prepisov gena $g$ v celici $i$ (enačba 2) |
| $y_i$ | ocena ekspanzije celice $i$ (enačba 4) |
| $z$ | latentni vektor |
