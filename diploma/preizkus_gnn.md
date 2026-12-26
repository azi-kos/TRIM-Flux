# Preizkus GNN na matriki S: ali RNA in Human-GEM skupaj prineseta dodatno informacijo (29. 11. 2026)

**Vprašanje.** Ali vsi geni skupaj s strukturo Human-GEM napovedo ekspanzijo klonov z eno celico bolje kot vsi geni sami? Struktura Human-GEM sta pravila GPR in stehiometrijska matrika S, ki jo prebere GNN.

**Izvedba.** Skripta `skripte/preizkus_gnn.py` (PR #4) uporablja isti izbor celic, oznako in oceno kot `preizkus_gem.md`: 18 bolnikov, 70 ekspandiranih od 9 694 celic, AUC znotraj bolnika, bootstrap po bolnikih. Tekla je v Colabu na GPU L4, ker A100 ni bil na voljo. Zagon je trajal 3,3 h z dvema semenoma na model, ker so bila tri semena na L4 prepočasna.
- **Graf:** 11 031 reakcij Human-GEM 2.1.1, povezanih prek skupnih metabolitov iz S, skupaj 113 744 povezav. Izpuščeni so valutni metaboliti in metaboliti v več kot 100 reakcijah.
- **Signal vozlišča:** ocena GPR (RAS) celice. Signal ima 6 810 reakcij.
- **Modeli:** GNN z dvema slojema GCN in branjem po 143 podsistemih, naučen za vsakega bolnika na ostalih. Za primerjavo še linearni SGC brez učenja in RAS brez grafa (»GPR«).
- **Združevanje z vsemi geni:** pozno (vsota ocen dveh modelov) in skupni model (GNN in vsi geni v isti glavi).
- **Kontroli:** premešan graf (RAS dodeljen napačnim reakcijam) in naključni geni podobnega izražanja v istih pravilih GPR.

## Rezultati (AUC, 95-% interval)

| Nabor | AUC | Kontrola: premešan graf | Kontrola: naključni geni |
|---|---|---|---|
| vsi geni | 0,890 [0,814; 0,936] | | |
| GPR (RAS brez grafa) | 0,759 [0,719; 0,800] | | 0,775 |
| SGC na S | 0,697 [0,589; 0,776] | 0,704 | 0,739 |
| GNN na S | 0,691 [0,612; 0,769] | 0,672 | 0,724 |
| vsi geni + GPR (pozno) | 0,895 [0,839; 0,933] | | 0,885 |
| vsi geni + SGC (pozno) | 0,850 [0,761; 0,912] | 0,878 | 0,876 |
| vsi geni + GNN (pozno) | 0,849 [0,789; 0,900] | 0,851 | 0,860 |
| skupni model: vsi geni | 0,882 [0,807; 0,934] | | |
| skupni model: vsi geni + GNN | 0,769 [0,701; 0,835] | 0,763 | 0,781 |
| vsi geni + programi celic T (pozno) | 0,909 [0,854; 0,943] | | |
| vsi geni + vhod RNA modela TRIM (pozno) | 0,904 [0,837; 0,944] | | |

**Prirastek nad vsemi geni:**
- GPR: +0,005 [−0,014; +0,037].
- GNN, pozno združevanje: −0,041 [−0,080; +0,006].
- GNN v skupnem modelu: −0,113 [−0,186; −0,031] (proti skupnemu modelu samo z geni).
- Kontrolna primerjava z vhodom RNA modela TRIM: +0,014 [+0,004; +0,031].

## Ugotovitve

1. **RNA in Human-GEM skupaj ne prineseta dodatne informacije.** Z GPR je prirastek nad vsemi geni praktično nič (+0,005), in tudi ta ni večji kot pri istih pravilih z naključnimi geni. GNN na S rezultat poslabša, pri poznem in pri skupnem združevanju.
2. **Matrika S ne doda ničesar.** GNN je enak obema kontrolama: premešan graf da 0,672, naključni geni 0,724, pravi graf pa 0,691. Linearni SGC je enak. Signal, ki ga GNN ujame, torej prihaja iz izražanja, ne iz povezav v S.
3. **GNN se prilagodi učnim podatkom.** Učna izguba skupnega modela pade z 1,36 na 0,47, AUC na izpuščenih bolnikih pa pade z 0,882 na 0,769. Pri 70 ekspandiranih celicah veja z okoli 10 000 vozlišči zapomni šum. Težava ni v učenju: isti postopek samo z geni da 0,882, kar je enako logistični regresiji (0,890).
4. **Postopek združevanja deluje.** Ko vsem genom dodamo vhod RNA modela TRIM, je prirastek majhen, a značilen (+0,014). Tako majhno izboljšavo bi preizkus torej zaznal. Pri GEM je ni.

**Posledica.** Skupaj s `preizkus_gem.md`: metabolne značilke iz Human-GEM (GPR, podsistemi, S prek GNN) pri klonih z eno celico ne nosijo signala onkraj transkriptoma in niso boljše od istih struktur z naključnimi geni. Veja GEM ali GNN v modelu TRIM zato ne obeta izboljšanja.
