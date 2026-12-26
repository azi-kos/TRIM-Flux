# Hitri preizkus vhoda Human-GEM (29. 11. 2026)

**Vprašanje.** Ali značilke, izpeljane iz Human-GEM 2.1.1 in izražanja, napovedo ekspanzijo klonov z eno celico bolje kot geni, in ali je smiselno trenirati TRIM s tretjo vejo GEM namesto scFEA.

**Izvedba.** Skripta `skripte/preizkus_gem.py` (PR #4) je tekla v Colabu na CPU 29. 11. 2026 (284 s). Izbranih je bilo 15 500 celic krvi pred zdravljenjem pri 24 bolnikih. Od tega je 12 609 celic iz klonov z eno celico. Ocenjenih je 9 694 celic pri 18 bolnikih, ki imajo oba razreda, od tega je 70 ekspandiranih. Uporabljena je logistična regresija z izpuščanjem po enega bolnika. AUC šteje samo pare istega bolnika, interval je bootstrap po bolnikih (2 000 ponovitev). Colab je imel pandas 2.2.3, ki `data_labels.pkl` ne prebere, zato je bil nameščen pandas 2.3.3. Dodatno analizo (samo celice CD8 in dodana vrednost nad CD4/CD8 in kakovostjo) naredi `skripte/preizkus_gem_dodatno.py`. Datoteke so v `rezultati/preizkus_gem/`.

## Rezultati (AUC, 95-% interval)

| Nabor | AUC | Samo CD8 |
|---|---|---|
| vsi geni (PCA 30) | 0,890 [0,814; 0,936] | 0,828 |
| 10 naključnih naborov genov, povprečje | 0,893 [0,837; 0,929] | – |
| metabolni geni Human-GEM | 0,868 [0,815; 0,904] | 0,825 |
| vhod RNA modela TRIM | 0,902 [0,845; 0,937] | 0,831 |
| GEM RAS, splošni | 0,815 [0,747; 0,868] | 0,743 |
| GEM RAS, celice T | 0,817 [0,766; 0,861] | 0,740 |
| ista pravila GPR z naključnimi geni, povprečje | 0,838 [0,781; 0,883] | – |
| GEM podsistemi, celice T | 0,705 [0,624; 0,769] | 0,648 |
| GEM podsistemi, celice T, glajeno | 0,860 [0,778; 0,914] | 0,800 |
| stanja celic T (CellTypist in UCell) | 0,869 [0,814; 0,914] | 0,783 |
| programi UCell (11 značilk) | 0,881 [0,824; 0,930] | 0,818 |
| fluksi scFEA | 0,627 [0,540; 0,708] | 0,665 |
| TCR | 0,522 [0,459; 0,596] | 0,470 |
| CD4/CD8 | 0,792 [0,730; 0,847] | – |
| kakovost celice (UMI, geni) | 0,753 [0,650; 0,825] | 0,801 |

Dodana vrednost nad CD4/CD8 in kakovostjo (osnova 0,795): vsi geni +0,092 [+0,024; +0,163], RAS celic T +0,039 [−0,020; +0,118], glajeni podsistemi celic T +0,071 [+0,003; +0,139], stanja +0,065 [−0,006; +0,152], fluksi scFEA +0,005 [−0,051; +0,079].

## Ugotovitve

1. **Metabolni geni niso boljši od naključnih.** Metabolni geni dajo 0,868, naključni nabori enake velikosti in izražanja pa 0,893 (razlika −0,025 [−0,042; −0,001]). Pri celicah CD8 sta metabolni in nemetabolni nabor enaka (0,825 in 0,820).
2. **Struktura Human-GEM ne doda ničesar.** RAS iz pravil GPR (0,815) je slabši od vseh genov (−0,073) in ni boljši od istih pravil, v katerih so geni zamenjani z naključnimi (0,838). Omejitev na reakcije celic T ne spremeni ničesar (+0,002). Podsistemi brez glajenja izgubijo veliko signala. Z glajenjem dosežejo 0,860, kar je še vedno pod vsemi geni.
3. **Signal je večinoma vrsta in velikost celice.** Samo CD4/CD8 da 0,792. Ekspandiranih je 2,6 % celic CD8 in 0,17 % celic CD4. Samo število UMI in genov da 0,753, pri celicah CD8 pa 0,801. Nad tema dvema dodajo vsi geni +0,09, vse značilke GEM pa manj.
4. **Stanja celic T so skoraj enakovredna vsem genom.** 11 programov UCell doseže 0,881. Stanje celice (aktivacija, citotoksičnost) torej pojasni večino signala RNA.
5. **Združevanje naborov tu škodi.** Na primer vsi geni + stanja dajo 0,844 namesto 0,890. Pri 70 ekspandiranih celicah in več stolpcih se logistična regresija prilagodi šumu, zato kombinacije v tem preizkusu ne kažejo dodane vrednosti.
6. **Fluksi scFEA so najšibkejši vhod (0,627)**, kar se ujema z rezultati modela TRIM.

**Posledica za diplomo.** Vhod GEM ne obeta izboljšanja modela TRIM, zato treniranje veje GEM na GPU ni upravičeno kot pot k boljšemu AUC. Rezultat se lahko zapiše kot ugotovitev: metabolne značilke, ne glede na to, ali so ocenjene s scFEA ali izpeljane iz Human-GEM, pri klonih z eno celico ne nosijo signala onkraj transkriptoma. Ocene podsistemov za vse celice so shranjene v projektnih datotekah (`diploma-rezultati/preizkus_gem/20261129-084705/vse_celice/`, 69 930 × 109 in 106) za primer, da bi vseeno želeli en zagon TRIM.
