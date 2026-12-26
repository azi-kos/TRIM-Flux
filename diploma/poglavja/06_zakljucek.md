<!-- Pregled, ocena hipotez (potrjena/zavrnjena), težave, nadaljnje delo. -->

# Zaključek

Hipotezo H1 smo potrdili: model TRIM z RNA in TCR je ekspanzijo klonov v krvi izpuščenega bolnika v štirih od petih zagonov napovedal bolje kot izhodiščni klasifikatorji, tudi na istih celicah. Hipoteze H2 nismo potrdili, saj je model s fluksi in TCR izhodiščne klasifikatorje presegel le v enem od šestih zagonov, med kloni z eno celico pa je bil na ravni naključnega ugibanja. Tudi hipoteze H3 nismo potrdili, ker dodajanje fluksov k RNA in TCR napovedi ni zanesljivo izboljšalo pri nobenem od bolnikov. Enak izid je dala tretja veja s podsistemi modela Human-GEM, ki smo jo dodali naknadno, in enak izid smo dobili tudi pri napovedi stanja RNA po zdravljenju.

Naknadne analize so pokazale, zakaj nobena metabolna predstavitev ni mogla pomagati. Pri oznaki ekspanzije iz surovih števil celic je že številčnost klona v krvi pred zdravljenjem napoved, ki je noben posamezen zagon modela ni presegel; ablacija, ki dobi samo receptor celic T, pa pokaže, da model prav to številčnost tudi uporablja. Informacijo onkraj nje doda samo transkriptom in le pri klonih z eno celico. Ničelni model vzorčenja je nato pokazal, da bi bilo pri 24 bolnikih brez kakršne koli resnične spremembe »ekspandiranih« celo več klonov, kot smo jih opazili, kontrola obrnjenega časa pa, da signal transkriptoma enako dobro napove preteklost kot prihodnost. Oznaka ekspanzije iz teh podatkov torej v veliki meri meri globino vzorčenja, signal transkriptoma pa pove predvsem, da je celica iz večjega klona.

Glavno spoznanje dela je zato metodološko: AUC na vseh celicah pri tej nalogi ne meri, koliko informacije o ekspanziji nosita transkriptom ali metabolno stanje celice. Vhodne modalitete je treba primerjati ob izhodišču iz številčnosti klona in med kloni, ki jih številčnost klona ne loči, oznako pa pred vsako primerjavo preveriti z ničelnim modelom vzorčenja in s kontrolo obrnjenega časa. Obe kontroli sta poceni in bi ju bilo vredno narediti pred učenjem modela, ne po njem.

Delo prispeva posodobljeno in vektorizirano izvedbo scFEA, s katero smo flukse ocenili za skoraj 70 000 celic, izračun metabolnih značilk iz modela Human-GEM za iste celice ter postopek vrednotenja, ki napoved modela TRIM primerja s številčnostjo klona na treh ravneh in negotovost oceni s ponovnim vzorčenjem po klonih. Največji težavi sta bili računska zahtevnost, zaradi katere smo model ovrednotili le pri dveh bolnikih, in nestabilnost učenja med semeni. Vprašanje, ali metabolno stanje celic T napoveduje odziv na imunoterapijo, ostaja odprto; za odgovor bi bilo treba metabolno stanje izmeriti neodvisno od transkriptoma in uporabiti oznako ekspanzije, ki jo je mogoče ločiti od šuma vzorčenja.

<!-- Izjava o avtorstvu (Vzorec 2026) že vsebuje alinejo o UI. Ali je potrebna še ločena izjava in kje,
     se dogovoriš z mentorjem; do takrat ostane tukaj kot neoštevilčen del, ki ni v kazalu. -->

::: {custom-style="Naslov brez stevilke"}
Izjava o uporabi umetne inteligence
:::


Pri pripravi dela sem uporabil orodje Claude (Anthropic) za pomoč pri pisanju in jezikovnem pregledu besedila, pri pisanju programske kode za obdelavo in analizo podatkov ter pri izdelavi ilustracij na slikah 1 in 2, ki sta nastali z generativnim modelom za slike. Vse vsebine, vire in rezultate sem preveril in zanje v celoti odgovarjam.

# Literatura

::: {#refs}
:::
