# WP8 — Mozgó Curie-közeli sűrű háló

Lezárt ellenőrzés: **372 sikeres teszt, 146,46 s**, nulla figyelmeztetés vagy
kihagyás. A numerikus eredményekhez a `*-corrected` könyvtárak mérvadók;
a hibás sorleképezés korábbi kísérletei érvénytelenítve maradtak meg.

## 1. Megvalósítás és hatókör

Elkészült az opt-in, hőmérsékletet követő TEAM36 hálózás. A fizikai test nem
mozog: ugyanazt az álló billetet diszkretizáljuk újra, a kapcsolt mágneses és
termikus feladat meglévő gyenge alakjával. A cikk szerinti A/B anyagtörvények,
a régi reprodukciós adattáblák és a backward Euler időintegrálás megmaradtak.

A három FE tartomány neve `billet_cold`, `billet_curie`, `billet_hot`. A címke
hálózási szerepet jelöl; mindhárom ugyanazt a folytonos acél-anyagtörvényt
használja. Hiányzó fázis esetén nincs mesterséges, vékony tartomány. A kezdeti
hideg állapotban a külső skin továbbra is finom, mert hidegen is kicsi a
behatolási mélység.

Alapértelmezett radiális célméretek: hideg **0,2 mm**, átmenet **0,05 mm**,
meleg **1 mm**. A hőmérsékleti ablak **Tc−50…Tc+30 °C**, geometriai védősávja
**0,3 mm**. Ezek konfigurálható hálóparaméterek, nem anyagmodell-váltási
küszöbök. A Curie-közeli fajhőcsúcsot és a meredek μ-változást is figyelembe
veszik; a cikk nem ír elő pontosan ilyen háromzónás küszöbértékeket.

### Miért kellett a helyi, z-függő változat?

Az első konzervatív prototípus az összes z-helyzetet egy radiális burkolóba
foglalta. A 62,5 s-os mentett mezőn ez túl sok elemet kér: a középsík tengelye
707,714 °C, palástja 833,008 °C, miközben a végsík kb. 528,83…614,39 °C.
Így majdnem minden sugaron egyszerre fordul elő hideg és meleg rész. A globális
burkoló összehasonlító eszközként megmaradt (`plan_envelope`), a futtató már a
helyi frontot követi (`plan_mesh`).

Az új módszer minden axiális sorban az `s(r,z)=∫dr/h(r,z)` monitor szerint osztja
el a csomópontokat. A sorok csomópontszáma és konnektivitása közös, sugár szerinti
csomóponthelyük z-vel változik. Így konform Q2 háló marad, függő csomópont vagy
új csatolási egyenlet nélkül. Az elemek egyenes élű, bilineáris geometriai
négyszögek; a megoldás natív Q2. A pozitív vízszintes szélességek és a konvexitás
ellenőrzése kizárja az átfordult elemeket.

Az egyik legnagyobb sorszintű igény határozza meg a teljes radiális
csomópontszámot. Ez a megoldás nem mindenhol minimális elemszámú adaptivitás:
egyes axiális sorok túlfelbontottak maradhatnak. Cserébe végig közös DOF-okat
használ, és a hideg/meleg régiók ugyanazon soron ritkábbak lehetnek a Curie-sávnál.
A 2000 radiális cellás védőkorlát diagnosztikus hibával leállít; nem változtatja
meg csendben a kért finomságot.

## 2. Mezőátadás és újraindítás

Elfogadott hőlépés után épül a jelölt új háló. A T-mező átadása az entalpia
Galerkin-projekciója:

`∫ φ_i h(T_új) dV = ∫ φ_i h(T_régi) dV`,

`J_ij = ∫ φ_i cp(T_új) φ_j dV`, ahol `dV = 2πr dr dz`.

A konstans próbafüggvény biztosítja az integrált entalpia megőrzését. Nincs
globális T-eltolás vagy legközelebbi csomópontos korrekció. Téglalapoknál tensor
overlay, z-függő négyszögeknél konvex poligonmetszet adja a közös integrálási
tartományt. Az integrálási háromszögekre bontás nem változtatja meg a natív
négyszög FE-mezőt. A cp-primitív mindig a kiválasztott anyagadat-forráshoz tartozik.

A projektált egyenlet toleranciája **1e-10**, koordinátánként nyolcpontos Gauss
kvadratúrával. A régi háló saját és a közös overlay-kvadratúra eltérését külön
mérjük; **1e-4** felett a remap elutasított. A közös kvadratúrán mért közel gépi
entalpiamegmaradás nem azonos a darabonkénti cp-görbe matematikailag egzakt
integrálásával. A jelentés a kettőt külön kezeli.

A komplex A átadása natív FE interpoláció, kizárólag a következő harmonikus
megoldás kezdőbecsléséhez. A billet közös DOF-jait elem/DOF azonosság korlátozza,
a réteges geometria egzakt chartja értékeli. A külső hálóban geometriai
elemtartalmazás és fizikai koordinátában ellenőrzött bilineáris inverz működik.
A legközelebbi elemközéppont csak keresési jelöltet ad, nem helyettesíti a
geometriai ellenőrzést vagy a mezőt.

A levegő/tekercs csomópontjai egy logikai Gmsh háló deformálásakor bitazonosak
maradnak. A következő Gmsh újrahálózás más külső diszkretizációt is adhat; ezt a
natív mezőátadás kezeli. Minden hálóváltás eldobja az EM és hő lineáris solver
régi faktorizációit. A mágneses feladat az új hálón ismét teljes residualkapuval
oldódik meg. Elutasított jelölt nem írja át az elfogadott állapotot.

Az atomi checkpoint tartalmazza a teljes aktív hálót, T/A mezőt és újraindítási
naplót. A változó elemszámú történet külön `state_*.npz` fájlokat használ; nem
tesz úgy, mintha egy rögzített méretű T-mátrix lenne. A külső ledger elvesztése
utáni restart is tesztelt. Az `em.msh` a Gmsh logikai előhálója; a tényleges,
leképezett háló a state NPZ-ben és a generált ábrákon található.

## 3. A μᵣ-cikcakk okának ellenőrzése

Nem véges differenciás deriválási lépés okozza: B-t az A potenciál natív
alakfüggvényeinek analitikus deriváltjával számítjuk. H1/Q2 A folytonos, de
deriváltja elemhatáron ugorhat. A meredek Curie-törvény a B/T hibát felerősíti.
Az összeállítás egy elemenkénti RMS B-t és átlagos T-t használ; a pontprofil a
helyi B/T alapján újraértékeli a μ-t. Az utóbbi nem azonos az összeállítás P0
anyagparaméterével, ezért a két profilt külön exportáljuk.

A cikk 5.1. szakasza ugyanezt a ripple-hatást említi elégtelen felbontásnál.
Az alábbi kontrollban az eredeti 62,5 s-os T-mező maradt előírt, az új A modell
és a cikkből digitalizált transzport azonos. Minden eset új EM-megoldás:

| Háló | EM DOF | Teljesítmény | Bz egyoldali ugrás RMS | Relatív ugrás | Nyers μ többletvariáció |
|---|---:|---:|---:|---:|---:|
| Régi helyű shell, közepes Q2 háló | 14867 | 64,27199 kW | 0,106087 T | 0,93889 | 388,530 |
| Helyi adaptív sorok, 0,1 mm átmeneti cél | 51587 | 64,29606 kW | 0,010482 T | 0,08809 | 282,977 |
| Helyi adaptív sorok, minden radiális cél felezve | 93585 | 64,30449 kW | 0,005239 T | 0,04409 | 108,681 |

A második és harmadik háló közötti teljesítményeltérés **0,01311%**, miközben az
ugrás feleződik. A shell→finom helyi háló ugráscsökkenése kb. **95,1%**.
Tehát stabil integrált teljesítmény mellett a lokális profil még érzékeny lehet.
Ez jelentős térbeli felbontási hibát igazol; nem bizonyítja minden látható
nemmonoton rész numerikus eredetét, hiszen valódi telítés is előfordulhat.
A profilokra nem került simító szűrő.

A pontbeli és P0 μ legnagyobb eltérése rendre **150,07 / 47,59 / 43,87** volt.
A többletvariáció `TV(μ)−|μ(R)−μ(0)|`, önmagában nem hibabecslő. A normalizált
ugrás RMS-alapú, kis térerősségű tartományban óvatosan értelmezendő.

Az első helyi háló 3160 hideg / 5055 Curie / 845 meleg hőelemet, a finomabb
6330 / 10095 / 1695 elemet tartalmazott. A teljes EM háló legkisebb szöge
**10,35° / 20,19°**, legkisebb skálázott sarok-Jacobija pozitív. A végréteg és a
bulk eltérő axiális mérete miatt nagy szomszédos területarány maradhat; ez nem
azonos a korábbi levegőbeli legyezős topológiával. Feltétel nélküli kondíciószám-
javulást vagy teljes pontbeli μ-konvergenciát nem állítunk.

Az EM idők **20,13 / 108,18 / 176,53 s**, teljes esettartamok
**21,37 / 116,00 / 191,08 s** voltak párhuzamos helyi terhelés mellett. Ez a kör
felbontási kontroll, nem azonos hibára optimalizált sebességverseny.

Források: `results/wp8-curie-local-corrected/refinement.json`, `raw_refinement.png/pdf`,
esetenként `profile.csv` és `frozen_fields.npz`. A korábbi globális burkolós
kontrollok `results/wp8-curie-envelope/` alatt maradtak meg. Ott a 0,1/0,05 mm
hálók teljesítménye 64,30720 / 64,30509 kW, Bz ugrása 0,013394 / 0,006702 T.

### Javított kapcsolt futás: 62,5–64,5 s, Δt=0,5 s

A valódi 20 menetes geometrián öt állapot futott végig: egy induló remap és
négy időlépés közbeni hálómozgatás. A vizsgálati bulk dz cél 20 mm volt, az
alapértelmezett 5 mm-nél durvább; end dz cél 0,25 mm. A radiális célok itt
0,2 / 0,1 / 1 mm, mindvégig 51587 EM és 36905 termikus DOF-fal.

| t [s] | P [kW] | Tengely [°C] | Palást [°C] |
|---:|---:|---:|---:|
| 62,5 | 64,29718 | 707,71401 | 833,00833 |
| 63,0 | 63,87045 | 709,44753 | 832,92260 |
| 63,5 | 63,57482 | 711,13035 | 832,83888 |
| 64,0 | 63,45754 | 712,76549 | 832,75265 |
| 64,5 | 63,76633 | 714,35560 | 832,66848 |

A középsík 770 °C-os frontja **16,63294 → 15,75539 mm**-re mozdult befelé;
a csomópontok legnagyobb teljes elmozdulása **1,696 mm** volt. Az összes mentett
sor előírt és tényleges koordinátái közötti maximum **7,79e-16 m**. A hideg /
Curie / meleg régió maximális vízszintes elemméretei minden állapotban a kért
0,2 / 0,1 / 1 mm alatt maradtak. A végső értékek **0,16122 / 0,09934 /
0,67637 mm**. A végső fáziselemszám **2678 / 5693 / 689**.

Maximum EM residual **8,295e-7**, hő residual **4,333e-9**. Az elemazonos Joule-
teljesítményátadás relatív hibája legfeljebb **4,565e-16**, a közös A-nyom ugrása
mind az öt állapotban nulla. A diszkrét BE hőmérleg maximumhibája **6,67e-5**.
Két másodperc alatt **127599,996 J** indukált energia adódott; ez csak a folytatás
intervallumának energiája.

A remap közös kvadratúrán mért maximum energiahibája **6,99e-14**, külön natív/
overlay eltérése **3,02e-7**, maximum **1,792 J** a kb. 5,9 MJ-os félmodell-
entalpián. A nodális projekciós korrekció az induló, más elrendezésből történő
átadásnál **1,275 K**, a négy mozgó hálós lépésben legfeljebb **0,363 K**.
Az energia megőrzése nem bizonyít pontbeli hőmérsékleti konvergenciát; a kis
végső teljesítmény-visszaemelkedés fizikai eredetét ez a rövid kontroll nem
dönti el. Az átadás és a bulk dz finomítási érzékenysége külön vizsgálható.

A futási számláló **447,96 s**-ot mért; az első EM 48 iteráció/115,99 s,
a következők 17–19 iteráció/39,55–45,41 s. Megfigyelt munkakészlet kb.
0,85–1,08 GB, nem hitelesített csúcsmemória. A mesh-váltások ténylegesen eldobták
a régi faktorizációkat. A kész checkpoint újraolvasása és EM-újraellenőrzése
**bitazonos T-t, A-t és hálófingerprintet** adott.

Forrás: `results/wp8-curie-continuation-corrected/continuation/`, benne ledger,
checkpoint, state/profile fájlok, run_summary és `restart_validation.json`.
A PNG/PDF ábrák a hálókat, nyers μ-profilt, P/T történetet és DOF-számot mutatják.
A `density_validation.json` mind az öt állapot célméreteit és sorhibáit rögzíti.
A generált eredményfájlok jegyzéke és érvényességi besorolása
`results/wp8-artifacts.json`; ezek helyi, Gitből kizárt kimenetek.
A `wp8-curie-local/` és `wp8-curie-continuation/` korábbi adatai a kettős
sorleképezési hiba miatt **érvénytelenített kísérletek**, nem baseline-ok.

## 4. Tesztelési napló

- Első új kör: **1 hibás, 16 sikeres, 11,48 s**. A túl durva tesztháló első
  cellája átfogta a feltételezett hideg magot; a konzervatív burkoló helyesen
  nem címkézte hidegnek. A gyártási védelmet nem gyengítettük; a tesztprofilban
  valóban feloldható hideg magot hoztunk létre.
- Következő körök: **17 sikeres / 10,96 s**, **20 sikeres / 18,97 s**.
- A helyi soros változat első köre: **2 hibás, 20 sikeres / 15,69 s**.
  Javítva a minden híváskor újra növekedő párossági kerekítés és az A-seed
  keresése. Következő kör: **22 sikeres / 20,22 s**.
- További fluxus- és elutasítási esetekkel: **24 sikeres / 27,08 s**.
- Egy keresési változatnál **1 hibás, 24 sikeres / 22,29 s**: a triangulációs
  kereső elutasított egy vékony geometriát. A valódi tekercses kontrollban a
  natív referencia-Newton inverze is hibázott. A végső megoldás geometriai
  tartalmazás + fizikai koordinátás bilineáris inverz, natív Q2 kiértékeléssel.
- Végső célzott kör: **26 sikeres / 25,68 s**.
- Köztes teljes regresszió: **367 sikeres / 163,02 s**.
- Korábbi teljes regresszió: **371 sikeres / 154,83 s**, nulla figyelmeztetés,
  kihagyás vagy hiba, `-W error -o junit_family=xunit1` mellett. Mind a 345
  korábbi eset megmaradt.

Utóellenőrzéskor a vékony geometriák konvexitása/energiája mellett a kért
csomóponteloszlást is végigmértük. Ez tárta fel a toleráns sorcsoportok kettős
leképezését. Javítás után **26 célzott eset / 24,49 s**, majd **371 teljes eset /
172,62 s** sikeres. A természetes kis tesztháló önmagában nem reprodukálta a
lebegőpontos szétválást; explicit ±6e-15 m-es OCC-szerű sorfixture készült.
Külön bizonyítottuk, hogy ugyanaz a fixture a korábbi leképezést elutasítja,
a javítottal átmegy (`results/wp8-regression-proof/validation.json`). A lezáró
tesztkör ezt az esetet is tartalmazza. A fenti numerikus táblák már kizárólag
a javított leképezéssel megismételt kontrollokból származnak.

Végső teljes kör: **372 sikeres / 146,46 s**, **27 új eset**, a korábbi 345
változatlan megőrzésével; nulla figyelmeztetés, hiba vagy kihagyás. A végső
napló `.wp4tmp/wp8-final.xml` / `.log`. A forráskódon ezután csak a dokumentáció
lezárása és helyi Git-checkpoint történt.

A tesztek lefedik: Q1/Q2 és komplex értékek, natív deriváltak, nyújtott elemek,
rejtett belső T-csúcs Bernstein-korlátja, tensor/poligon remap, nemlineáris cp,
tengelyszimmetrikus energia és zárt fluxus, közös DOF-folytonosság, frontmozgás,
védelem, eltűnő fázis, megváltozatlan külső csomópontok, solver-cache eldobása,
elutasított jelölt érintetlen állapota, restart és paraméterütközés, CLI/plot.

## 5. Reprodukálás és megmaradó határok

```powershell
python -m pytest -q -W error -o junit_family=xunit1 --junitxml=.wp4tmp/wp8-final.xml
python -m examples.magnetics.TEAM.TEAM36.team36_full_coupled_v3_3 --adaptive --end .2 --output results/wp8-short --plots
python -m scikit_femm.benchmarks.team36_adaptive_study frozen --state 62.5 --output results/wp8-curie-local-corrected
python -m scikit_femm.benchmarks.team36_adaptive_study continuation --state 62.5 --duration 2 --output results/wp8-curie-continuation-corrected
```

A folytatás a mentett legacy T-ből indul, majd az új cikkanyagokkal számol tovább.
Nem tekinthető 0-tól újraszámított, önkonzisztens cikkadatú előtörténetnek. Új
teljes 70 s-os adaptív benchmarkfutást ez a csomag nem állít. A változó hálójú
futtató teljes ütemezése és checkpointja rendelkezésre áll.

A Gmsh és scikit-fem referenciaforrások csak olvasva lettek; FEMM-kód nem került
átmásolásra. Nem kellett új függőség. A verziók az elfogadott környezetéi:
Python 3.12.2, Gmsh API/DLL 4.14.1, scikit-fem 11.0.0, NumPy 2.3.4,
SciPy 1.16.2, meshio 5.3.5, Matplotlib 3.10.7. Az ábrák/mezők/cache helyi,
Gitből kizárt eredmények. A felhasználói cikkmappa változatlan.

## 6. Fájlonkénti változásjegyzék

A lista az `1cef429` állapothoz viszonyít. Forrásfájl nem lett törölve vagy
mozgatva. Helyi implementációs checkpointok: `dd94862`, majd az idempotens
leképezés/natív keresés javítása `f093432`; push nem történt.

| Fájl | Változás és indok | Ellenőrzés, megmaradó korlát |
|---|---|---|
| `scikit_femm/benchmarks/team36_model.py` | BilletPatch és validált teljes Cartesian előháló-partíció; dinamikus billet_names, felületszomszédság és célméretek. | Régi teljes regresszió és új címke/quad/interfésztesztek; egyenes logikai téglalapokat épít, a fizikai görbült sorokat külön adapter kezeli. |
| `scikit_femm/benchmarks/team36_run.py` | Dinamikus billetnevek az EM/T profilban; opt-in adaptive CLI és radiális/front vezérlők. | CLI routing és mind a régi fixhálós eset; az adaptive választás quad/graded útvonalat kér. |
| `scikit_femm/benchmarks/team36_adaptive.py` | Új elfogadott lépéses adaptív futtató, entalpiaátadás, változó hálós mentések, atomi restart, cache-reset és konzervatív burkolós kontroll. | Rövid kapcsolt tesztek, restart, residual/energia és szándékosan elutasított remap; csak TEAM36 memória nélküli anyagjaihoz használjuk. |
| `scikit_femm/benchmarks/team36_front.py` | Új helyi z-függő monitor, csomópontleképezés, három FE régió, pontos billet-DOF korlátozás és komplex kezdőbecslés. | Axialitás, konstans külső pontok, konvexitás, teljes 20 menetes geometria és frontmozgás; közös sorszám miatt túlfelbontás maradhat. |
| `scikit_femm/benchmarks/team36_adaptive_study.py` | Új simítatlan pont/P0/derivált diagnosztika, befagyasztott T-finomsági kontroll, változó hálós ábrák és folytatási CLI. | Tényleges EM-kontrollok, exportteszt és ábrák; a külső T-előtörténet eredetét külön kell értelmezni. |
| `scikit_femm/mesh/remap.py` | Új natív téglalap-chart, Bernstein-korlátok és konzisztens cp-tangensű entalpiaprojekció. | Analitikus/nemlineáris és tengelyszimmetrikus energia, elutasítás; konstans sűrűség és deklarált anyagtartomány. |
| `scikit_femm/mesh/layered.py` | Új egzakt réteges Q1 geometriai chart, natív Q2 érték/derivált és konvex poligon-overlay kvadratúra. | Komplex polinom, derivált, térfogat/energia és réses háló ellenőrzése; vízszintes axiális rétegek és konform sorok szükségesek. |
| `scikit_femm/mesh/sampling.py` | Új ellenőrzött konvex quad-tartalmazás és fizikai inverz, natív Q1/Q2 értékmintavétellel. | Nyújtott/csavarodott quad, komplex polinom, külső pont elutasítása és teljes tekercs; nincs extrapoláló vagy nearest-value fallback. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | Adaptive hívási példa és WP8 dokumentációs hivatkozás. | Meglévő import/CLI tesztek és az új routing; a fixhálós alapértelmezés megmaradt. |
| `tests/test_curie_remeshing.py` | 27 új regressziós/analitikus eset, explicit ulp-sorfixture-rel. | 372-es teljes körben sikeres; nem helyettesítik az új hosszú benchmark T-időkonvergenciáját. |
| `README.md` | Adaptive futtatási/restart példa, mértékegységek, checkpoint/export különbség és korlátok. | A végrehajtott API-khoz/parancsokhoz egyeztetve. |
| `docs/refactor/architecture.md` | Réteges geometria, remap, diagnosztika, változó hálós állapot és nyilvános scenario API felelősségei. | Kódhoz és tesztekhez egyeztetve; nincs új fizikai csatolóegyenlet. |
| `docs/refactor/audit.md` | Új/módosított források besorolása, fogyasztók, bizonyítékok és kockázatok. | Git-diff és e teljes fájljegyzék. |
| `docs/refactor/baseline.md` | Új, elkülönített háló/μ kontrollok, tesztek, folytatás és kvadratúrakorlát. | XML/JSON/CSV, meglévő eredmények felülírása nélkül. |
| `docs/refactor/roadmap.md` | Külön jóváhagyott WP8 végrehajtási állapot és a hosszú futás korlátja. | A következő WP nem indult el. |
| `docs/refactor/wp8-curie-remeshing.md` | Új előzetes terv, majd a burkolós kísérlet alapján indokolt helyi soros terv, egyenletek és források. | Megvalósítással egyeztetve; az első tervet nem állítja változatlan véglegesnek. |
| `docs/refactor/wp8-report.hu.md` | Ez a magyar eredmény- és változásjelentés. | Tényleges futási naplókból készült; korlátokat és javítás előtti hibákat is rögzít. |
