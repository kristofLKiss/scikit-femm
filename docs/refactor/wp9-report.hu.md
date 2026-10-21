# WP9 — ritka Jacobi-mátrix, Newton és behatolásalapú háló

## Megvalósítás

A támogatott mágneses DC/harmonikus/BE, hővezetési és elektromos feladatokhoz
elkészült a Newton-út. A mágneses és hőtani Jacobi-mátrix a ténylegesen
összeállított diszkrét reziduumot deriválja, beleértve az elemenkénti
mezőátlagolást, a sugárzást és az áramköri blokkokat. A komplex mágneses
anyagok valós/képzetes blokkderiválást használnak. Az elektrosztatika és a
jelenleg támogatott EQS az ismeretlen potenciálban lineáris: itt a Newton
állandó, pontos Jacobi-mátrixszal dolgozik, a meglévő lebegő vezetőkkel és
potenciálrögzítésekkel együtt. A Picard és a hibrid mód megmaradt.

Az explicit derivált nélküli egyedi, memória nélküli, elemen belül lokális
anyagtörvényekhez lokális együttható-deriválás áll rendelkezésre. A teljes
globális ismeretlenvektor oszloponkénti perturbálása kizárólag a korábbi kis
algebrai teszt-orákulum marad. Történetfüggő modellhez továbbra is külön
validált próba/commit/tangens szerződés szükséges; ilyen nélkül a Newton tiltott.

A tulajdonos pontosítása szerint választható `[core]/[penetration]/[hot]`
hálómonitor készült. A finom sáv a hideg oldalra 2δ-t, a meleg oldalra további
δ-t fed le. Hideg induláskor a billet külső felülete is a finom sávban van.
δ a számított RMS mágneses mező szekáns permeabilitásából és a meglévő
vezetőképességből származó becslés. A korábbi hőmérséklet-monitor megtartása
biztosítja az előző futás reprodukálhatóságát. A fizikai anyagtáblák, a
gyenge alakok és az energia/power konvenciók változatlanok.

## Ellenőrzések és állapot

- Az első részletes regressziós kör: **253 sikeres teszt**, 49,82 s.
- Az új sávmonitor és rövid Newton-csatolt futás köre: **48 sikeres**, 22,64 s.
- A kibővített tangens/lineáris tesztkör: **126 sikeres**, 3,96 s.
- Az első teljes körben 507 teszt sikerült; az egyetlen hiba a régi teljes
  forrás-AST ujjlenyomat új metódusok miatti eltérése volt. Az eredeti digest
  megtartásával szűkítettem ezt az ellenőrzést a változatlan megvalósításra;
  a három sugárzási végrehajtási javítás külön reziduumtesztet kapott.
  Ezután a csomag/tangens/lineáris kör **138 sikeres**, 4,06 s.

A végleges teljes tesztkör, a nagy hálós összehasonlítás és a friss 80 s-os
futás állapotát a munkacsomag lezáró bejegyzése rögzíti. A rövid tesztből
nem következik a teljes időtartomány vagy a térbeli konvergencia igazolása.
A hideg mező korábbi cakkosságának megszűnését csak az új futás nyers
profiljainak és finomításának összevetése után lehet állítani.

## Fájlonkénti változásjegyzék

Az útvonalak a tároló gyökeréhez képest értendők. Nem történt mozgatás vagy
törlés. Minden alábbi fájl létrehozott vagy módosított; a referencia-tárolók
és a tulajdonos TEAM36 markdown/ábra mappája érintetlen.

| Fájl | Pontos változás, indok | Ellenőrzés és fennmaradó korlát |
|---|---|---|
| `scikit_femm/solvers/tangents.py` (új) | Lokális mátrixcache, láncszabály-összeállítás, interpolációs/lokális derivált, komplex valós blokkok és szabad DOF-kivágás. | P1/P2/Q1/Q2 Jv és mesh-identitás; egyedi lokális fallback nem használható nemlokális anyagokra. |
| `scikit_femm/physics/magnetic/tangent.py` (új) | A tényleges P0 RMS B-redukció és skalár/tenzor reluktivitás láncszabálya; áramköri bővítés. | Mindkét geometria, komplex mező, BE-port, nulla mező; meglévő tenzorkonvenció megőrizve. |
| `scikit_femm/physics/thermal/tangent.py` (új) | k(T), rho(T)cp(T), BE-előzmény és nemlineáris perem tangense. | Jv, változó sűrűség, sugárzás; egyedi új perem saját korrekciót igényel. |
| `scikit_femm/physics/magnetic/materials.py` | Szekáns anyagtörvények pontos deriváltjai, komplex hiszteretikus fázis és TEAM36-táblainverzió; lokális egyedi fallback. | Analitikus/direkcionális ellenőrzések; töréspontok egyoldali deriváltja dokumentált. |
| `scikit_femm/physics/magnetic/problem.py` | Fizikaoldali ritka Jacobi-hook. | Mágneses regressziók; gyenge alak változatlan. |
| `scikit_femm/physics/thermal/materials.py` | Vezetési és térfogati hőkapacitás-derivált protokoll, táblázatos explicit meredekségek. | BE Jv és egyedi rho(T) teszt; nincs új extrapoláció. |
| `scikit_femm/physics/thermal/boundaries.py` | Sugárzási tangensek; a tiszta sugárzás hibás h runtime-listájának, skalár alakjának és kombinált induló Tlin0-jának javítása. | Nyolc perem-Jv teszt, clamp és axiális/planáris út; a meglévő kombinált perem fizikai routingja megőrizve. |
| `scikit_femm/physics/thermal/problem.py` | Hőtani Jacobi-hook. | Hőtani regressziók; hőmérséklet-redukció változatlan. |
| `scikit_femm/solvers/solver.py` | Ritka fizikai hook integrációja, diagnosztikák, soronkénti reziduumkapu megtartása, tartományon kívüli próbák visszaléptetése és nulla mezős keresési skála. | Solver/tangens tesztek és nagy hálós próba; hideg indulás erős csillapítást igényelhet. |
| `scikit_femm/solvers/recycling.py` | Legfeljebb négy iteratív LU-pontosítás gyenge sorokra, számlálóval. | Valós/komplex gyengesor-regresszió és célzott pontatlan első megoldás; tolerancia változatlan. |
| `scikit_femm/solvers/nonlinear.py` | Pontos affin Newton a lineáris potenciálfeladatokhoz; bemenetellenőrzés és JSON-kompatibilis számlálók. | Elektromos analitikus tesztek, komplex kezdőérték, hibás bemenetek. |
| `scikit_femm/solvers/potential.py` | Newton bekötése a meglévő lebegővezető/gauge redukcióba. | Elektromos tesztek; nincs redundáns csatolási kényszer. |
| `scikit_femm/physics/electrostatic/problem.py` | Reziduum/Jacobi API, opcionális Newton és megoldásjelentés. | Analitikus elektrosztatika, négy elemtípus, mindkét geometria. |
| `scikit_femm/physics/electrostatic/eqs.py` | Harmonikus és BE reziduum/Jacobi, kezdeti érték és Newton-választás. | RC, relaxáció, Debye frekvenciamodell, vezető/gauge; új időtartománybeli diszperzió nincs. |
| `scikit_femm/benchmarks/team36_model.py` | Cikk A/B implicit deriváltja, cikk hőtani meredekségei, összetett peremtangens, EM/hő solverválasztás. | Alacsony/erős B és Curie-derivált; az anyagmodellek értékei változatlanok. |
| `scikit_femm/benchmarks/team36_run.py` | EM/hő Newton és hibrid kiválasztása a futtatóban/CLI-ben. | Rövid TEAM36 és régi benchmark regressziók. |
| `scikit_femm/benchmarks/team36_adaptive.py` | Newton-diagnosztika, régi checkpoint mezők normalizálása; választható penetrációs seed és azonos időpontban korrigált EM-háló. | Rövid csatolt futás és restart; instabil háló nyolc korrekció után hibával megáll. |
| `scikit_femm/benchmarks/team36_front.py` | Mezőfüggő skin-depth monitor, meleg oldali ráhagyás, core/penetration/hot FE-címkék. | Pontos sávhatár, telítési szélesedés, restart; lokális δ becslés, térbeli függetlenség még vizsgálandó. |
| `scikit_femm/benchmarks/team36_validation.py` | `--method` és `--refinement` kapcsolók; mindkét fizika Newtonnal indítható. | Ütemezés/CLI regresszió; a cikk időpontjai explicit maradnak. |
| `scikit_femm/benchmarks/team36_validation_plots.py` | Solvermegjelölés és új címkék mezővel helyreállítása. | Mentett állapot és plot/export regresszió; a korábbi adatok nem írhatók át új baseline-ná. |
| `tests/test_sparse_newton.py` (új) | Ritka Jv, anyagderivált, komplex/BE/áramkör, hőtani perem, elektromos Newton, cache és bemeneti regressziók. | Figyelmeztetések hibaként; a teljes futás külön numerikus validáció. |
| `tests/test_penetration_mesh.py` (új) | Hideg külső sáv, meleg ráhagyás, telítési szélesedés, rövid kétfizikás Newton és restart. | Automatikus analitikus/integrációs tesztek; teljes térbeli konvergenciát nem helyettesít. |
| `tests/test_recycling.py` | Iteratív pontosítás célzott regressziója. | Az első hibás lineáris közelítés pontosítás után az eredeti kapun átmegy. |
| `tests/test_package.py` | Eredeti AST-digest megtartása az új tangens API és három külön tesztelt végrehajtási javítás normalizálásával. | Változatlan gyenge alakok/anyagkiértékelés és eredeti anyagtábla-hash ellenőrzése. |
| `docs/refactor/wp9-sparse-newton.md` (új) | Egyenletek, feltevések, referenciák, lineáris pontosság és sávszabály terve. | A végrehajtott tesztekhez kötött szerződés; nem referenciaeredmény. |
| `docs/refactor/wp9-report.hu.md` (új) | Ez az állapot-, teszt- és fájljelentés. | Mért adatok és korlátok elkülönítve. |
| `docs/refactor/architecture.md` | Aktuális tangens- és hálófelelősségek. | Kód/API megfeleltetés. |
| `docs/refactor/baseline.md` | Új teszt-/futáslefedettség, korábbi mért baseline megőrzése. | Sem korábbi numerikus referencia, sem cikkadat nincs átírva. |
| `docs/refactor/audit.md` | Új modulok és fogyasztóik osztályozása. | Nincs fájltörlés vagy támogatott fogyasztó eltávolítása. |
| `docs/refactor/roadmap.md` | Tulajdonos által engedélyezett WP9 és aktuális futási kapuk. | Következő munkacsomag nem indult. |

Az ideiglenes vizsgálók, hálók, NPZ/CSV/plot kimenetek a Git által figyelmen
kívül hagyott `.wp4tmp/` és `results/` alatt maradnak. Csomagtelepítés és
referencia-tároló módosítása nem történt.

## Végleges kódellenőrzés és nagy hálós mérés

A teljes kör **516/516 sikeres teszt**, 187,62 s, nulla figyelmeztetés/skip/hiba.
A végső szerializálási/seed-paraméter javítás után a célzott kör
**145/145 sikeres**, 16,20 s. Az eredeti anyagtábla- és gyengealak-digest
változatlan referencia maradt. `git diff --check` sikeres.

A korábbi elfogadott hálókon, a mentett mágneses mező 90%-áról indítva:

| Idő [s] | EM DOF | Newton-lépés | Reziduum | Mező relatív L2 hibája | Teljes billet P [W] | Solveridő [s] |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 30489 | 4 | 5,44961·10⁻⁷ | 4,00805·10⁻⁸ | 185351,9658 | 11,62 |
| 3 | 31375 | 4 | 6,76250·10⁻⁷ | 7,30934·10⁻⁸ | 227691,2792 | 11,56 |
| 62,5 | 44421 | 5 | 1,44490·10⁻⁹ | 6,50034·10⁻⁸ | 64805,3599 | 21,18 |

Mindhárom ritka elem-Jacobit használt, Picard-visszaesés nélkül. A Jacobi
nemnullák száma 1 553 728 / 1 589 744 / 2 374 880; nincs sűrű globális mátrix.
A teljesítmény relatív eltérése mindenütt 1,30·10⁻⁷ alatti. A hideg nagy
hálón a Newton-irányú Jv-próba normabeli hibája 4,4·10⁻⁸. Ezek meleg
kezdőértékű összehasonlítások; nem a nullamezős indulás időmérései.
A hideg indulásnál megfigyelt erős csillapítás fennmaradó teljesítménykorlát.
A nonlinear EM-tolerancia 10⁻⁶, a hőtani 10⁻⁸; az új futás nem lazítja őket.

## Friss 80 s-os futás elindítva

- Forrás-checkpoint: `d3de119`, ág: `work/wp9-sparse-newton`.
- Indulás: 2026-10-21 14:24:17 helyi idő; Python PID: **5780**.
- Kimenet: `results/team36-a-newton-penetration-80s-dt0p5/`.
- EM és hő: `newton`; monitor: `penetration`; kezdeti T: friss 20 °C.
- 0..1 s között Δt=0,2 s, utána Δt=0,5 s; explicit cikkidők:
  12,5 / 25 / 49,5 / 62,5 s; végidő 80 s.
- Indítóparancs: `python -u -m scikit_femm.benchmarks.team36_validation
  --method newton --refinement penetration --step 0.5
  --output results/team36-a-newton-penetration-80s-dt0p5`.
- A sikeres numerikus befejezést automatikusan a teljes plot/export követi.
  A korábbi Anderson/Picard-futás külön könyvtárban megmarad.

Az induláskor ellenőrzött folyamat aktív, a hibakimenet üres; az induló
`core` és `penetration` fizikai címkék jelen vannak. A megfigyelt munkahalmaz
kb. 0,47 GB, ez pillanatnyi érték, nem csúcsmemória. Tízperces ellenőrző
ébresztés beállítva az aktív Codex-munkamenetre; nem önálló operációsrendszer-
szolgáltatás. A friss 80 s-os futás eredménye még nem lezárt validáció.

### Nagy hálós indításkor feltárt és javított integrációs hibák

Az első, 5780 PID-ű kísérlet a kezdeti hálókorrekció utáni interfészdiagnosztikánál
megállt, még az első elfogadott checkpoint előtt. A scikit-fem iteratív
térfogat-inverziója egy vékony négyszögelem élén nem konvergált. Az interfész
értékeihez korábban is használt pontos, affin referenciaél-leképezést most már
a natív facetbázis inicializálása is használja. A fizikai/numerikus gyenge alak,
kvadratúra és csatolási egyenlet változatlan. A hibás futás kimenete megmarad;
nem validált eredmény és nem restart-alap.

Az EM-megoldás utáni címkézéskor a vezetőképesség immár az aktuális elemenkénti
hőmérsékletből származik; nem áll vissza hideg helyőrzőre a veszteségintegrál
előtt. Ezt külön, meleg hőmérsékletprofilt használó regresszió védi.

További módosított fájlok:

| Fájl | Módosítás, indok | Teszt és korlát |
|---|---|---|
| `scikit_femm/mesh/trace.py` | A meglévő pontos egyenesél-referenciaformula közös segédfüggvénybe emelve. | Korábbi interfész- és mortar-tesztek; görbült geometria támogatását nem bővíti. |
| `scikit_femm/mesh/conforming.py` | A közös élformula használata a natív facetbázis inicializálásakor, térfogati Newton-inverzió helyett. | Vékony, torzított quad; eredeti natív gradiens/normál/kvadratúra megmarad. |
| `tests/test_interfaces.py` | Regresszió letiltott iteratív inverzióval; komplex értékek és gradiensek vizsgálata nyújtott quadhálón. | Régi interfésztesztekkel együtt végrehajtva. |

A `team36_front.py` kiegészült az aktuális σ(T) megőrzésével; a
`team36_validation.py` opcionális, ellenőrzött `--cold-seed` kezdőbecsléssel;
a `test_penetration_mesh.py` ezek és az új CLI-kapcsolók regresszióival.
A hideg seed kizárólag mágneses kezdőbecslés: minden T DOF-nak friss, homogén
20 °C-nak és minden fizikai paraméternek egyeznie kell; az új hálón új EM
megoldás készül. Felfűtött termikus előtörténetet ez nem örökít át.

A célzott interfész/penetráció/remesh kör a javítás után **62 sikeres teszt**,
38,53 s. A teljes kör újrafuttatása és a javított nagy futás újraindítása
a következő végrehajtási bejegyzésben szerepel.

## Javított végrehajtás — aktív futás

A `d570849` forrás-checkpoint végső teljes ellenőrzése: **520/520 teszt sikeres**,
181,34 s, figyelmeztetések hibaként kezelve, nulla skip/hiba. A célzott
interfész/CLI/penetráció kör 47/47 tesztje 32,81 s alatt sikerült.

A javított 80 s-os futás 2026-10-21 **14:38:17** helyi időben indult,
PID **18080**, kimenete:
`results/team36-a-newton-penetration-80s-dt0p5-v2/`.
Az indítás az előző parancshoz hozzáadja:
`--cold-seed results/team36-a-adaptive1-80s-dt0p5`.
Minden kezdeti hőmérséklet 20 °C; a seed kizárólag a mágneses Newton
kezdőbecslése. Az új hálón új EM-megoldás és tényleges sávkorrekció történt.
A két induló hálóesemény után az első elfogadott állapot:

- P = **184815,1770 W**, EM DOF = **32381**;
- mágneses reziduum **3,67168·10⁻¹⁰**, 2 Newton-lépés, 6,40 s;
- kezdeti hőmérséklet a tengelyen/felületen egyaránt 20 °C;
- 0,2 és 0,4 s-nál 3 EM és 2 hőtani Newton-lépés, Picard-visszaesés nélkül;
- 0,4 s-nál mágneses reziduum 5,45289·10⁻¹⁰, hőtani 3,61804·10⁻¹¹;
  teljesítmény 194579,3158 W, felületi T = 66,3764 °C.

A vizsgált hideg középsíkban δ = **1,18823 mm**; a finom sáv
**[27,62354; 30] mm**, belső finom celláinak legnagyobb radiális szélessége
**0,097553 mm**. A z=250 mm-es sorban δ=1,18996 mm; a billet végén
δ=0,212245 mm. Ez a térfüggő skin-depth monitor eltér a korábbi állandó
0,5 mm-es külső héjtól. A maximum rekonstruált hideg μr továbbra is **601**.

Nyers, simítás nélküli hideg összevetés készült:
`early-check/cold_mesh_comparison.png` és `.pdf`, mellette JSON-metrikák.
A Bz-ugrás RMS-e 0,131749 T-ról 0,102397 T-ra csökkent. A pontbeli és
összeállított P0 μ közti maximális eltérés 182,546-ról 103,208-ra csökkent.
A görbe továbbra is cakkos; a teljes variáció többlete még nőtt is, ezért
nem állítható, hogy a probléma megoldódott vagy a háló már konvergens.
Az új hideg teljesítmény kb. 0,29%-kal alacsonyabb; a megváltozott háló
hatása külön kezelendő a régi hálókon igazolt solveregyezéstől.

Felezett radiális célméretű külön hideg ellenőrzés is indult az
`early-check/refined_half/` alatt. Ez nem változtatja meg a futó 80 s-os
eset hálóparamétereit. A teljes időtartomány, a későbbi Curie-front és az
energiabázis a folytatódó futás után értékelhető. Az új munkamenetbeli
tízperces monitor a v2 mappát figyeli; a régi hibás indítás monitorja leállt.

### Hideg radiális finomítási próba befejezve

A külön, felezett radiális célméretű futás 0 és 0,01 s állapota konvergált.
A hideg állapotban 326 radiális cella volt az eredeti új monitor 166 cellája
helyett. A Bz-ugrás RMS-e **0,0527421 T**, közel fele a 0,102397 T-nak;
a pontbeli/összeállított μ maximális eltérése **53,5135**, a korábbi
103,208 helyett. A hideg teljesítmény **184919,1523 W**, kb. **0,056%**
eltérés az új alapháló 184815,1770 W-jától. A μ teljes variációtöbblete
2519,62-ről 2144,40-re csökkent, de a nyers görbe nem vált simává.

Ez közvetlen bizonyíték radiális diszkretizációs összetevőre. Az elemenkénti
P0 anyagkiértékelés és a H1 potenciálból rekonstruált, elemenként ugró
gradiens meglévő viselkedése megmaradt. A Jacobi direkcionális ellenőrzése
és a meshfüggő ugráscsökkenés alapján ezt nem egy hibás Newton-derivált
elfedésével javítjuk. Egy finomítási szint még nem teljes konvergenciavizsgálat.
A háromgörbés, simítás nélküli összehasonlító plot frissült ugyanazon a
`early-check/cold_mesh_comparison.png` / `.pdf` útvonalon. A fő 80 s-os futás
paraméterei változatlanok; az ellenőrzéskor 6,5 s-nál járt, hibakimenet nélkül.

### Hálómegtartás: nagy hálós korrekció és ellenőrzés

A v2 futás a 6,5 s-os elfogadott állapot után a nyolc EM/háló korrekciós
kísérlet kimerülése miatt leállt. A következő, nem stabilizált állapot nem
került a checkpointba. A korábbi hálómegtartás azonos cellaszámot és kis
csomópontmozgást igényelt; az egész/páros cellaszámra kerekítés kismértékben
változó kérését ezért nem tudta megfelelően kezelni.

A penetrációs mód most minden megtartandó cellára ellenőrzi az új monitor
`∫dr/h ≤ 1` feltételét, csak lebegőpontos kerekítési ráhagyással. A célméret
ugrásainak integrálját és az elosztott sorokat ugyanazon pontos, szakaszonként
állandó sűrűségdiagram adja. Az engedett cellaszámtöbblet legfeljebb két cella
a végső él minden konstans célméretű sávjára: ez a párosra kerekítés és a
kételemű minimum kombinatorikus kerete. A jelentősen túlsűrített meleg hálót
ez nem tartja meg. Fizikai anyagtörvény vagy reziduumtolerancia nem változott.

A `team36_front.py` és `test_penetration_mesh.py` kapta ezt a kiegészítést;
a dokumentációkban a tényleges szabály és a futási állapot frissült. Új
fájlmozgatás, fájltörlés, referenciaadat-frissítés nem történt.

Az eredeti 6,5 s-os checkpoint másolatából külön lefuttatott nagy hálós
újraindítási próba **7 s-ig sikeres**, a végleges pontos sűrűségdiagrammal is:

- EM DOF: **32585**, teljes billet P: **268622,75945 W**;
- EM: 3 Newton-lépés, reziduum **7,28835·10⁻¹¹**, Picard-visszaesés nélkül;
- hő: 2 Newton-lépés, reziduum **6,25691·10⁻⁹**;
- hőmérleg relatív hibája **6,63285·10⁻⁷**;
- konzervatív forrásátadás relatív hibája **8,67·10⁻¹⁶**, interfész-jump nulla.

A korábbi sűrűségdiagram-változat teljes köre 525/525 sikeres teszt,
190,56 s. A végleges diagram új méretugrás-tesztjével bővített teljes kör
eredménye és az új, végig ugyanazon monitorral készülő 80 s-os indítás
a következő záró bejegyzésben szerepel. A v2 6,5 s-os adatai érvényes
korábbi hálóval készült megoldások, de a végső reprodukálható referenciasor
a végleges monitorral 0 s-tól készül; az összehasonlító próbák megmaradnak.

## Végleges checkpoint és aktív 80 s-os referenciafutás

- Végleges forrás: **`c201d40`**, ág: `work/wp9-sparse-newton`.
- Teljes regresszió: **526/526 sikeres**, **168,65 s**; nulla skip/hiba,
  figyelmeztetések hibaként kezelve. Célzott sáv/remesh kör: **40/40**,
  40,76 s. `git diff --check` sikeres.
- A végleges sűrűségmegtartás nagy hálós, 6,5→7 s újraindítási próbája zöld;
  numerikus eredményei az előző bekezdésben szerepelnek.
- A teljes, végig azonos monitorral készülő futás **2026-10-21 14:59:11**
  helyi időben indult, Python PID **5312**.
- **Aktív kimenet:** `results/team36-a-newton-penetration-80s-dt0p5-v3/`.
  V1/V2 leállt próbák, a végleges futás értékeléséhez a v3 használandó.
- Paraméterek: cikk A/C=20, mindkét fizika Newton; 0..1 s között 0,2 s,
  utána 0,5 s, explicit cikkidőkkel; penetrációs monitor, 2δ hideg oldali
  mélység és további δ meleg oldali ráhagyás.
- Kezdeti hőmérséklet mindenütt friss 20 °C. A régi hideg A csak ellenőrzött
  mágneses kezdőbecslés; az új hálón tényleges Newton-megoldás készül.
- Ellenőrzött előrehaladás: **0,4 s**, **32405 EM DOF**, **194578,356 W**;
  a folyamat aktív, hibakimenet üres, munkahalmaz kb. **0,63 GB**
  (pillanatnyi érték, nem csúcs). A tízperces munkamenetbeli monitor aktív.

Reprodukáló indítás a Gmsh 4.14.1 SDK-val beállított Python-környezetben:

```text
python -u -m scikit_femm.benchmarks.team36_validation --method newton --refinement penetration --step 0.5 --cold-seed results/team36-a-adaptive1-80s-dt0p5 --output results/team36-a-newton-penetration-80s-dt0p5-v3
```

A teljes 80 s-os eredmény és automatikus plot/export még futási feladat.
A jelen jelentés végrehajtott solver-/rövid benchmark-/hálóellenőrzéseket
és az indítást igazolja, nem állítja a végső energia vagy a későbbi Curie-front
validációjának befejezését. Minden kódmódosítás a cél-tárolóban maradt;
új Python-csomag telepítése, referencia-tároló módosítása, forrásfájl törlése
vagy mozgatása nem történt. A részletes fájltáblázat a 33 érintett forrás-,
teszt- és dokumentációs útvonalat lefedi. Új munkacsomag nem indult.

## A v3 futás lezárása és új, robusztus sávszabály

A fent indított v3 futás 13,5 s-ig fogadott el állapotokat, majd a nyolcpróbás
hálókorrekciós kapunál megállt. Nem ért végig 80 s-ig. Az elfogadott prefix
ideje 681,80 s volt, a teljes sikertelen kísérlet kb. 13 perc 40 s.

A tulajdonos ezt követően maximális behatolási mélységre épülő, toleránsabb
szabályt kért. Az új `penetration-envelope` módnak nincs azonos időpontbeli
EM/háló hurka. Teljes regresszió: 534/534 sikeres, 228,11 s; a 14 s-os és
Curie-környéki nagy hálós próbák zöldek. A korábbi bejegyzések történetiek;
az új szabály és minden érintett fájl részletei:
[penetration-envelope-report.hu.md](penetration-envelope-report.hu.md).
