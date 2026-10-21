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
