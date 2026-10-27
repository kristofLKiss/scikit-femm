# WP7 — TEAM36: megvalósítási és ellenőrzési jelentés

**Állapot: WP7 végrehajtva, lezáró ellenőrzések kész — 2026-10-21.**
A kért 0–70 s-os szimuláció, a két forró állapotú hálóellenőrzés és a végső
teljes tesztkör lefutott. A referencia szerinti mennyiségi egyezés részleges;
az eltéréseket és a vizsgálat korlátait az alábbi értékelés rögzíti.

## Modell és háló

A szimuláció a teljes rúd felét modellezi tengelyszimmetrikusan, középsíkbeli
szimmetriával. A jelentett teljesítmények és energiák a teljes rúdra vonatkoznak.
Model A, C=20 °C, Tc=770 °C; 3500 A RMS/menet, 2 kHz; SI egységek.
Az eredeti anyagtáblák, köztük a 700 °C-os **9,50·10⁻⁶ Ωm**, változatlanok.
A referencia energiaértéke **2,48·10⁷ J**; az integrálási időtartam nem egyértelmű.

A négy, azonos fizikai anyagot tartalmazó tartomány saját MeshPolicyt kap.
A külső 0,5 mm-es rétegben a radiális cellaméret legfeljebb **45,455 µm**,
a belső részen **250 µm**; z irányban a fő tartományban **4,995 mm**.
A véglapi 0,5 mm-es sáv külön finomított. A strukturált tartományok háromszög
elemekből állnak, P2 bázissal. Az elektromágneses rendszer **54 843**, a termikus
**53 613** szabadságfokú. A négy konform interfészen közösek a szabadságfokok.
Az átadott Joule-hő az eredeti cellaazonosság miatt konzervatív.

A háló a teljes tranziensen rögzített. Az adaptív újrahálózás a tulajdonos
kifejezett kérése alapján a következő munkacsomag feladata.

## A teljes futás eredménye

**171 mentett állapot, 170 elfogadott időlépés:** 0–10 s között 0,2 s,
10–70 s között 0,5 s. Minden teljesítmény és energia a teljes rúdra vonatkozik.

| Idő [s] | Indukált teljesítmény [kW] | Tengely, z=0 [°C] | Palást, z=0 [°C] | T=770 °C sugara, z=0 [mm] |
|---:|---:|---:|---:|---:|
| 0 | 180,7295 | 20 | 20 | nincs |
| 10 | 287,7669 | 73,7733 | 445,4950 | nincs |
| 12,5 | 309,8832 | 112,1275 | 532,5582 | nincs |
| 25 | 239,2940 | 342,9095 | 841,4765 | 26,5734 |
| 49,5 | 86,5757 | 640,0901 | 835,5626 | 20,7408 |
| 62,5 | 63,8922 | 707,7140 | 833,0082 | 16,6328 |
| 70 | 57,4681 | 729,1512 | 833,4259 | 13,7880 |

A teljesítmény maximuma **631,8678 kW, t=19 s**. A teljes termikus tartomány
legmagasabb mentett P2 csomóponti hőmérséklete **1075,4269 °C**, t=36 s,
r≈29,5682 mm, z≈424,575 mm helyen; 70 s-nál a tartomány maximuma
**958,0268 °C**. Ezek nem a referencia középsíkbeli mérőpontjai. A középsík
hőmérsékleteinek összevetése nem igazolja ezt az axiálisan távolabbi forró pontot.
A koordinátákat a P2 bázis DOF-helyei adják; a hőmérsékletvektor indexe
általában nem közvetlenül a háromszögháló csúcspontindexe.

### Összevetés a referencia ábráival

- A referencia 6. ábráján a C=20 modell csúcsa körülbelül **350 kW**,
  a C=100 modellé körülbelül **300 kW**. A számított C=20 csúcs a 350 kW-os
  közelítésnél körülbelül **81%-kal nagyobb**. A csúcs utáni csökkenő tendencia
  egyezik; a csúcs magassága és a korai melegedés eltér. A referenciáról olvasott
  értékek raszteres becslések, nem pontos regressziós célértékek.
- A referencia 7. ábráján **62,5 s-nál** a tengely kb. **717 °C**, a palást
  **823–825 °C**, a 770 °C-os metszés kb. **16 mm**. A számított értékek
  **707,71 °C / 833,01 °C / 16,63 mm**: a tengely kb. 9 K-kel hidegebb,
  a palást kb. 8–10 K-kel melegebb, a front helye közel van a rajzhoz.
- A tengely körüli relatív permeabilitás **335,46**, a referencia 7(a) ábráján
  kb. **550–560**. Ez számottevő eltérés. A számított permeabilitásprofilban
  helyi hullámosság is marad; a kis integrált teljesítményváltozás nem bizonyítja
  a pontonkénti B/μ mező konvergenciáját. A nyers tábla, a megőrzött kis
  térerősségű szabály és a cikkben tárgyalt más B–H-paraméterezés különbségét
  további anyagmodell-ellenőrzésben kell szétválasztani.
- A 700 °C-os régi ellenállásadat **9,50·10⁻⁶ Ωm**, az ebből adódó vezetőképesség
  **0,1053 MS/m**; a referencia sima vezetőképesség-görbéje ettől láthatóan eltér.
  A cikk nem közöl ellenállás-táblázatot. Ez a kiugrás a teljesítményeltérés
  lehetséges oka; az okságot módosított anyagadatú kontrollfutás nélkül nem
  állapítjuk meg. Ilyen kontrollfutás nem készült, az eredeti adatok változatlanok.
- A **12,686659 MJ** számított 70 s-os energia a tényleges, laggelt hőforrás
  integrálja. A referencia **24,8 MJ** értékének integrálási időtartama nem
  egyértelmű, ezért ehhez nem közlünk azonos intervallumot feltételező hibaszázalékot.

### Energia- és konvergenciamérleg

| Mennyiség | Mért érték |
|---|---:|
| Rúd tömege | 22,1953521 kg |
| Indukált energia, 0–70 s | 12,6866590 MJ |
| Nettó kifelé átadott felületi hő | 0,7524867 MJ |
| Diszkrét BE hőtárolás | 11,9338797 MJ |
| cp-integrálból számított fizikai entalpianövekedés | 11,8903227 MJ |
| Integrált diszkrét energiamérleg relatív hibája | 2,3062·10⁻⁵ = 0,002306% |
| Fizikai entalpiamérleg relatív eltérése | 0,00345635 = 0,345635% |
| Legnagyobb lépésenkénti diszkrét mérleghiba | 9,0568·10⁻⁵ |
| Maximális mágneses residual | 9,9988·10⁻⁷ |
| Maximális termikus residual | 9,9412·10⁻⁹ |
| Maximális konzervatív hőátadási relatív hiba | 2,9105·10⁻¹⁶ |
| Maximális konform interfész ugrás L2-norma | 1,6167·10⁻¹⁹ |

A residual skálázott algebrai visszafelé hiba. A fizikai entalpia és a
diszkrét hőtárolás különbsége megmarad a változó cp végponti, elemenkénti
BE-kezelésével; a megőrzött egyenleteket nem igazítottuk utólag az energiamérleghez.

### Kimenetek és teljesítményadatok

A helyi `results/wp7-team36-70s/` könyvtárban megvan a teljes hőmérséklet-előzmény,
a restart, a CSV diagnosztika, hét darab 601 pontos profil, a kiválasztott
komplex mágneses mezők, valamint a referencia 1–9. ábráinak és az energia/residual
ábrának **20 PNG/PDF fájlja**. A 6., 7. és 9. végső ábra szemrevételezve.
Az `artifact_validation.json` ellenőrzése a determinisztikus mesh-fingerprintet,
a 171×53613 véges termikus mezőt, a laggelt energiasor újraszámítását, tíz NPZ
ZIP/CRC-integritását, hét profilt és mind a húsz ábrát sikeresen ellenőrizte.
A tényleges termikus forrás és az előző EM-teljesítmény közti legnagyobb relatív
eltérés 4,50·10⁻¹¹; ez a megőrzött termikus r+1e-12 regularizációt is tartalmazza.

A rögzített futási időszámláló **11431,47 s ≈ 3 óra 10 perc**; ez nem a teljes
fejlesztési kampány ideje. Újraindítások, párhuzamos vizsgálatok és gépoldali
időzítési szünetek miatt nem kontrollált teljesítményteszt. Az állapotonkénti
EM-idők mediánja **35,64 s**, a termikus lépéseké **7,26 s**. Mind a 171 EM
állapot Andersonnal konvergált, Picard-visszaállás nélkül; az iterációszám
minimum/medián/maximum **21 / 26 / 67**, összesen **5617 összeállítás**.
A legutóbbi újraindítás óta az EM/termikus LU-faktorizálások száma **965 / 2**,
a GMRES-iterációké **76278 / 16991**. Ezek az utolsó folyamat számlálói.
31 s-nál a megfigyelt munkakészlet kb. **698 MB** volt; teljes futásra vonatkozó
memóriacsúcsot nem rögzítettünk.

## Ténylegesen végrehajtott ellenőrzések

- WP7 előtti teljes tesztkészlet: **285 sikeres teszt, 16,76 s**.
- Lezáró teljes készlet: **322 sikeres teszt, 96,89 s**, nulla kihagyás/hiba;
  a figyelmeztetések hibának számítottak.
- A cp-tábla pontos primitívje és az anyagábrák kis térerősségű interpolációja
  is szerepel ebben a teljes tesztkörben.
- Az egyenletes hőmérsékletű henger mesterséges analitikus elszámolási esetén
  a fizikai entalpia és a tömeg relatív eltérése **2·10⁻¹⁴ alatti**.
- Hideg állapotú hálóvizsgálat: radiális kétszerezés **−0,2105%**, axiális
  kétszerezés **−0,001614%**, levegő/tekercs finomítása **+0,4946%**
  indukált teljesítményváltozás. A névleges érték **180,729497 kW**.
- A **25 s-os forró állapotban**, rögzített hőmérsékletmező mellett a finomabb
  sugárirányú háló **239291,8811 W**, a névleges **239293,9901 W** eredményt
  adott: **−0,0008813%** eltérés. A residual **8,2618·10⁻⁷**, 33 Anderson-lépés;
  a mágneses megoldás **303,60 s**, az egész ellenőrzés **322,72 s** volt.
  Ez az ellenőrzés a mágneses térbeli érzékenységet méri, a termikus előzményt
  nem futtatja újra a finomabb hálón.
- A **62,5 s-os forró állapotban** a névleges teljesítmény **63892,1862 W**,
  a finomabb radiális hálón **63906,4322 W**: **+0,022297%** eltérés.
  A residual **8,7479·10⁻⁷**, 38 Anderson-lépés, teljes idő **161,37 s**.
- Rövid időlépésvizsgálat 0,4 s-ig, dt=0,2/0,1/0,05/0,025 s: az egymás utáni
  felületi hőmérsékletkülönbségek **2,64275 / 1,41862 / 0,732356 K**;
  ez elsőrendű konvergenciával konzisztens. A maximális diszkrét lépésmérleg-hiba
  **2,98·10⁻⁸**. Ez nem igazolja a teljes 70 s-os futás időlépés-függetlenségét.
- A gyorsított mágneses anyagkiértékelés az eredeti skalár megvalósítással,
  az elemmátrix-cache az eredeti összeállítással, az Anderson-gyorsítás pedig
  a konvergált Picard-megoldással került összehasonlításra.
- Ellenőrizve a geometria, fizikai címkék, cellaméretek, közös DOF-ok,
  analitikus hengerfelületi hőveszteség, komplex lineáris megoldás, újraindítás,
  kizárólagos kimeneti zárolás és a referencia-ábrák exportja.

A lezáró parancs a dokumentált Python/Gmsh/meshio környezetben:

```powershell
python -m pytest -q -W error -o junit_family=xunit1 --junitxml=.wp4tmp/wp7-final.xml
```

### Fejlesztés közbeni tesztnapló

A hibás körök is a végrehajtás részei; az alábbiak nem sikeresnek átnevezett
futások. Az XML fájlok helyben, a figyelmen kívül hagyott `.wp4tmp/` alatt vannak.

| Kör / fájlnév előtagja: `wp7-` | Tényleges eredmény | Következtetés vagy javítás |
|---|---|---|
| `before.xml` | 285 sikeres, 16,76 s | Kiinduló regresszió. |
| `tests-1.xml` | 6 hibás, 4 sikeres | A trace-mátrix szerkezeti nullái kerekítési szinten eltérhetnek; a sugárzási modell 0D ndarray-t nem fogadott el; a 0,3-as Picard-relaxáció nem konvergált. |
| `tests-2.xml` | 3 hibás, 6 sikeres, 1 kiválasztásból kihagyva | Az analitikus hengerfelületi várható értékből hiányzott a megőrzött r+1e-12 regularizáció. Az egyenletek módosítása helyett ezt levezettük. |
| `tests-3.xml` | 10 sikeres, 20,95 s | A célzott javítások után. |
| `focused.xml` | 15 sikeres, 1 tesztkörnyezet-hiba | A JUnit xunit2 nem támogatja figyelmeztetés nélkül a meglévő record_property használatát; xunit1-re állított parancs szükséges. |
| `focused-2.xml` | 18 sikeres, 61,55 s | A numerikus tulajdonságokat rögzítő JUnit-kimenettel. |
| `full.xml` | 297 sikeres, 62,72 s | Teljes regresszió. |
| `recycling.xml` | 1 hibás, 15 sikeres | Egy közel nulla komponens eltérése a túl laza belső toleranciát jelezte. |
| `recycling-2.xml` | 4 sikeres, 12 kiválasztásból kihagyva | A belső lineáris tolerancia 1e-12; az elfogadás továbbra is az aktuális rendszer residualján alapul. |
| `full-2.xml` | 301 sikeres, 81,59 s | Teljes regresszió. |
| `full-3.xml` | 305 sikeres, 110,59 s | A később elvetett Basis-cache kísérlet állapota; nem a végső kód tesztszáma. |
| `elemental.xml` | 13 hibás, 14 sikeres | Az installed scikit-fem 11-ben nincs a frissebb referenciaforrás elemental API-ja; a 11-es nyilvános coo_data API használatára javítva. |
| `elemental-2.xml` | 27 sikeres, 54,26 s | Eredeti és cache-elt összeállítás összehasonlítása. |
| `full-4.xml` | 312 sikeres, 83,85 s | Teljes regresszió. |
| `full-5.xml` | 318 sikeres, 105,30 s | További forgatókönyv/érvénytelen bemenet ellenőrzések. |
| `full-6.xml` | 319 sikeres, 95,65 s | Memóriakorlátos natív FE-interpolációval. |
| `full-7.xml` | 320 sikeres, 90,89 s | A cp-primitív analitikus tesztjével. |
| `full-8.xml` | 321 sikeres, 87,94 s | Az anyagábrák kis térerősségű szabályának tesztjével. |
| `full-9.xml` | 322 sikeres, 92,20 s | A teljes henger fizikai entalpiájának analitikus tesztjével és a becsült referenciaértékek megjelölésével. |
| `full-10.xml` | 322 sikeres, 104,06 s | A referencia szerinti cp/k/sigma/B–H ábrával; a nyers tábla és a tényleges Model A törvény külön jelölve. |
| `final.xml` | 322 sikeres, 96,89 s | A 70 s-os futás és a két forró hálóvizsgálat utáni teljes regresszió, nulla figyelmeztetés/hiba/kihagyás. |

A végső teljes köröknél a figyelmeztetések hibának számítottak. A futási idők
párhuzamos benchmarkterhelést is tartalmaznak, ezért nem kontrollált
teljesítmény-összehasonlítások. A kiválasztásból kihagyott esetek szándékos
`-k` szűrést jelentenek; a teljes körökben nulla kihagyás volt.

A független hálóvizsgálat első próbája a scikit-fem natív pontkeresőjének
pontonkénti/jelöltcellánkénti munkatömbje miatt 43,9 GiB foglalást kért és
nem futott végig. A darabolás után egy perempontra a nagyon szigorú natív
barycentrikus tolerancia miatt hibával állt le. Az eredeti háromszög-cellák
geometriai keresése és a natív FE-alakfüggvények darabolt kiértékelése után
mind a négy hideg vizsgálat lefutott. A fő tranziens e diagnosztikai hibáktól
függetlenül futott tovább; legközelebbi-szomszédos fizikai átadás nem került be.

## Fájlonkénti változásjegyzék

Az alábbi lista a WP6 `814cc52` állapotához viszonyít. Az újraépített régi
példaszkript korábbi teljes implementációja Gitből visszaállítható.
Önálló fájláthelyezés vagy teljes fájltörlés nem történt.

| Fájl | Pontos változás és indok | Végrehajtott ellenőrzés / fennmaradó korlát |
|---|---|---|
| `.gitignore` | A generált `results/` könyvtár kizárása; futási adatok ne kerüljenek Gitbe. | Git állapot; az eredményeket helyben kell megőrizni. |
| `README.md` | WP7 CLI, restart, háló és kimenetek használati leírása. | A hivatkozott CLI/modulok automatizált tesztben és a teljes 70 s-os futásban ellenőrizve. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | A monolit szkript vékony CLI belépési pont lett; az újrafelhasználható részek csomagmodulokba kerültek. | Import/CLI és rövid kapcsolt futás; a korábbi belső szkriptfüggvények helyett új API használatos. |
| `scikit_femm/benchmarks/team36_model.py` | Új paraméterezett geometria, üreges tekercsek, négy material-owned strukturált tartomány, termikus mesh-restrict, helyes tengelyszimmetrikus felületi modell, vektorizált eredeti mágneses anyagfüggvény. | Háló/címke/DOF, hengerfelületi analitika, skalár anyag-orákulum; a 700 °C-os adat eredeti bizonytalansága megmarad. |
| `scikit_femm/benchmarks/team36_run.py` | Új 171 állapotos léptetés, cellaszülő-alapú konzervatív hőátadás, szigorú residual, diagnosztika, atomikus restart, kizárólagos írózár és profilmentés. | Rövid futás/újraindítás, energiaátadás, zárolás és 171 állapotos teljes futás ellenőrizve. Teljes időlépés-konvergencia nem igazolt. |
| `scikit_femm/benchmarks/team36_solver.py` | Új, csak memóriamentes anyagokra engedett Anderson-gyorsítás a meglévő Picard-térképen, előírt DOF-ok és Picard-visszaállás. | Picarddal azonos gyök kis hálón, 1e-9 residual; ez nem jelent 1e-9 pontosságú teljes benchmarkot. |
| `scikit_femm/benchmarks/team36_plots.py` | Új, opcionális PNG/PDF export a referencia 1–9. ábráinak megfelelően, energia/residual és mentett futás visszatöltése; a B–H panelen külön nyers tábla és megőrzött Model A törvény. | Export- és görbeértékteszt, húsz végső fájl ellenőrizve; anyag/háló és végső 6/7/9 ábrák szemrevételezve. A görbék nem minden mennyiségben egyeznek a referenciával. |
| `scikit_femm/benchmarks/team36_assessment.py` | Új cp-primitív, fizikai entalpia és diszkrét BE mérleg külön elszámolása, Curie-metszések, JSON és magyar értékelés. | Export, cp-analitika és analitikus hengerentalpia teszt; teljes futás elszámolása ellenőrizve. A referenciaértékek egy része raszteres becslés. |
| `scikit_femm/benchmarks/team36_study.py` | Új független háló/időlépés-vizsgálat; memóriakorlátos natív FE-interpoláció geometriai cellakereséssel. | Négy hideg háló, a 25/62,5 s-os forró állapot és négy időlépés ténylegesen lefutott; komplex P2 polinomteszt. A lokális permeabilitáshullámosság konvergenciája és a teljes termikus hálókonvergencia nem igazolt. |
| `scikit_femm/solvers/recycling.py` | Új opt-in GMRES régi LU előkondicionálóval, aktuális mátrixszal, residual-ellenőrzéssel és direkt visszaállással. | Valós/komplex rendszerek, változó mátrix, kényszerített frissítés, szingularitás. Új háló/DOF-rendezés után explicit invalidálás szükséges. |
| `scikit_femm/solvers/assembly.py` | Új opt-in elemintegrál-cache skalár P0 együtthatós meglévő formákhoz; támogatás hiányában eredeti összeállítás. | P1/P2/Q1/Q2, sík/tengelyszimmetrikus, teljes rendszer és új mesh; eltérés kerekítési szinten. Helyben módosított mesh után invalidálni kell. |
| `scikit_femm/mesh/gmsh_geometry.py` | Opcionális, ellenőrzött pontos külső téglalap; OCC bounding-box tolerancia ne ferdítse el a strukturált régiót. Az alapértelmezett út változatlan. | Hibás téglalapok korai elutasítása, új háló és teljes regresszió; csak téglalap határ megadása támogatott itt. |
| `tests/test_baseline.py` | A régi szkriptfogyasztó átállítása az új rövid SI forgatókönyvre, korábbi megfigyelések megőrzése és toleranciakonvergencia. | Teljes készletben sikeres; új geometria/peremmodell miatt az új szám nem azonos a régi esettel. |
| `tests/test_team36.py` | Új geometriai, anyag-, háló-, kapcsolási, solver-, restart-, analitikus és exportregressziók. | 37 új eset a 322-es lezáró teljes körben, mind sikeres. A többórás referenciafutás külön végrehajtott validáció. |
| `docs/refactor/wp7-team36.md` | Új tervezési jegyzet: egyenletek, mértékegységek, eltérések a régi példától, cache-ek, referenciák és teljes végrehajtási állapot. | Kódhoz, tesztekhez és végső futási naplóhoz egyeztetve; a megmaradt fizikai/numerikus korlátok felsorolva. |
| `docs/refactor/architecture.md` | WP7 modulgráf, nyilvános forgatókönyv-API, cache-élettartam és felelősségek. | Importokkal/kóddal összevetve; adaptív hálókezelés nem része. |
| `docs/refactor/roadmap.md` | WP7 jóváhagyás és aktuális végrehajtási állapot; adaptív újrahálózás későbbre foglalása. | A korábbi történeti megjegyzéseket kiegészíti, nem írja át a régi elfogadási eredményeket. |
| `docs/refactor/baseline.md` | Tényleges háló- és időlépésvizsgálatok, új smoke toleranciatanulmány, teljes 70 s-os megfigyelések, változatlan referenciaadatok és korlátok. | Generált JSON/CSV/JUnit és önálló integritásellenőrzés alapján; régi megfigyelések megőrizve. |
| `docs/refactor/audit.md` | WP7 besorolások, fogyasztók és lezáró validáció kiegészítése. | Ezzel a jelentéssel és a WP6-hoz viszonyított Git-diffel egyeztetve. |
| `docs/refactor/wp7-report.hu.md` | Ez a magyar, fájlonkénti és mérési zárójelentés. | A végső teszt-, integritás- és mérési eredmények alapján lezárva. |

## Korlátok és munkacsomaghatár

A teljes futás residualküszöbe **EM 1e-6, termikus 1e-8**. A residual skálázott
algebrai visszafelé hiba; a háló- és idődiszkretizáció hibáját nem méri.
A fizikai entalpiamérleg és a diszkrét BE tömegmátrixos mérleg mért eltérése
fent szerepel. Teljes 70 s-os időlépés-konvergenciát, a forró pont helyi
konvergenciáját és az összes pontbeli permeabilitásérték hálófüggetlenségét
nem igazoltuk. A benchmark mennyiségi egyezése az anyagadatok és anyagmodellek
további, elkülönített ellenőrzését igényli.

A referencia raszteres görbéi közelítő összehasonlításra alkalmasak. Model B
és C=100 csak anyaggörbe-illusztráció; külön ilyen tranziens nem futott.
FEMM bináris összehasonlítás nem történt. A referenciatárakhoz nem nyúltunk.
Helyi checkpointok: `3b83e8f`, `ec23d6e`, `4cf5a87`, `60d29e6`, `1a68bf3`,
majd a lezáró dokumentációs commit. Nincs WP7 push. A generált eredmények,
vizsgálati segédprogramok és cache-ek figyelmen kívül hagyott helyi fájlok.
A felhasználó saját Markdown/ábra könyvtára nem lett módosítva vagy commitolva.
Az adaptív újrahálózás és a következő WP nem indult el.
