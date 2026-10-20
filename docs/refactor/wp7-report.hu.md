# WP7 — TEAM36: megvalósítási és ellenőrzési jelentés

**Állapot: a kért 70 s-os számítás még fut. Ez részjelentés.**
Az elkészült kód és az eddig ténylegesen lefutott ellenőrzések szerepelnek itt;
a végső profil-összehasonlítás és futási eredmények a számítás után kerülnek be.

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

## Ténylegesen végrehajtott ellenőrzések

- WP7 előtti teljes tesztkészlet: **285 sikeres teszt, 16,76 s**.
- Legutóbbi teljes készlet: **322 sikeres teszt, 104,06 s**, nulla kihagyás/hiba;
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
  nem futtatja újra a finomabb hálón. A 62,5 s-os ellenőrzés is elő van készítve.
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
| `README.md` | WP7 CLI, restart, háló és kimenetek használati leírása. | A hivatkozott CLI/modulok automatizált tesztben szerepelnek; a teljes futás folyamatban. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | A monolit szkript vékony CLI belépési pont lett; az újrafelhasználható részek csomagmodulokba kerültek. | Import/CLI és rövid kapcsolt futás; a korábbi belső szkriptfüggvények helyett új API használatos. |
| `scikit_femm/benchmarks/team36_model.py` | Új paraméterezett geometria, üreges tekercsek, négy material-owned strukturált tartomány, termikus mesh-restrict, helyes tengelyszimmetrikus felületi modell, vektorizált eredeti mágneses anyagfüggvény. | Háló/címke/DOF, hengerfelületi analitika, skalár anyag-orákulum; a 700 °C-os adat eredeti bizonytalansága megmarad. |
| `scikit_femm/benchmarks/team36_run.py` | Új 171 állapotos léptetés, cellaszülő-alapú konzervatív hőátadás, szigorú residual, diagnosztika, atomikus restart, kizárólagos írózár és profilmentés. | Rövid futás/újraindítás, energiaátadás és zárolás; a 70 s-os végrehajtás még nem zárult le. |
| `scikit_femm/benchmarks/team36_solver.py` | Új, csak memóriamentes anyagokra engedett Anderson-gyorsítás a meglévő Picard-térképen, előírt DOF-ok és Picard-visszaállás. | Picarddal azonos gyök kis hálón, 1e-9 residual; ez nem jelent 1e-9 pontosságú teljes benchmarkot. |
| `scikit_femm/benchmarks/team36_plots.py` | Új, opcionális PNG/PDF export a referencia 1–9. ábráinak megfelelően, energia/residual és mentett futás visszatöltése; a B–H panelen külön nyers tábla és megőrzött Model A törvény. | Automatikus export- és görbeértékteszt; köztes háló/anyag/teljesítményábrák szemrevételezve; a végső fizikai ábrák a 70 s-os futás után készülnek. |
| `scikit_femm/benchmarks/team36_assessment.py` | Új cp-primitív, fizikai entalpia és diszkrét BE mérleg külön elszámolása, Curie-metszések, JSON és magyar értékelés. | Exportteszt és külön cp-analitika; a végső referencia-összehasonlítás még hátravan. |
| `scikit_femm/benchmarks/team36_study.py` | Új független háló/időlépés-vizsgálat; memóriakorlátos natív FE-interpoláció geometriai cellakereséssel. | Négy hideg háló, a 25 s-os forró állapot és négy időlépés ténylegesen lefutott; komplex P2 polinomteszt. A 62,5 s-os frontvizsgálat még hátravan. |
| `scikit_femm/solvers/recycling.py` | Új opt-in GMRES régi LU előkondicionálóval, aktuális mátrixszal, residual-ellenőrzéssel és direkt visszaállással. | Valós/komplex rendszerek, változó mátrix, kényszerített frissítés, szingularitás. Új háló/DOF-rendezés után explicit invalidálás szükséges. |
| `scikit_femm/solvers/assembly.py` | Új opt-in elemintegrál-cache skalár P0 együtthatós meglévő formákhoz; támogatás hiányában eredeti összeállítás. | P1/P2/Q1/Q2, sík/tengelyszimmetrikus, teljes rendszer és új mesh; eltérés kerekítési szinten. Helyben módosított mesh után invalidálni kell. |
| `scikit_femm/mesh/gmsh_geometry.py` | Opcionális, ellenőrzött pontos külső téglalap; OCC bounding-box tolerancia ne ferdítse el a strukturált régiót. Az alapértelmezett út változatlan. | Hibás téglalapok korai elutasítása, új háló és teljes regresszió; csak téglalap határ megadása támogatott itt. |
| `tests/test_baseline.py` | A régi szkriptfogyasztó átállítása az új rövid SI forgatókönyvre, korábbi megfigyelések megőrzése és toleranciakonvergencia. | Teljes készletben sikeres; új geometria/peremmodell miatt az új szám nem azonos a régi esettel. |
| `tests/test_team36.py` | Új geometriai, anyag-, háló-, kapcsolási, solver-, restart-, analitikus és exportregressziók. | 37 új eset a 322-es teljes körben, mind sikeres; a teljes futás végén ismételt ellenőrzés szükséges. |
| `docs/refactor/wp7-team36.md` | Új tervezési jegyzet: egyenletek, mértékegységek, eltérések a régi példától, cache-ek és referenciák. | Kódhoz és futási naplóhoz egyeztetve; végső mérési adatok még szükségesek. |
| `docs/refactor/architecture.md` | WP7 modulgráf, nyilvános forgatókönyv-API, cache-élettartam és felelősségek. | Importokkal/kóddal összevetve; adaptív hálókezelés nem része. |
| `docs/refactor/roadmap.md` | WP7 jóváhagyás és aktuális végrehajtási állapot; adaptív újrahálózás későbbre foglalása. | A korábbi történeti megjegyzéseket kiegészíti, nem írja át a régi elfogadási eredményeket. |
| `docs/refactor/baseline.md` | Tényleges háló- és időlépésvizsgálatok, új smoke toleranciatanulmány, változatlan referenciaadatok és korlátok. | A generált JSON/JUnit adatokhoz egyeztetve; teljes futás baseline még nincs kész. |
| `docs/refactor/audit.md` | WP7 besorolások és fogyasztók kiegészítése. | Az alábbi jelentéssel és Git-diffel egyeztetendő. |
| `docs/refactor/wp7-report.hu.md` | Ez a magyar, fájlonkénti és mérési részjelentés. | A futás befejezésekor lezárandó. |

## Korlátok és további lezárási feladatok

A teljes futás residualküszöbe **EM 1e-6, termikus 1e-8**. A residual skálázott
algebrai visszafelé hiba; a háló- és idődiszkretizáció hibáját nem méri.
A végső entalpiamérleg eltérhet a diszkrét BE tömegmátrixos mérlegtől a változó
cp végponti, elemenkénti kezelése miatt. Mindkettőt külön ki kell értékelni.

A referencia raszteres görbéi közelítő összehasonlításra alkalmasak. Model B
és C=100 csak anyaggörbe-illusztráció; külön ilyen tranziens nem futott.
FEMM bináris összehasonlítás nem történt. A referenciatárakhoz nem nyúltunk.
Nincs WP7 push; a helyi checkpointok és a végső teljes tesztkör még kiegészítendő.
