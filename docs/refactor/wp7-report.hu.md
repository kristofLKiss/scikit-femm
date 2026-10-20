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
- Legutóbbi teljes készlet: **321 sikeres teszt, 87,94 s**, nulla kihagyás/hiba;
  a figyelmeztetések hibának számítottak.
- A cp-tábla pontos primitívje és az anyagábrák kis térerősségű interpolációja
  is szerepel ebben a teljes tesztkörben.
- Hideg állapotú hálóvizsgálat: radiális kétszerezés **−0,2105%**, axiális
  kétszerezés **−0,001614%**, levegő/tekercs finomítása **+0,4946%**
  indukált teljesítményváltozás. A névleges érték **180,729497 kW**.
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
| `scikit_femm/benchmarks/team36_plots.py` | Új, opcionális PNG/PDF export a referencia 1–9. ábráinak megfelelően, energia/residual és mentett futás visszatöltése. | Automatikus exportteszt; a végső fizikai ábrák a 70 s-os futás után készülnek. |
| `scikit_femm/benchmarks/team36_assessment.py` | Új cp-primitív, fizikai entalpia és diszkrét BE mérleg külön elszámolása, Curie-metszések, JSON és magyar értékelés. | Exportteszt és külön cp-analitika; a végső referencia-összehasonlítás még hátravan. |
| `scikit_femm/benchmarks/team36_study.py` | Új független háló/időlépés-vizsgálat; memóriakorlátos natív FE-interpoláció geometriai cellakereséssel. | Négy hideg háló és négy időlépés ténylegesen lefutott; komplex P2 polinomteszt. Forró frontvizsgálat még szükséges. |
| `scikit_femm/solvers/recycling.py` | Új opt-in GMRES régi LU előkondicionálóval, aktuális mátrixszal, residual-ellenőrzéssel és direkt visszaállással. | Valós/komplex rendszerek, változó mátrix, kényszerített frissítés, szingularitás. Új háló/DOF-rendezés után explicit invalidálás szükséges. |
| `scikit_femm/solvers/assembly.py` | Új opt-in elemintegrál-cache skalár P0 együtthatós meglévő formákhoz; támogatás hiányában eredeti összeállítás. | P1/P2/Q1/Q2, sík/tengelyszimmetrikus, teljes rendszer és új mesh; eltérés kerekítési szinten. Helyben módosított mesh után invalidálni kell. |
| `scikit_femm/mesh/gmsh_geometry.py` | Opcionális, ellenőrzött pontos külső téglalap; OCC bounding-box tolerancia ne ferdítse el a strukturált régiót. Az alapértelmezett út változatlan. | Hibás téglalapok korai elutasítása, új háló és teljes regresszió; csak téglalap határ megadása támogatott itt. |
| `tests/test_baseline.py` | A régi szkriptfogyasztó átállítása az új rövid SI forgatókönyvre, korábbi megfigyelések megőrzése és toleranciakonvergencia. | Teljes készletben sikeres; új geometria/peremmodell miatt az új szám nem azonos a régi esettel. |
| `tests/test_team36.py` | Új geometriai, anyag-, háló-, kapcsolási, solver-, restart-, analitikus és exportregressziók. | 36 új eset a 321-es teljes körben, mind sikeres; a teljes futás végén ismételt ellenőrzés szükséges. |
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
