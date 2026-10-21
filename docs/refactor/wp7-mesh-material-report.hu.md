# WP7 kiegészítés — halo, négyszögháló és cikkalapú anyagmodellek

**Végrehajtva: 2026-10-21.** Kiindulópont: `0dfe84b`; ág:
`work/wp7-mesh-material-review`. A korábbi 70 s-os futás és anyagadatai megmaradtak.
Az adaptív újrahálózás és a következő WP nem indult el; push nem történt.

## 1. A halo hibája és a javítás

Három külön problémát választottunk szét:

1. A régi távolságmező alapértelmezett távoli célmérete SI modellben **10 m**
   volt, ami milliméteres átmeneti szélességnél túl nagy méretnövekedést okozott.
2. A `CharacteristicLengthMin=0.01*unit` a `MeshSizeMin` szinonimája. SI-ben ez
   **10 mm-es minimumot** állított be, elnyomva a finom háttérmezőt.
3. Az állandó anyagon belüli célméret nem külön, pontos tartománykorlátozásként
   szerepelt. Az új út ezt Gmsh `Restrict` mezővel biztosítja.

Az új, anyaghoz tartozó `GradedMeshPolicy` kívül
**h(d)=min(h_far, h_edge+growth_rate·d)** méretmezőt kér. A `growth_rate=0.3`
például 10 mm távolságon 3 mm-rel növeli a célméretet. A távoli plafon a tényleges
anyagméretek maximuma, itt **15 mm**. A globális minimum ebben az útban nulla,
a pozitív méreteket a policy-k adják. A strukturált határél célmérete a már
egyeztetett él menti osztás átlagából származik. A két strukturált régió közötti
belső élek nem sugároznak fiktív finomítást a levegőbe.

A régi `ConstantMeshPolicy` és méretezési út megmaradt a baseline és a kontrollok
visszaállíthatóságához. Az új halo általános, explicit bekapcsolható képesség;
a TEAM36 példa alapértelmezése már ezt választja.

### Tényleges teljes méretű hálóminőség a levegőben

| Mennyiség | Régi háromszög | Gradált háromszög | Gradált négyszög |
|---|---:|---:|---:|
| Teljes EM cellaszám | 27294 | 34479 | 17455 |
| EM szabadságfok | 54843 | 69286 | 70151 |
| Levegő cellaszáma | 563 | 6385 | 3135 |
| Legkisebb szög | 0,1854° | 18,0763° | 24,7345° |
| Legkisebb szög 5. percentilise | 0,6865° | 42,2786° | 48,2481° |
| Maximum csúcsvalencia | 77 | 9 | 7 |
| Szomszédos cellák sqrt(terület)-arányának maximuma | 31,3030 | 1,8332 | 3,8637 |
| Minimum előjeles skálázott sarok-Jacobi | 0,003236 | 0,310283 | 0,295508 |

A `results/wp7-review/mesh/mesh_comparison.png` és PDF-változata a teljes tartományt
és a billet vége körüli átmenetet is mutatja. A legyezősödés jelentősen csökkent.
A levegő négyszögei továbbra is torzulhatnak; a derékszögű téglalapgarancia a
billetre vonatkozik. A mért összes cella konvex, nem degenerált.

## 2. Valódi téglalapok és az eredeti háromszögek numerikája

A billet négy transfinite tartománya most közvetlenül **négyszögelem** lehet.
A levegő és a tekercs Gmsh teljes négyszög-rekombinációt kap; az import ténylegesen
homogén `MeshQuad`, natív `ElementQuad2` bázissal. A vegyes háromszög/négyszög
csendes átalakítása nem került be. A teljes téglalapos úthoz páros szegmensszámokat
kérünk, ezért az aktuális osztások kissé eltérhetnek a korábbi kerekítéstől.

A billet sarokszögei **90°**, skálázott sarok-Jacobija **1**. Az oldalarány viszont
a magban kb. **20**, a shellben kb. **120** marad: az anizotrópia és a kondicionálás
kérdését a téglalap önmagában nem oldja meg. Az eredeti, átlóval felezett
téglalapoknak kicsi a minimumszöge, de a maximumszögük 90°; ebből önmagában nem
következik hibás megoldás.

### Analitikus vékony réteg, azonos koordinátaosztások

u=exp(-x/δ)·cos(2πy/L), δ=0,2 mm, szélesség=0,5 mm, L=50 mm.
A forrás -Δu analitikus, a teljes peremen az egzakt érték van előírva.
Az első háló 11×10 téglalapból áll, oldalaránya kb. 110; a P2 változat ezeket
két háromszögre bontja. Mindkét módszer négy egymást követő finomításon konvergált.

| Finomítás | P2 háromszög relatív L2 | Q2 négyszög relatív L2 | P2 relatív H1 | Q2 relatív H1 |
|---:|---:|---:|---:|---:|
| 1 | 0,00441367 | 0,00146307 | 0,0184423 | 0,00240356 |
| 2 | 0,000934425 | 0,000179724 | 0,00462171 | 0,000520648 |
| 4 | 0,000180218 | 0,0000223372 | 0,00117177 | 0,000124455 |
| 8 | 0,0000249735 | 0,00000278933 | 0,000300896 | 0,0000307430 |

A legfinomabb összevetésen Q2 kb. **9-szer kisebb L2**, **9,8-szor kisebb H1**
hibát adott. A durva, Dirichlet-redukált mátrix 2-normás kondíciószáma viszont
P2-nél **385,30**, Q2-nél **908,53** volt. Ezek az adott analitikus feladat mérései;
nem általános pontossági vagy kondicionálási garanciák minden mezőre.

A négyszöges interfészellenőrzésnél a térfogati Newton-inverz leképezés kb. 1e-12
nyomhibát okozott a nyújtott cellákon. A konform értéknyomot ezért a közös egyenes
él **pontos referencia-paraméterezéséből** számítjuk. A tolerancia változatlan;
sem csatolóegyenlet, sem új szabadságfok nem került be. A térfogati gyenge alakok
és a gradiensmértékek változatlanok, a korábbi interfésztesztek is sikeresek.

## 3. A cikkből származó új anyagmodellek

Az osztályok a **`scikit_femm/benchmarks/team36_model.py` TEAM36-problémaleírásban**
vannak, a példaszkript innen importálja őket. A generikus mágneses/termikus
anyagmodellkönyvtárba új TEAM36-specifikus osztály nem került.

- `Team36PaperModelA`: a cikk (1)–(3) egyenlete, C=20 vagy 100 °C; a (3) szerinti
  B–H közelítés paraméterei μ_initial=600, Bs=2,05 T, a=0,5, Tc=770 °C.
- `Team36PaperModelB`: a (4) egyenlet, α=6 vagy 16, ugyanazzal a szobahőmérsékleti
  görbével; Tc fölött a ferromágneses járulék nulla.
- `Team36PaperThermalModel` és `paper_conductivity`: a 2. ábra független,
  dokumentált digitalizálása alapján k(T), cp(T), σ(T); ρ=7850 kg/m³.

A mágneses inverzió monoton, az előre számolt egyenlettel és független Brent-gyökkel
ellenőrzött. A (3) egyenletet kis H-nál kivonási pontatlanságot elkerülő alakban
értékeljük. A Kelvin/Celsius átváltás és a Curie-csatlakozás külön tesztet kapott.
A nyomtatott (1) egyenlet +1 tagját megtartjuk: C=20 esetén a hideg kis-H határ
**601**, a B modellben közel **600**. A régi táblázatos úté **351**.

**717 °C-on, H→0 esetén az új A/C20 modell μᵣ=558,609**, közel a referencia
7(a) ábráján látható 550–560 tartományhoz. Ez a hideg/kis-H eltérés anyagmodellbeli
eredetét alátámasztja. A tényleges pontbeli érték H-tól és T-től is függ.

A k/cp/σ adatok a cikkben görbeként szerepelnek, nem pontos táblázatként.
A `team36_paper_data.py` tárolja a forráskép SHA-256 azonosítóját, a pixelkalibrációt
és a mintapontokat. Két pixel olvasási skálája kb. 6 °C, 9 J/(kg K),
0,16 W/(m K), 0,037 MS/m; ehhez interpolációs és forrásábra-bizonytalanság is járul.
A 0–1200 °C tartományon kívül nincs hallgatólagos extrapoláció. A forráskép
változatlanságát a kiegészítő ellenőrzés igazolta.

A régi 700 °C-os 9,50e-6 Ωm adat érintetlen. A régi σ≈0,1053 MS/m mellett
a digitalizált görbe **σ≈0,9907 MS/m** értéket ad. A választást a futási paraméter
és a restart metaadata külön rögzíti. RMS exp(+jωt) és a korábbi A_phi gyenge
alak maradt; a cikkben említett, de itt egyértelműen nem megadott harmonikus
energiaekvivalens B–H-transzformációt nem találtuk ki.

## 4. Elkülönített anyag- és hálókontrollok

Az elfogadott futás **változatlan mentett hőmérsékletmezőiből** indítottunk független
EM-feladatokat. Ezek közepes diagnosztikai hálók; az abszolút értékek nem a teljes
finom háló új baseline-jai. A mágneses és σ-cserét vizsgáló három esetben a
négyszögháló pontjai, cellái és T-vektorai bitazonosak voltak. Ezt külön ellenőriztük.

| Kontroll | P a hideg állapotban [kW] | P a régi 19 s-os T-mezőn [kW] | P a régi 62,5 s-os T-mezőn [kW] |
|---|---:|---:|---:|
| Régi háló és anyag | 190,909 | 633,271 | 65,012 |
| Csak új halo | 191,251 | 635,193 | 65,329 |
| Új halo és Q2 | 198,544 | 636,107 | 65,048 |
| Új A mágneses törvény, régi transzport | 203,675 | 659,034 | 64,869 |
| Új A és cikkből vett transzport | 203,777 | 353,373 | 63,620 |
| Új B/α6 és cikkből vett transzport | 202,412 | 248,971 | 61,941 |

**Azonos hálón és azonos 19 s-os T-mezőn a vezetőképesség cseréje 659,034 →
353,373 kW, azaz −46,38% változást okozott.** Hidegen ez +0,0500%, 62,5 s-nál
−1,925% volt. Ez közvetlen bizonyíték a vezetőképesség jelentős hatására a régi
csúcs körüli állapotban. Az új önkonzisztens tranziens csúcsidejét és csúcsmagasságát
ez a statikus kontroll nem határozza meg. A hálójavítás önmagában a 19 s-os
teljesítménycsúcsot nem tüntette el.

A 19 s-os EM-mező korábban nem volt külön elmentve. A teljes T-előzményből a
pontos 19 s-os T-t vettük, A kezdőbecslése a legközelebbi, 25 s-os mentésből jött.
A kezdőbecslés nem helyettesíti a kért állapot megoldását: mind a 18 kontroll
az aktuális eredeti residualkapun konvergált (≤1e-6).

### Teljes felbontású új A/Q2 rövid kapcsolt futás

A teljes 20 menetes geometriával, 70151 EM DOF-fal 0–0,2 s-ig is lefutott az új
összeállítás: kezdeti teljesítmény **185,8202 kW**, 0,2 s-nál **191,2984 kW**;
középsíkbeli palást **48,4441 °C**, tengely **20,000002 °C**. Az indukált energia
**37164,04 J**. EM/termikus maximumresidual **7,604e-7 / 2,926e-9**,
a hőátadás relatív hibája **1,98e-15**, a diszkrét hőmérlegé **1,72e-5**.
A teljes felbontású hideg eredmény és a közepes háló kb. 9,7%-os eltérése jelzi,
hogy a közepes háló hideg abszolút teljesítményét nem szabad finom-háló értéknek
tekinteni. A diagnosztika ezt nem korrigálta utólag.

A futási idő **321,75 s** volt; a hideg EM állapot 48 iteráció/255,7 s, a következő
22 iteráció/kb. 40 s. Párhuzamos munkaterhelés mellett mért értékek, nem kontrollált
sebességmérés. A megfigyelt munkakészlet kb. 1,1–1,24 GB. Az új anyagokkal új
70 s-os önkonzisztens tranziens **nem futott** ebben a kiegészítésben.

## 5. Tesztek és reprodukálás

- Első új célzott kör: **1 hibás, 17 sikeres, 11,28 s**. A P2 rétegteszt első két
  hálója még nem teljesítette a várt egymás utáni L2-csökkenést. A küszöb lazítása
  helyett négy finomítást futtattunk; a legutóbbi két háló már teljesítette ugyanazt
  a követelményt. Külön két rétegteszt: **2 sikeres, 2,09 s**.
- Köztes teljes kör: **342 sikeres, 112,93 s**.
- Az új globális minimumjavítás és diagnosztika után célzott kör:
  **22 sikeres, 37,45 s**; teljes kör: **344 sikeres, 136,63 s**.
- Lezáró kör: **345 sikeres, 140,51 s**, nulla figyelmeztetés/kihagyás/hiba,
  `-W error -o junit_family=xunit1` mellett. A 322 korábbi eset megmaradt.
- A teljes méretű háló-összevetés, 18 független statikus kontroll, forráskép-hash,
  kontrollhálók/T-vektorok azonossága és a teljes felbontású rövid futás is ténylegesen
  végrehajtott ellenőrzés. A két cikkmodell kis hálós kapcsolt és exporttesztet kapott.

```powershell
python -m pytest -q -W error -o junit_family=xunit1 --junitxml=.wp4tmp/wp7-review-final.xml
python -m scikit_femm.benchmarks.team36_review mesh
python -m scikit_femm.benchmarks.team36_review materials
python -m scikit_femm.benchmarks.team36_review frozen --state 19
python -m scikit_femm.benchmarks.team36_run --end .2 --material paper-a --properties paper --mesh quad --sizing graded --output results/wp7-review/full-paper-A-0p2s --plots
```

Az utolsó parancs ismételt futtatásához új kimeneti könyvtár vagy `--resume` kell.
A környezet továbbra is Python 3.12.2, Gmsh API/DLL 4.14.1, scikit-fem 11.0.0,
NumPy 2.3.4, SciPy 1.16.2, meshio 5.3.5, Matplotlib 3.10.7; új függőséget nem
telepítettünk. A kész ábrák/JSON/mezők `results/wp7-review/` alatt helyiek, Gitből
kizártak. A korábbi 70 s-os baseline nem lett új anyagokra átnevezve.

## 6. Fájlonkénti változásjegyzék

A lista a `0dfe84b` állapothoz viszonyít. Fájlmozgatás vagy törlés nem történt.

| Fájl | Változás, indok | Ellenőrzés és megmaradt korlát |
|---|---|---|
| `scikit_femm/materials/mesh_policy.py` | Új GradedMeshPolicy és opcionális validált growth_rate, a meglévő API megőrzésével. | Mértékegység-skálázás, hibás növekedés, teljes regresszió; erős nemegyenletes transfinite eloszlás külön validációt igényel. |
| `scikit_femm/materials/__init__.py` | Új policy nyilvános exportja. | Import- és teljes tesztkör. |
| `scikit_femm/mesh/graded.py` | Új Restrict/Distance/MathEval mezők, tényleges célméretplafon és egyeztetett élátlagok. | Policy- és generált hálóteszt, teljes hálóminőségi mérés; egyenletes transfinite éllel validált. |
| `scikit_femm/mesh/unstructured.py` | Új méretezési út, 10 mm-es alias minimum feloldása, explicit homogén quad kérés és Gmsh 8/3 opciók. | Tri/quad import, konvexitás, tagság, kapcsolt tesztek; vegyes elemtípus továbbra is hibával leáll. |
| `scikit_femm/mesh/transfinite.py` | Egyeztetett élcsomópontszámok és strukturált felületek átadása a halo számára. | Korábbi négytartományos és új TEAM36 tesztek; a constraints egyeztetési algoritmusa megmaradt. |
| `scikit_femm/mesh/trace.py` | Pontos egyenes élhez tartozó referencia-koordináták a quad értéknyomhoz. | Nyújtott és torzított quad teszt, teljes interfészregresszió; görbe geometriai adaptert nem vezet be. |
| `scikit_femm/mesh/conforming.py` | Quadon a pontos élchart kiválasztása; közös DOF-ok megfigyelése változatlan. | Ugrás-, orientáció- és fluxusteszt; nincs új csatolóegyenlet. |
| `scikit_femm/mesh/quality.py` | Új szög/oldalarány/Jacobi/valencia/szomszédarány diagnosztika. | Teljes és teszthálók; geometriai mutató, nem fizikai hibabecslő. |
| `scikit_femm/benchmarks/team36_model.py` | Új cikkalapú A/B és termikus modellek a problémaleírásban, külön σ/cp-primitív, választható policy és elemtípus. | Egyenlet/gyökinverzió, Curie, új rövid kapcsolt futások; az energiekvivalens harmonikus görbe külön kérdés marad. |
| `scikit_femm/benchmarks/team36_paper_data.py` | Új, független ábradigitalizálás forráshashsel/pixelkalibrációval. | Pixeladat-visszaszámítás, pozitivitás, forráshash; közelítő adatok, 0–1200 °C tartomány. |
| `scikit_femm/benchmarks/team36_run.py` | Választott σ-szolgáltató, CLI anyag/hálókapcsolók, korábbi checkpoint-paraméterek normalizálása. | Két új modell, régi checkpoint megnyitása és eltérő modell tiltása; új futás elkülönített kimenetet kap. |
| `scikit_femm/benchmarks/team36_assessment.py` | Választott cp-primitív, helyes modell/elemtípus/forrás címkézés és összevetési tartomány. | Analitikus régi eset és új Q2 export; a rövid futás nem hosszú benchmarkvalidáció. |
| `scikit_femm/benchmarks/team36_plots.py` | Valódi quad-élek rajzolása átlók nélkül, választott adatok és modellek, külön geometriaépítési kimenet. | Régi és új export, szemrevételezett összevetések; Q2 mezőket natívan értékel, nem háromszögesíti a számítást. |
| `scikit_femm/benchmarks/team36_study.py` | Natív quad-mezők korlátozott memóriájú interpolációja; háromszögek csak geometriai cellakereséshez. | Komplex Q2 polinom pontos kiértékelése; nem új fizikai vagy konzervatív csatolóeljárás. |
| `scikit_femm/benchmarks/team36_review.py` | Új reprodukálható háló-, anyag- és rögzített T-mezős kontrollok; kért T és A kezdőbecslés külön kezelése. | Diagnosztikai unit teszt és tényleges 18 EM-megoldás; közepes háló, nem új hőmérséklet-előzmény. |
| `examples/magnetics/TEAM/TEAM36/team36_full_coupled_v3_3.py` | Az új TEAM36 modellek importja és új alapértelmezés: paper-a/paper/quad/graded, külön kimenettel. | Import/CLI és azonos paraméterű teljes felbontású rövid futás; a csomag-API legacy alapértéke a régi baseline-t reprodukálja. |
| `tests/test_team36_review.py` | 23 új fizikai, halo-, quad-, réteg-, metaadat- és diagnosztikai eset. | Lezáró teljes körben mind sikeres; a többórás új 70 s nincs a tesztekben. |
| `README.md` | Új kapcsolók, példa/API alapértékek és új eredményjelentés. | Végrehajtott parancsokhoz és eredményekhez egyeztetve. |
| `docs/refactor/architecture.md` | Halo/adatforrás/quad/interfész felelősségek és API-k kiegészítése. | Kód és regresszió alapján; adaptív út nem része. |
| `docs/refactor/audit.md` | Új és módosított modulok besorolása, fogyasztók, bizonyítékok. | Git-diff és ez a fájljegyzék. |
| `docs/refactor/baseline.md` | Új, elkülönített háló- és anyagmegfigyelések, tesztek és korlátok. | JSON/XML/CSV és rövid valódi futás; korábbi számok változatlanok. |
| `docs/refactor/roadmap.md` | A jóváhagyott WP7 kiegészítés végrehajtási állapota. | A következő WP és adaptív újrahálózás nem indult el. |
| `docs/refactor/wp7-mesh-material-review.md` | Új angol tervezési jegyzet, képletek, források, döntések, validációs terv és eredményhivatkozás. | A tényleges megvalósítással egyeztetve. |
| `docs/refactor/wp7-mesh-material-report.hu.md` | Ez a magyar zárójelentés és teljes változásjegyzék. | Mérésekből készült; korlátokat külön megnevezi. |

## 7. Határok

A közös négyszöghálón nincs mortar vagy új interfészegyenlet. A meglévő mágneses,
termikus és áramköri gyenge alakok, valamint az eredeti TEAM36 adattáblák érintetlenek.
A halo szabálya célméretmező, nem matematikai garancia minden generált elemszomszédra;
a tényleges arányok fent mérve szerepelnek. Erős Bump/Progression eloszlásnál az
átlagos élméret körüli lokális átmenetet külön ellenőrizni kell.

A háromszög numerikusan konvergált a célzott anizotróp analitikus teszten, a Q2
jobb pontosságot adott ugyanazon osztásokon. Általános pontbeli μ-konvergenciát,
a hosszú új termikus történet helyességét vagy teljes benchmarkegyezést ez nem
igazol. Az új modellek és a gráfból vett transzportadatok immár külön választva,
reprodukálhatóan vizsgálhatók.
