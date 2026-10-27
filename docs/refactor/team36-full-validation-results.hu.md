# TEAM36 A — a teljes 0–80 s-os validáció eredménye

## Elkészült futás

**A numerikus futás és az ábragenerálás befejeződött.** Modell: a cikk A
modellje, C=20 °C, paper cp/k/sigma adatok, friss 20 °C-os kezdeti állapot.
Háló: az elfogadott `adaptive_1`, Q2, hideg/Curie/meleg radiális célméret
0,2 / 0,1 / 1 mm, a 20 mm-es bulk axiális mérettel. Időrács: 0–1 s között
0,2 s, utána 0,5 s, **164 állapot / 163 intervallum**. A 12,5; 25; 49,5 és
62,5 s tényleges megoldási időpont, nem utólag interpolált profil.

Eredménykönyvtár: `results/team36-a-adaptive1-80s-dt0p5/`.
Gépileg olvasható eredmény: `validation_assessment.json`, `run_summary.json`,
`diagnostics.csv`, `ledger.json`. Végső státusz: `completed`; a 163. állapot
checkpointja véges T/A mezőkkel, teljes saját hálóval ellenőrizve.

| Mennyiség | Eredmény |
|---|---:|
| Végidő | 80 s |
| Végső teljes billet-teljesítmény | 53,738776 kW |
| Teljesítménycsúcs | 373,271990 kW, t=17,5 s |
| Végső középsíkbeli tengelyhőmérséklet | 741,452281 °C |
| Végső középsíkbeli felületi hőmérséklet | 822,222388 °C |
| Teljes billet tömege | 22,1953521 kg |
| Indukált energia a laggelt Joule-forrásból | 12,788804147 MJ |
| Nettó kifelé átadott határfelületi hő | 0,813462086 MJ |
| Diszkrét BE hőtárolás | 11,974704085 MJ |
| cp-integrálból számított fizikai entalpianövekedés | 11,908901248 MJ |
| Integrált diszkrét energiamérleg relatív eltérése | 4,98856e-5 = 0,00499% |
| Fizikai entalpiamérleg relatív eltérése | 0,00519523 = 0,5195% |
| Legnagyobb lépésenkénti BE-mérleghiba | 3,79811e-4 = 0,03798% |
| Maximális EM-reziduum / előírt határ | 9,99985e-7 / 1e-6 |
| Maximális hőtani reziduum / előírt határ | 9,99302e-9 / 1e-8 |
| Maximális Joule-forrásátadási relatív hiba | 2,82635e-15 |
| Maximális közös DOF interfész-ugrásnorma | 3,20276e-21 |
| Újrahálózások száma | 127 |
| Maximális relatív remap-entalpiahiba | 1,14466e-11 |
| Maximális remap overlay/native quadratúraeltérés | 1,00080e-7 |
| Maximális remap csomóponti T-korrekció | 0,90646 K |
| Végső EM / termikus DOF | 51 587 / 36 905 |

A teljesítmény és az energia a teljes, 1 m hosszú rúdra vonatkozik; a modell
0,5 m-es félhosszának vesztesége már kétszerezve szerepel a teljesítményben.
RMS `exp(+j omega t)` fázorokat használunk. Az energiafrissítés pontosan a
jelentett teljes teljesítményt integrálja. A független bal oldali összeg
12,788804147 MJ, a trapézösszeg 12,752895265 MJ; az utóbbi nem a számításban
alkalmazott laggelt hőforrás könyvelése.

## Összevetés a cikkel és fennmaradó korlátok

A teljesítmény csúcsa 17,5 s-nál és az azt követő csökkenés hasonló a cikk
6(a) ábrájához. A kb. 350 kW-os raszteres csúcsbecsléshez képest a számított
373,27 kW körülbelül 6,6%-kal nagyobb; ez közelítő ábraolvasás, nem pontos
digitális referenciahiba.

62,5 s-nál a számított középsíkbeli tengely/felület **695,425 / 814,941 °C**,
a T=770 °C metszés sugara **18,1236 mm**. A 7(b) ábráról becsült értékek kb.
717 / 823–825 °C és 16 mm: a tengely itt kb. 21,6 K-kel, a felület kb.
8–10 K-kel hűvösebb, és a front még kijjebb van. Ez friss, önkonzisztens
cikkadatú előtörténet; a korábbi frozen vizsgálat ezzel szemben rögzített
legacy T-mezőből vizsgálta a térbeli EM-finomítást. A két eredmény nem azonos
kezdeti/termikus előtörténetű kísérlet.

A nyers mu_r-profilokon **12,5 és 25 s-nál még jelentős hullámosság látszik**.
A kétoldali natív Bz-ugrás RMS-e 12,5 / 25 / 49,5 / 62,5 / 80 s-nál rendre
0,10424 / 0,06430 / 0,02305 / 0,01360 / 0,00683 T. Nem történt simítás vagy
módosítás az anyagmodellben. A Curie-közeli sűrítés mellett a hideg telítési
réteg felbontása is külön vizsgálandó. Ez a teljes futás nem zárja le az
időlépés- és hálófüggetlenségi vizsgálatot.

A 0,5195%-os fizikai entalpiamérleg-eltérés elkülönül a jó algebrai
BE-mérlegtől. A meglévő cp(T) diszkretizációt, az időbeli forráslaggelést és
a 0,5 s-os időlépés hatását a jelen futás önmagában nem választja szét.

A cikk 3. táblázatában A/C=20 mellett **24,8 MJ** szerepel. A cikk 6(a)
teljesítménygörbéjének durva, 0–80 s-os területe kb. 13 MJ. Ha a táblázat
ugyanerre az intervallumra/normalizálásra vonatkozik, a közölt értékek nem
konzisztensek; a táblázat intervalluma nincs kifejezetten megadva. Extra kettes
szorzó vagy eltérő integrálási intervallum hipotézis marad. A saját P/E
könyvelésben hiányzó kettes nem található. Részletek és a 75 s-os független
ellenőrzés: `team36-full-validation.hu.md`.

**Következtetés:** a kért teljes adaptív kapcsolt futás konvergált és jó
numerikus mérlegekkel befejeződött. A referenciaegyezés részleges; teljes
fizikai vagy térbeli/időbeli konvergenciát nem állítunk.

## Ábrák és tényleges hálók

A `plots/validation_manifest.json` **60 létező, nem üres fájlt** sorol fel:
30 PNG + 30 PDF. A fontosabbak:

- `fig06_power_temperature`: a teljes teljesítmény- és T-történet.
- `fig07_profiles_62_5s`: pontos 62,5 s-os mu_r és T profil.
- `fig09_permeability_history`: a négy cikkbeli időpont nyers mu_r profilja.
- `fig01_geometry`, `fig02_materials`, `fig03_model_a`,
  `fig04_model_b_illustration`: geometria és konstitutív bemenetek; a B modell
  csak illusztráció, kapcsolt B-futás nem történt.
- `fig05_08_mesh_*`, `fields_*`, `profiles_*`: saját tényleges háló,
  T/B/mu_r/Joule/sigma/A_phi térképek és profilok a 0; 1; 12,5; 25; 49,5;
  62,5; 80 s-os állapotokról.
- `energy_convergence_cost`, `remap_conservation`: numerikus diagnosztikák.
- **7 `actual_em_*.msh`**: a tényleges elmozgatott hálók Gmsh-ben megnyitható
  exportjai, fizikai anyagcsoportokkal; nem a logikai seed hálók.

A 6., 7. és 9. ábra megfelelőit szemrevételeztük. A referencia-időpontok
meglétét és a végső checkpoint véges állapotát külön is ellenőriztük.

## Tesztek, költség és helyreállítás

- Kezdeti új validációs tesztkör: **10/10**, 19,50 s; teljes kör 386/386,
  172,31 s.
- A gyenge sorokat elfedő lineáris hibára két új valós/komplex regresszió
  előbb elbukott a régi kódon, majd a javítással sikeres lett. Célzott kör:
  **6/6**, 13,39 s.
- Utolsó teljes tesztkör a végleges produkciós kóddal: **388/388**, 187,43 s,
  `-W error -o junit_family=xunit1`; nincs figyelmeztetés, kihagyás vagy hiba.
  XML: `.wp4tmp/team36-rowcheck-full.xml`. Ezután dokumentáció módosult.
- Az 1 s-os kísérlet a 3 s-os EM-állapotnál megbukott; a felhasználó 0,5 s-os
  új futást kért. Annak elhúzódó 3 s-os állapotánál kiderült a recycling
  globális normaellenőrzésének hibája. A javítás soronkénti ellenőrzést és
  szükség esetén friss LU-t alkalmaz, változatlan toleranciák mellett.
- A 0,5 s-os futás a 2,5 s-os checkpointból folytatódott. A korábbi naplók
  és kimenetek megmaradtak; diagnosztikai mező nem került a fő futásba.
- A naplózott elfogadott futási idő **7127,81 s ≈ 118,80 perc**; ez a restart
  előtti elfogadott szakasz időszámlálóját is tartalmazza. A megszakított
  elakadás és az 1 s-os korábbi kísérlet költségét nem adja hozzá. Futás közben
  megfigyelt munkakészlet kb. 0,3–0,9 GB; teljes csúcsmemória-profil nem készült.
- A 10 perces önellenőrző timer a futás lezárása után leállítva. A következő
  Newton/Jacobi feladat a roadmap TODO-jában van, implementációja nem kezdődött.

## Fájlonkénti teljes változásjegyzék

Az útvonalak a target repository gyökeréhez képest értendők. A korábbi
CI-javítások külön commitok és jelentések; nem részei az alábbi futási csomagnak.

| Fájl | Létrehozás/módosítás, motiváció | Ellenőrzés és korlát |
|---|---|---|
| `scikit_femm/benchmarks/team36_validation.py` | Új teljes időtartományú A/adaptive_1 belépő, pontos profilidőpontok, állapot/hiba-könyvelés, állítható főlépés. | Ütemezési/CLI tesztek; teljes 80 s-os futás sikeres. |
| `scikit_femm/benchmarks/team36_validation_plots.py` | Új natív snapshot-olvasó, 1–9. ábra megfelelői, mezőtérképek, tényleges mesh-export, energiaértékelés. | Rövid integrációs teszt, topológia/fingerprint, 60 végső ábra ellenőrizve; pontos Gmsh topológiai reprodukció szükséges. |
| `scikit_femm/solvers/recycling.py` | Módosított lineáris elfogadás: globális és soronkénti hiba, friss LU helyreállítás. | Régi kódon hibázó valós/komplex teszt, meglévő baseline, 388/388 és sikeres valódi folytatás. Több LU lehet szükséges. |
| `tests/test_team36_validation.py` | Új 10 eset: időrács, anyag/mesh preset, CLI, valódi kis futás, állapot-visszaolvasás, plot és mesh-export. | 10/10 célzottan; teljes körben is sikeres. Nem hosszú fizikai referencia-teszt. |
| `tests/test_recycling.py` | Új 2 eset a gyengén gerjesztett sor valós/komplex feloldására. | A régi kódon mindkettő hibás, javítva sikeres; teljes körben is sikeres. |
| `docs/refactor/team36-full-validation.hu.md` | Új futási terv és reprodukálás, 0,5 s-os frissítés, P/E ellenőrzés, végső jelentésre mutató hivatkozás. | Tényleges naplók és külön újraintegrálás; raszteres forrás bizonytalanságát megtartja. |
| `docs/refactor/linear-recycling-row-check.hu.md` | Új hibafeltárási és tesztjelentés, valódi 3 s-os friss-LU diagnosztika. | 98 Picard-iteráció / 119,11 s diagnosztika, változatlan 1e-6 elfogadás; független kísérlet. |
| `docs/refactor/team36-full-validation-results.hu.md` | Ez az új záró mérési, értékelési és fájlonkénti jelentés. | Mentett JSON/CSV/NPZ és tényleges ábrák alapján. |
| `docs/refactor/baseline.md` | Módosítás: új, friss 0–80 s-os cikkadatú adaptív baseline és korlátai. | A mért eredményeket rögzíti; nem írja át a korábbi referenciákat. |
| `docs/refactor/architecture.md` | Módosítás: teljes időrácsú validáció, saját hálós postprocessing, szigorúbb lineáris ellenőrzés adatútja. | A tényleges importokkal és futási úttal egyezik; fizikai API nem változik. |
| `docs/refactor/audit.md` | Módosítás: új modulok/tesztek KEEP besorolása, használók, bizonyítékok és kockázatok. | A teljes futás és regresszió alapján. |
| `docs/refactor/roadmap.md` | Módosítás: felhasználói sparse Newton/Jacobi TODO és a mostani futás lezárási állapota. | Következő feladat rögzítve; új WP/solver implementáció nem indult. |

Nincs törölt vagy áthelyezett fájl. Nincs új csomag és nincs írás a referencia-
repozitóriumokba. A felhasználói cikkmappa érintetlen és nem került Gitbe.
Az eredmények, logok, mesh-ek, cache és ideiglenes tesztkimenetek kizártak.
