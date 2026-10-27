# TEAM36 A — teljes időtartományú adaptív validáció

## Futási terv

A felhasználó az elfogadott `adaptive_1` térbeli felbontással, a cikk **A**
modelljével kért új, teljes kapcsolt előtörténetet. Forrás: a helyi
`TEAM36_markdown_with_figures/TEAM36.md`, valamint az eredeti 6., 7. és 9.
ábra kivágatai. A 6. ábra időtengelye **0–80 s**; a profilok időpontjai
**12,5; 25; 49,5; 62,5 s**. Ezek tényleges megoldási időpontok, nem interpolált
eredmények. A felhasználói forrásmappa nincs módosítva vagy Githez hozzáadva.

- 0–1 s: 0,2 s-os lépések.
- 1–80 s: 1 s-os alaplépések, a profilidőpontoknál kettévágva.
- Összesen **88 állapot / 87 intervallum**. Minden egész másodperc megmarad.
- Friss, egyenletes **20 °C** kezdeti állapot; nincs régi adatokból átvett T-mező.
- `paper-a`, C=20 °C, Tc=770 °C; a cikk 2. ábrájából már elfogadott,
  közelítően digitalizált cp/k/sigma adatok. Az eredeti legacy táblák változatlanok.
- 20 menet, 3500 A RMS, 2 kHz, Q2 tengelyszimmetrikus modell.
- Radiális célméret hideg/átmenet/meleg: **0,2 / 0,1 / 1 mm**; 0,3 mm guard.
  Az elfogadott frozen `adaptive_1` vizsgálat axiális/külső méretei megmaradnak:
  bulk dz=20 mm, end dz=0,25 mm, air=20 mm, copper=4 mm.
- EM reziduumkorlát 1e-6, termikus korlát 1e-8; max_iter=300. Az elfogadás
  továbbra is a solver reziduumvizsgálatától függ. A nagyobb időlépés nem lazítja
  a konvergenciafeltételeket.

## Megőrzött numerikus eljárás és értelmezés

Az EM megoldás RMS `exp(+j omega t)` harmonikus állapot, az elfogadott
nemlineáris anyagmodellel. A hőforrás a megelőző elfogadott EM-állapot
Joule-vesztesége; a hőlépés az eddigi backward Euler. Az újrafelosztás a már
validált tengelyszimmetrikus entalpiaprojekciót használja. Az anyagfüggvények,
gyenge alakok, tengelykezelés, quadratúrák és nemlineáris megoldó nem változtak.

A konvergáló 1 s-os számítás önmagában nem bizonyít időlépés-függetlenséget.
A `validation_assessment.json` külön mutatja az algebrai BE-mérleget és a
cp-integrálból számított fizikai entalpiamérleget. Az utóbbi az időlépés és
a meglévő cp(T) diszkretizáció hatását is tartalmazza. A 24,8 MJ-os cikkadat
megmarad; a 3. táblázat nem nevezi meg egyértelműen az integrálási intervallumot,
ezért ebből nem készül mesterséges pontos referenciahibaszám.

## Kimenetek és ábrák

Eredménykönyvtár: `results/team36-a-adaptive1-80s-dt1/` (Gitből kizárt).

- `validation_plan.json`: teljes időrács, anyag- és hálóparaméterek, forráshash.
- `validation_status.json`: solver/plot státusz, hiba esetén traceback.
- `progress.json`, `diagnostics.csv`, `ledger.json`: elfogadott állapotok és remap.
- `checkpoint.npz`, `state_*.npz`: saját tényleges hálóval mentett állapotok.
- `plots/`: PNG és PDF; 1–4. ábra geometria/anyagok/konstitutív illusztrációk,
  5/8. ábra tényleges mozgatott hálói, 6. ábra P/T történet,
  7. ábra pontos 62,5 s-os profil, 9. ábra a cikk profilidőpontjai.
- Ugyanitt kezdeti, 1 s-os, cikkbeli és végső mezőtérképek:
  T, B RMS, mu_r, Joule-hő, sigma, A_phi; nyers radiális profilok;
  energia, reziduumok, közös DOF-ugrások, DOF-szám, iteráció/CPU és remap-hibák.
- `plots/actual_em_*.msh`: a kiválasztott állapotok **tényleges elmozgatott**
  hálói, anyagcsoportokkal. A korábbi `mesh_*/em.msh` továbbra is logikai seed.
- `validation_assessment.json`: végső numerikus mérőszámok. A raszteres cikkábrák
  nem tekinthetők pontos digitális referencia-adatsornak.

A teljes plotcsomag automatikusan a sikeres numerikus futás után készül el.

## Indítás és folytatás

A megfelelő Python/Gmsh-környezetből, a target repository gyökerében:

```powershell
python -u -m scikit_femm.benchmarks.team36_validation --output results/team36-a-adaptive1-80s-dt1
python -u -m scikit_femm.benchmarks.team36_validation --output results/team36-a-adaptive1-80s-dt1 --resume
python -m scikit_femm.benchmarks.team36_validation --output results/team36-a-adaptive1-80s-dt1 --plots-only
```

A folytatás azonos paramétereket és időrácsot követel. Nem indulhat párhuzamos
író ugyanabba a könyvtárba. A helyi indító a telepített Python 3.12.2 teljes
útvonalát és a meglévő Gmsh 4.14.1 SDK-t használja, rejtett háttérfolyamatban,
külön stdout/stderr naplóval; az azonosító a `launcher.json` fájlban van.

## Tesztek és futási státusz

A célzott tesztkör: **10 sikeres / 19,50 s**, `-W error` mellett. Ellenőrzött:
pontos időrács, hibás időparaméterek, rövidített végpont, kiválasztott A modell
és mesh, CLI-paraméterátadás, valódi rövid kapcsolt futás, snapshot-visszaolvasás,
az összes alkalmazható ábra generálása, tényleges `.msh` koordináták és topológia.
A teljes tesztkör: **386 sikeres / 172,31 s**, nulla figyelmeztetés, hiba vagy
kihagyás, `-W error -o junit_family=xunit1` mellett. Jelentés:
`.wp4tmp/team36-validation-full.xml`. A hosszú futás külön háttérfolyamatként
folyamatban; ez a dokumentum nem állít befejezett teljes validációt az
indulási ellenőrzés alapján.

## Fájlonkénti változásjegyzék

| Fájl | Pontos változás és indok | Teszt és korlát |
|---|---|---|
| `scikit_femm/benchmarks/team36_validation.py` | Új explicit teljes cikkidős belépő, 1 s-os főlépés, pontos megfigyelési időpontok, A modell/adaptive_1 preset, futási terv és hibastátusz. | Időrács/CLI/paramétertesztek; a teljes futás numerikus eredménye külön értékelendő. |
| `scikit_femm/benchmarks/team36_validation_plots.py` | Új mentettállapot-olvasó koordináta/topológia/fingerprint ellenőrzéssel; teljes adaptív plotcsomag, valódi mesh-export és energiaértékelés. | Rövid valódi futás és plot/export teszt; azonos platformon determinisztikusan újragenerálható Gmsh topológiát igényel. |
| `tests/test_team36_validation.py` | 10 új regressziós eset a fenti viselkedéshez. | 10/10 sikeres. A kicsi integrációs eset nem helyettesíti a teljes 80 s-os futást. |
| `docs/refactor/team36-full-validation.hu.md` | Ez a reprodukálási, módszer-, kimenet- és fájlonkénti jelentés. | Mért rövid teszt és tényleges hosszú indítás alapján; végső eredmények külön a futási könyvtárban. |

Nincs törölt vagy áthelyezett fájl. Nincs új függőség és nincs módosítás a
referencia-repozitóriumokban. A futási eredmények, naplók, cache és teszt-XML
nem kerülnek Gitbe.

## Végrehajtási frissítés — 0,5 s-os főlépés

A felhasználó az 1 s-os futás leállása után 0,5 s-os főlépést kért.
Az első 1 s továbbra is 0,2 s-os; az új időrács **164 állapot / 163 intervallum**,
és minden cikkbeli profilidőpontot pontosan tartalmaz. Az új futás friss
20 °C-os kezdeti állapotból indult. Eredménykönyvtár:
`results/team36-a-adaptive1-80s-dt0p5/`; a régi `dt1` kimenet megmarad.

```powershell
python -u -m scikit_femm.benchmarks.team36_validation --step 0.5 --output results/team36-a-adaptive1-80s-dt0p5
python -u -m scikit_femm.benchmarks.team36_validation --step 0.5 --resume --output results/team36-a-adaptive1-80s-dt0p5
```

A 3 s-os megoldás elhúzódása során külön lineáris pontossági hiba derült ki;
részletek: `linear-recycling-row-check.hu.md`. A szigorúbb lineáris ellenőrzés
után a 2,5 s-os elfogadott checkpointból folytatott fő futás túljutott a
3 s-os állapoton, változatlan fizikai/nemlineáris toleranciákkal. A javítás
előtti naplók megmaradnak, az új naplók `stdout-rowcheck.log` és
`stderr-rowcheck.log`. A teljes 80 s-os validáció még nincs lezárva.

### A közölt energia és teljesítménygörbe konzisztenciája

A felhasználó felvetette a félhossz/teljes hossz közötti kettes szorzót.
Az aktuális kódútvonalon a veszteségintegrál a 0,5 m hosszú modellre számol,
`2*pi*r` forgásszimmetrikus térfogatsúllyal, RMS fázorokból. A jelentett
teljesítmény `2*loss.total`, az energia pedig **ugyanennek a már kétszerezett
teljesítménynek** a lépésenkénti időintegrálja. A teljes rúd hossza 1 m,
térfogata 0,002827433388 m³, tömege 22,1953521 kg. Nincs külön hiányzó kettes
az energiafrissítésben.

A 75 s-os mentett állapotig a naplózott energia **12,5183953119 MJ**.
A `diagnostics.csv` teljesítményeinek független bal oldali időintegrálja ezzel
egyezik; a legnagyobb intervallumonkénti eltérés 9,17e-10 J. A trapézösszeg
12,4827058488 MJ. Ez a saját P/E könyvelés konzisztenciájának ellenőrzése,
nem az időbeli pontosság teljes bizonyítéka.

A cikk 6(a) ábrájáról durván, 5 s-onként szemmel leolvasott A/C=20 görbe
0–80 s-os trapézterülete körülbelül **13 MJ**. Ez kizárólag raszteres becslés,
nem pontos digitalizált referencia. A 3. táblázat 24,8 MJ-ja 80 s alatt
**310 kW átlagteljesítményt** igényelne, miközben az ábra a folyamat nagy részén
jóval ez alatti teljesítményt mutat. Ha a táblázat ugyanarra a 0–80 s-os
folyamatra vonatkozik, eltér a teljesítményábrától. Extra kettes normalizálás,
eltérő integrálási intervallum vagy más közlési hiba jelenleg hipotézis;
a táblázatot nem korrigáljuk és a fizikai modellt nem skálázzuk hozzá.

## Lezárás

A 0,5 s-os futás és a teljes plotcsomag elkészült: 80 s, 164 állapot,
127 újrahálózás, 30 PNG + 30 PDF + 7 tényleges mesh-export. Az utolsó teljes
tesztkör 388/388 sikeres. A végső értékek, energiaértékelés, referenciaeltérések,
nyers mu_r-hullámosság és teljes fájlonkénti jelentés:
`team36-full-validation-results.hu.md`. A korábbi „még folyamatban” megjegyzések
az indulási és helyreállítási mérföldkövek történeti állapotát írják le.
