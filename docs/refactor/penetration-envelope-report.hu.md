# Robusztus penetrációs burkoló — WP9-kiegészítés

## Döntés és tényleges szabály

A tulajdonos kérésére új, mezőfüggetlen felső becslés váltja fel az új
futásban a hálóérzékeny, lokális B-ből számolt behatolási mélységet. Az új
mód neve `penetration-envelope`; a régi `temperature` és `penetration` mód
a korábbi számítások reprodukálására megmarad. A mágneses/hőtani egyenletek,
anyagjellemzők, RMS-konvenció, BE-időlépés és reziduumtoleranciák változatlanok.

A cikk A/B anyagtörvényeire μ ≥ μ₀. A meglévő, 0–1200 °C között interpolált
vezetőképesség minimuma 759259,25926 S/m. A szokásos
δ=√[2/(ωμσ)] becslés így minden B-re és a támogatott T-tartományra korlátozható:

**δ_max = 12,915466 mm 2 kHz-en.**

Ez a meglévő anyagtörvény lokális skin-depth becslésének konzervatív felső
korlátja, nem az egész nemlineáris tengelyszimmetrikus feladat rigorózus
hibakorlátja. A frekvencia önmagában nem elegendő a számításához.

- Kiosztott finom sáv: `[r_front−2δ_max, r_front+δ_max]`.
- Megtartáshoz szükséges sáv: `[r_front−1,5δ_max, r_front+0,5δ_max]`.
- Mindkét szélen **0,5δ_max ≈ 6,46 mm** mozgástér van.
- Megtartáskor minden, a szükséges sávba belógó cella radiális szélességét
  a kért finom mérethez ellenőrizzük. A névleges új él pontos követése nem kell.
- A túlsűrítést a további fél δ-val kibővített kiosztás sűrűsége és a
  transfinite egész/páros kerekítés kerete korlátozza. Teljesen meleg billet
  esetén a meleg hálópolitika érvényesül.
- A hideg sáv továbbra is a billet külsején kezdődik; a hőmérséklet csak
  a hideg front helyét adja. B és az EM-megoldás nem módosítja a sávszélességet.
- Az új módban **nincs azonos időpontban ismételt EM/háló iteráció**.
  Elfogadott hőlépés után legfeljebb egy újrahálózás és a megszokott
  konzervatív átadás történik, majd a következő EM-állapotot oldjuk meg.

A konzervatív választás ára: hidegen a 30 mm sugarú billet külső **25,83 mm-e**
finom, tehát a tartomány nagy részét besűrítjük. A finom radiális célméret a
teljes presetben továbbra is 0,1 mm. A nagyobb sáv nem javítja automatikusan
a cellaméretből vagy P0 anyagkiértékelésből eredő összes profilhibát.
A konform sorok közös cellaszáma egyes meleg axiális sorokat is túlsűríthet;
ez a meglévő hálóarchitektúra korlátja. A régi finom sávszélesség tévesztése és
a B/háló visszacsatolás viszont ebben a módban nem fordulhat elő.

## Végrehajtott ellenőrzések

- Első célzott kör: **20 teszt sikeres**, 48,36 s, figyelmeztetések hibaként.
- Az új mód saját, CLI-vel kiegészített köre: **8 sikeres**, 35,64 s.
- Analitikus korlát ellenőrzése mindkét anyagtörvényen, B=0..1000 T és
  0..1200 °C mintákon; f⁻¹ᐟ² skálázás. A 1000 T itt kizárólag a telítési
  korlát numerikus ellenőrző pontja, nem a benchmark működési állapota.
- B-független terv: a hálótervező nem értékelheti ki a mágneses anyagtörvényt.
  Vizsgálva a 2 mm frontmozgás megtartása, a tartalékból kilépő front új
  terve, a teljesen meleg állapot ritkítása és a hideg felület lefedése.
- Rövid, tényleges Newton–hő futás, restart és forrás-/hőmérleg.
  Műszeres ellenőrzés: három időállapothoz pontosan három EM-megoldás,
  időlépésenként legfeljebb egy újrahálózás.
- A korábban elbukott 13,5→14 s-os nagy hálós átmenet másolt checkpointból
  az új móddal sikeres. Egy új hálóesemény történt, EM/háló ciklus nélkül:

| Mérték | Eredmény 14 s-nál |
|---|---:|
| EM DOF / hőtani DOF | 48393 / 34465 |
| Teljes billet teljesítmény | 339079,9653 W |
| Mágneses Newton | 3 lépés, 5,83301·10⁻⁷ reziduum |
| Hőtani Newton | 3 lépés, 6,28467·10⁻¹⁶ reziduum |
| Hőmérleg relatív hibája | 4,91011·10⁻¹⁴ |
| Konzervatív forrásátadás relatív hibája | 6,87·10⁻¹⁶ |
| Megosztott DOF interfész-jump | 0 |
| Picard-visszaesés | 0 |

A mágneses elfogadási küszöb 10⁻⁶, a hőtani 10⁻⁸ maradt. A fenti mágneses
reziduum helyes értéke 5,83·10⁻⁷; egy korábbi szóbeli státuszban közölt
6,4·10⁻¹⁰ téves volt, és azonnal helyesbítésre került. A teljes tesztkör,
a Curie-környéki próba és az új teljes futás állapota a záró bejegyzésben
szerepel; nem tekintjük a 14 s-os folytatást új 0..80 s-os referenciának.

## Fájlonkénti változásjegyzék

Minden útvonal a cél-tároló gyökeréhez viszonyított. Nem történt fájlmozgatás
vagy törlés, csomagtelepítés, referencia-tároló vagy eredeti anyagtábla módosítás.

| Fájl | Változás és indok | Teszt / fennmaradó korlát |
|---|---|---|
| `scikit_femm/benchmarks/team36_front.py` | Analitikus maximális skin-depth, három geometriai sáv, lefedettségi hiszterézis, B-független monitor/címkék és bound-metaadatok. | Anyagkorlát, frekvenciaskálázás, mezőfüggetlenség, frontmozgás/ritkítás; a felső becslés széles, nem teljes hibabecslés. |
| `scikit_femm/benchmarks/team36_adaptive.py` | Új mód validálása és konzervatív induló sáv. Az új módban a meglévő egyszeri léptetési út fut; a lokális mód régi hurka reprodukálhatóság miatt megmarad. | EM-hívásszám és hálóesemény teszt, restart, nagy 14 s-os próba; solverkapuk változatlanok. |
| `scikit_femm/benchmarks/team36_run.py` | Az új monitor kiválasztható a probléma fő szkriptjének `--refinement` kapcsolójával is. | CLI-útvonalteszt; a korábbi alapértelmezés változatlan. |
| `scikit_femm/benchmarks/team36_validation.py` | Teljes időtartományú CLI-ben új `penetration-envelope` választás. | Teljes és célzott CLI-regresszió, explicit cikkidőpontok megmaradnak. |
| `tests/test_penetration_envelope.py` (új) | Analitikus skin-depth-korlát, sávok/tartalék, régi anyag elutasítása, fő CLI, mágneses mezőtől függetlenség, megtartás, ritkítás, rövid csatolás és restart. | Nyolc végrehajtott teszteset; teljes 80 s-os eredményt nem helyettesít. |
| `docs/refactor/penetration-envelope.md` (új) | Egyenlet, bound levezetése, elfogadási feltételek, költség és FEMM-forrás. | A tényleges A/B és vezetőképesség alapján; nincs forráskód-port. |
| `docs/refactor/penetration-envelope-report.hu.md` (új) | Ez a magyar mérési és fájljelentés. | Mért és még futó eredmények elkülönítve. |
| `docs/refactor/architecture.md` | Az új egyirányú hálótervezési felelősség és a két geometriai sáv rögzítése. | API/kód megfeleltetés; material-owned MeshPolicy változatlan. |
| `docs/refactor/audit.md` | Új tesztfájl és módosult monitor/futtató fogyasztóinak osztályozása. | KEEP, támogatott fogyasztó nem szűnt meg. |
| `docs/refactor/baseline.md` | Új ellenőrzések és sikertelen v3 állapot rögzítése, régi numerikus referenciák megőrzése. | A 14 s-os másolt folytatás külön próba. |
| `docs/refactor/roadmap.md` | Tulajdonos által kért WP9-hálókorrekció és indítási kapuk. | Új munkacsomag nem indul. |
| `docs/refactor/wp9-report.hu.md` | A régi aktív futási státusz lezárása és hivatkozás erre a folytatásra. | A v3 13,5 s-nál állt meg; a korábbi „aktív” bejegyzés történeti. |

Az ellenőrző szkriptek és eredményeik kizárólag a figyelmen kívül hagyott
`.wp4tmp/` és `results/` alatt vannak. A tulajdonos TEAM36 markdown/ábra
mappája érintetlen, nem kerül automatikusan Gitbe.

## Teljes regresszió és Curie-környéki próba

A végleges teljes készlet **534/534 sikeres teszt**, **228,11 s**, nulla
figyelmeztetés/skip/hiba. Az előző, még a fő CLI-teszt nélküli teljes kör
533/533 sikeres volt 213,22 s alatt. `git diff --check` sikeres.

A korábbi, elfogadott cikkadat-alapú 62,5 s-os T/A állapotból külön
**62,5→63 s** folytatás készült az új hálón. Ez ellenőrző állapotátvitel,
nem az új szabály önálló termikus előtörténete. Az induló hálóváltást követően
nem történt újabb remeshing vagy EM/háló korrekció.

| Mérték | 62,5 s | 63 s |
|---|---:|---:|
| EM DOF | 51293 | 51293 |
| Teljes billet P [W] | 64685,4381 | 64030,0658 |
| EM Newton-lépés | 7 | 5 |
| EM-reziduum | 1,01027·10⁻⁹ | 1,97450·10⁻⁸ |
| EM-idő [s] | 36,44 | 30,18 |
| Hőtani Newton-lépés | — | 2 |
| Hőtani reziduum | — | 1,06766·10⁻⁹ |
| Hőtani idő [s] | — | 6,99 |
| Hőmérleg relatív hibája | — | 3,40438·10⁻⁶ |

Picard-visszaesés nem történt. Ez validálja a szükséges állapotátadást és a
Curie-környéki oldást ezen a rövid intervallumon; teljes tér/időkonvergenciát
vagy a teljes 80 s-os új hőtörténetet nem igazolja. Az ellenőrzések helye:
`results/wp9-envelope-14s-probe/` és `results/wp9-envelope-curie-probe/`.

## Új, hideg állapotból indított 0–80 s-os futás

Indítás: **2026-10-21 18:06:47 +02:00**, forrás-checkpoint: **`ce010b4`**,
ág: `work/wp9-robust-penetration-envelope`, Python PID: `25956`.
Eredménykönyvtár: `results/team36-a-newton-envelope-80s-dt0p5/`.
Az indítási adatok a könyvtár `launch.json`, az összes paraméter és explicit
időpont a `metadata.json` fájljában szerepelnek.

A futás paper-a anyagot, változatlan anyagadatokat, mágneses és hőtani Newton-
megoldást és `penetration-envelope` hálószabályt használ. A kezdeti hőmérséklet
egységesen 20 °C; a régi elfogadott futás t=0 mágneses állapota csak ellenőrzött
induló becslés. Az időlépés 1 s-ig 0,2 s, utána 0,5 s; a cikk 12,5, 25, 49,5 és
62,5 s-os időpontjai külön időlépések. A numerikus szakaszt a teljes plot/export
követi. A tízpercenkénti önellenőrző értesítés kézbesítését ténylegesen
ellenőriztük.

Az első állapotjelentés készítésekor a futás **16,5 s-ig jutott**, 37 elfogadott
állapottal és kizárólag a kezdeti hálóváltással. A háló 48393 mágneses és 34465
hőtani DOF-ot tartalmazott. Az utolsó teljesítmény 366398,13 W; a mágneses
Newton 2 lépésben 9,74154·10⁻⁷ reziduumot ért el, Picard-visszaesés nélkül.
A hőtani Newton 3 lépésének reziduuma 5,28626·10⁻¹⁶, a relatív hőmérleghiba
2,09937·10⁻¹². A forrásátadás relatív hibája 9,53·10⁻¹⁶, az interfész-jump nulla.

Ez futás közbeni mérés: **a teljes 80 s még nem fejeződött be**, a végső energia,
futási idő és referencia-összehasonlítás ekkor még nem áll rendelkezésre.
A reprodukálható kód teljes regressziója 534/534 sikeres teszt; a háttérfutás
eredményei és ideiglenes ellenőrző fájljai nem kerülnek Gitbe.
