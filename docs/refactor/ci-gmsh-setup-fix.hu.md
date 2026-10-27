# CI-javítás — Gmsh PowerShell setup

## Hiba és javítás

A felhasználó által jelzett GitHub Actions parserhiba helyben reprodukálható:
a `scripts/setup-gmsh.ps1` 35. sorában a `$version:` szöveget a PowerShell nem
egyszerű interpolált változó + kettőspontként értelmezi. A javítás `${version}:`.
Ez kizárólag a sikerüzenet szintaxisát változtatja; az SDK-verzió, letöltési URL,
telepítési hely, natív DLL és inicializálás/lezárás megmaradt.

## Tényleges ellenőrzések

- Az új parserteszt javítás előtt pontosan a bejelentett hibával leállt.
  Az első két futtatási tesztet a helyi szkriptfuttatási policy blokkolta;
  a tesztharness ezért kizárólag a saját gyerekfolyamatában kér Bypass policyt.
  Gép- vagy felhasználói policy nem módosult.
- Javítás után **3 célzott teszt sikeres, 1,18 s**: tényleges PowerShell parser,
  helyes 4.14.1-es cache/API elfogadása és initialize/finalize meghívása, hibás
  4.15.0-s API-verzió elutasítása. A kontrollált API-fixture nem tölt DLL-t.
- Külön a **valódi 4.14.1-es gmsh.py + gmsh-4.14.dll** is ellenőrizve lett:
  a teljes setup szkript 0 exit code-dal futott, sikeres natív inicializálással
  és lezárással. A tesztcache `.wp4tmp/ci-gmsh-native/` alatt van; ehhez nem
  kellett az eredeti LOCALAPPDATA tartalmát módosítani.
- A helyi környezet Python 3.12.2 és Windows PowerShell 5.1. A workflow továbbra
  is Windows/pwsh alatt Python 3.10 és 3.12 mátrixot kér. A friss hálózati SDK-
  letöltési ág helyben nem futott újra; a meglévő, azonos verziójú SDK-t használtuk.
- Lezáró teljes kör: **375 sikeres, 150,84 s**, nulla figyelmeztetés, kihagyás
  vagy hiba, `-W error -o junit_family=xunit1` mellett. A 372 korábbi teszt
  változatlanul megmaradt, ehhez adódik a három setup-regresszió.
- A kimenő commitok objektumlistája is ellenőrizve: nincs benne results,
  build/dist, cache vagy ideiglenes könyvtár. A push a dedikált
  `work/wp8-curie-remeshing` branchre történik, a felhasználó engedélyével.

A tesztkimenetek `.wp4tmp/ci-gmsh-*.xml`, a natív ellenőrzés
`.wp4tmp/ci-gmsh-native/validation.json` alatt vannak. Ezek és a WP7/WP8
számítási eredményei Gitből kizártak. A felhasználói referencia-mappa érintetlen.

## Fájlonkénti változások

| Fájl | Módosítás, indok | Ellenőrzés és korlát |
|---|---|---|
| `scripts/setup-gmsh.ps1` | Egyetlen interpoláció határolása: `${version}:`. | Parser, helyes/hibás verzió, valódi DLL-életciklus és teljes regresszió; hálózati letöltés nem ismételve. |
| `tests/test_setup_gmsh.py` | Három új Windows/PowerShell regressziós eset, letöltés nélküli izolált cache-sel. | Hibás forráson reprodukált parserhiba; javítva mind sikeres. Nem Windows környezetben explicit kihagyás. |
| `docs/refactor/ci-gmsh-setup-fix.hu.md` | Ez a hiba-, mérés- és változásjelentés. | A futási naplókból készült; helyi és távoli CI-ellenőrzést külön kezeli. |
