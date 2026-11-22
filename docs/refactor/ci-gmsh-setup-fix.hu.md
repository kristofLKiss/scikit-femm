# CI-javítás — Gmsh PowerShell setup

## Hiba és javítás

A felhasználó által jelzett GitHub Actions parserhiba helyben reprodukálható:
a `scripts/setup-gmsh.ps1` 35. sorában a `$version:` szöveget a PowerShell nem
egyszerű interpolált változó + kettőspontként értelmezi. A javítás `${version}:`.
Ez kizárólag a sikerüzenet szintaxisát változtatja; az SDK-verzió, letöltési URL,
telepítési hely, natív DLL és inicializálás/lezárás megmaradt.

## Tényleges ellenőrzések

## Fájlonkénti változások

| Fájl | Módosítás, indok | Ellenőrzés és korlát |
|---|---|---|
| `scripts/setup-gmsh.ps1` | Egyetlen interpoláció határolása: `${version}:`. | Parser, helyes/hibás verzió, valódi DLL-életciklus és teljes regresszió; hálózati letöltés nem ismételve. |
| `tests/test_setup_gmsh.py` | Három új Windows/PowerShell regressziós eset, letöltés nélküli izolált cache-sel. | Hibás forráson reprodukált parserhiba; javítva mind sikeres. Nem Windows környezetben explicit kihagyás. |
| `docs/refactor/ci-gmsh-setup-fix.hu.md` | Ez a hiba-, mérés- és változásjelentés. | A futási naplókból készült; helyi és távoli CI-ellenőrzést külön kezeli. |
