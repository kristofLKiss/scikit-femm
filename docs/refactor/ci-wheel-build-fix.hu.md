# CI-javítás — izolált wheel-build

## Ok és módosítás

A felhasználó CI-naplójában a Gmsh setup, az editable telepítés és mind a 375
teszt sikeres volt; ezt követően a wheel-build nem tudta importálni a
`setuptools.build_meta` modult. Az editable telepítés izolált buildkörnyezete
nem telepíti a backendet a runner saját Python-környezetébe. A későbbi
`--no-build-isolation` ezért nem támaszkodhat erre a backendtelepítésre.

A workflow wheel-parancsából elhagytuk a `--no-build-isolation` kapcsolót.
A pip így a meglévő `pyproject.toml` deklarációja (`setuptools>=61`) alapján
külön buildkörnyezetet készít. A `--no-deps` megmaradt: a futásidejű függőségek
telepítése továbbra is az előző lépés feladata. Nem szükséges sem a Python,
sem a fizikai modellek, sem a futásidejű függőségek verzióinak megváltoztatása.

## Tényleges ellenőrzés

- Friss, system-site-packages nélküli Python 3.12.2 venv készült. A setuptools
  hiánya külön ellenőrizve; a régi parancs reprodukálta a backendimport hibáját.
- Az új parancs ugyanebben a környezetben sikeresen elkészítette a
  `scikit_femm-0.1.0-py3-none-any.whl` fájlt. A setuptools ezután sem lett
  importálható a venv saját környezetében: a backend valóban izolált maradt.
- Az első izolált build letöltését a sandbox blokkolta; a hálózati engedély
  megadása után a build sikeres volt. A CI-nek továbbra is el kell érnie a
  csomagindexet, ahogyan az editable telepítéshez is.
- A wheel `pip install --no-deps --target` telepítése külön könyvtárba sikeres.
  A `scripts/check-installed.py --package-root ...` ebből a könyvtárból
  importált; a forrásgyökér nem szerepelt a PYTHONPATH-ban. Ez a futás a meglévő
  helyi numerikus függőségeket használta, nem telepítette újra valamennyit.
  Gmsh 4.14.1 natív inicializálás/lezárás sikeres, az EQS-feladat skálázott
  reziduuma **2,656298264019438e-17**. A script anyagöröklést, potenciált,
  teljesítménymérleget és a változatlan TEAM36 ellenállástáblát is ellenőrizte.
- A wheel mind a **86 bejegyzését** ellenőriztük: nincs benne cache, számítási
  eredmény, példaszkript, tesztfixture vagy ideiglenes fájl.
- Az új workflow-regresszió külön futtatva: **1 sikeres, 0,02 s**.
  A régi parancsot tartalmazó kontrollált workflow-szöveget elutasította.
- A teljes tesztkör: **376 sikeres, 140,49 s**, nulla figyelmeztetés, hiba
  vagy kihagyás, `-W error -o junit_family=xunit1` mellett. Jelentés:
  `.wp4tmp/ci-wheel-full.xml`.

A helyi futás Python 3.12.2 alatt történt; a távoli Python 3.10/3.12 mátrix új eredményét
nem helyettesíti. A távoli CI-t csak a tényleges napló alapján lehet sikeresnek
minősíteni.

## Fájlonkénti változásjegyzék

| Fájl | Pontos módosítás és indok | Ellenőrzés, fennmaradó korlát |
|---|---|---|
| `.github/workflows/tests.yml` | A wheel-build izolációját tiltó kapcsoló törlése és az ok rövid kommentje. | Friss, backend nélküli venv: régi parancs hibás, új sikeres; wheel telepítés és numerikus smoke-ellenőrzés sikeres. A távoli mátrix új futása külön ellenőrzendő. |
| `tests/test_ci_packaging.py` | Új regresszió: a tényleges workflow wheel-parancsa engedje a build izolációját, és tartsa meg a függőségtelepítést tiltó kapcsolót. | Külön sikeresen futtatva; konfigurációs védelem, a valódi buildet a fenti külön kísérlet ellenőrizte. |
| `docs/refactor/ci-wheel-build-fix.hu.md` | Ez a hibafeltárási, ellenőrzési és fájlonkénti jelentés. | Helyi mérések és a felhasználótól kapott CI-napló alapján. |

Nincs áthelyezett vagy törölt fájl. A tesztvenv, a wheel, a telepítési cél és
a tesztjelentés a Gitből kizárt `.wp4tmp/` alatt marad; a felhasználói
referenciamappa és minden referencia-repozitórium érintetlen.
