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
