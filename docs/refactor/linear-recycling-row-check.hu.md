# Recycling lineáris solver — a gyengén gerjesztett sorok ellenőrzése

## Feltárt hiba

A `RecycledLUSolver` ellenőrzése csak globális normát vizsgált. Egy nagy
komponens mellett a GMRES elhanyagolhatott egy gyengén gerjesztett sort,
miközben a globális ellenőrzés elfogadta a megoldást. Reprodukáló kétegyenletes
pár: az első LU az egységmátrixé; az új mátrix diag(1e-9,1), b=(1e-14,1).
A helyes megoldás (1e-5,1), a korábbi elfogadott eredmény (1e-14,1).
A maximális soronként skálázott visszafelé hiba közel **1**, noha a globális
hiba átment az 1e-12 ellenőrzésen. Valós és komplex esetben is reprodukálva.

## Javítás

A globális ellenőrzés mellé a meglévő `scaled_residual` soronkénti mérőszáma
került, a már definiált gépi pontossági alsó skálával. Ha a GMRES-eredmény nem
teljesíti ugyanazt az 1e-12 lineáris határt, friss LU készül. A friss LU
eredményét is mindkét mérőszámmal ellenőrizzük. A nemlineáris 1e-6 EM- és
1e-8 hőtani határ, a fizika, anyagadatok, időrács és összeállítás változatlan.

Ez pontossági javítás; a szigorúbb ellenőrzés miatt indokolt esetben több LU
faktorizáció és nagyobb költség keletkezhet. Nem az LU átadása történik másik
hálóhoz: az eddigi mesh/DOF invalidálási szabály megmarad.

## Tényleges ellenőrzések

- A két új regresszió a javítás előtti forráson hibás eredménnyel elbukott.
- Javítva **6 célzott teszt sikeres / 13,39 s**: az új valós/komplex gyenge sor,
  az eddigi valós/komplex recycling-frissítés és a vonatkozó Anderson-tesztek.
- Független, tényleges 3 s-os diagnosztika a 2,5 s-os checkpointból, friss LU
  minden Picard-iterációban: **98 iteráció / 119,11 s**, elfogadott nemlineáris
  reziduum **9,79830727727514e-7**. Nem történt tolerancialazítás. Ez külön,
  `.wp4tmp/` alatti kísérlet; a fő futás checkpointját nem módosította.
- A beragadt, saját 26064-es folyamat szabályosan le lett állítva a már mentett
  2,5 s-os állapot megtartásával. A javított kóddal `--resume` indult; a 3 s-os
  állapot konvergált, és a futás túlhaladt rajta. A fő futás a saját, újra
  megoldott állapotait használja, nem a diagnosztikai megoldást injektálja.

A teljes 80 s-os fizikai validáció a háttérben tovább fut; a solver javításának rövid
bizonyítéka nem helyettesíti a teljes mérleg- és referenciaértékelést.

## Fájlonkénti változások

| Fájl | Változás, indok | Teszt és fennmaradó korlát |
|---|---|---|
| `scikit_femm/solvers/recycling.py` | Globális + soronkénti lineáris reziduumellenőrzés, friss LU-val történő visszaállással és annak újraellenőrzésével. | Valós/komplex regressziók, meglévő recycling/Anderson tesztek, valódi folytatás a korábban nehéz állapoton túl. Több faktorizáció lehetséges. |
| `tests/test_recycling.py` | Két új, kétegyenletes valós/komplex regresszió az elfedett gyenge sorra. | A régi kódon mindkettő elbukott, javítva sikeres. Nem helyettesíti a nagy háló tesztjét. |
| `docs/refactor/linear-recycling-row-check.hu.md` | Ez a hiba-, teszt- és változásjelentés. | Futási és diagnosztikai naplókból; a hosszú futás külön eredmény. |
| `docs/refactor/roadmap.md` | Felhasználói TODO: konzisztens ritka Jacobi-mátrix és használható nagy hálós Newton–Raphson, a mostani futás lezárása utáni feladatként. | Dokumentációs módosítás; Newton-fejlesztés nem kezdődött. |
