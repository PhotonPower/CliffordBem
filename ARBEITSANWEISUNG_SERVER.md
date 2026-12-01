# Arbeitsanweisung: CliffordBem v0.64–v0.75 auf dem Linux-Server prüfen, messen und als Pull Request abschließen

Du arbeitest auf dem Linux-Server mit vielen Kernen und genug Speicher, auf dem auch frühere Laufzeitmessungen des
Projekts entstanden sind. Diese Datei liegt im Repository im Wurzelverzeichnis (`ARBEITSANWEISUNG_SERVER.md`) auf `main`.
Lies sie ganz, bevor du etwas anlegst oder startest. Sie ist in sich vollständig; außer ihr
brauchst du nur das Repository und seine `CLAUDE.md`.

Du hast Zugriff auf GitHub (`git`, `gh`). Prüfe zu Beginn `gh auth status`.

---

## 0. Kurzfassung

Auf `main` liegen zwölf neue Versionen (v0.64–v0.75), auf Wunsch des Nutzers **vor** dem Linux-Test gemergt. Sie entstanden auf einem Mac mit
8 GB RAM, der für lange Testläufe und Zeitmessungen nicht taugt.

- **v0.64–v0.69** sind dort vollständig getestet (volle Suite 31/31 bei v0.69).
- **v0.70–v0.75** sind nur mit kleinen Prüfprogrammen geprüft. **Ihre Testteile sind geschrieben, aber noch nie gelaufen.**

Deine Arbeit, in dieser Reihenfolge:

| Phase | Inhalt | Ergebnis |
|---|---|---|
| A | Bauen, volle Testsuite, erste Läufe der neuen Testteile, Fehler klären | alle Tests grün, mit verstandenen Ursachen |
| B | Laufzeit der ACA auf Quadraturpunkten (v0.64) messen und über die Voreinstellung entscheiden | Messtabelle, Entscheidung nach Regel |
| C | Messen, wohin beim Lösen gekrümmter Elemente die Zeit geht (nichts umbauen) | Messtabelle, Aussage zum größten Hebel |
| D | Dokumentation nachtragen | Zahlen in `docs/`, `CLAUDE.md`, `CHANGELOG.md` |
| E | Branch pushen, Pull Request öffnen, **mergen, wenn grün** (Regel in Abschnitt 7) | PR-Link, Merge-Commit |

Phase A hat Vorrang. Wenn sie Fehler aufdeckt, ist ihre gründliche Klärung wichtiger als B und C. Ein ehrliches „bringt
hier nichts“ oder „Test X zeigt einen echten Fehler, Ursache Y“ ist ein vollwertiges Ergebnis. Schöne Zahlen ohne Messung
sind wertlos.

---

## 1. Regeln

1. **Lies zuerst `CLAUDE.md` im Repository.** Ihre Konventionen gelten ohne Ausnahme:
   - Projektsprache Deutsch. Code-Kommentare, Ausgaben und Commit-Nachrichten ohne Umlaute; Markdown-Doku mit Umlauten.
   - Commit-Autor: `git -c user.name="Claude (Anthropic)" -c user.email="noreply@anthropic.com" commit …`.
   - Ctest immer mit `OMP_NUM_THREADS=1`: Einige Tests vergleichen bitgenau.
   - „Erst messen, dann bauen“; bestehende Pfade nicht verändern.
2. **Nichts direkt auf `main` committen, keine History umschreiben** (kein `--force`, kein `rebase` bereits
   gepushter Commits). Alles kommt als neue Commits auf den Arbeitsbranch `server-pruefung-v0.75`, den du von `main` abzweigst.
3. **Keine Toleranz lockern, ohne die Ursache verstanden zu haben.** Wer eine Grenze ändert, schreibt die gemessenen Werte
   und die Begründung in den Testkommentar und in den Bericht. Abschnitt 3.4 regelt das genau.
4. **Lange Läufe im Hintergrund** mit Protokolldatei, wie in `CLAUDE.md` beschrieben (`setsid nohup … > log 2>&1 &`).
   `test_curved_layered` ist der schwerste Test: Er rechnet viele Körper mit 2 × 720 Elementen nacheinander, braucht
   mehrere GB und auf dem Mac mit 6 Threads rund eine halbe Stunde.
5. **Keine Laufzeiten vom Mac übernehmen.** Alle Zeiten in Berichten und Doku stammen von diesem Server. Nenne Prozessor,
   Kernzahl, Compiler und Version.
6. **Die Python-Stubs** (`bindings/python/cliffordbem/_cbem.pyi`) werden erzeugt, nicht von Hand geändert (Abschnitt 3.3).

---

## 2. Ausgangslage

### 2.1 Repository und Branch

`github.com/PhotonPower/CliffordBem`, Branch **`main`**. Die zwölf Commits über `47eb0ca` kamen mit dem Branch `v0.75-chirale-duennschicht` per Merge auf
`main` (ungetestet für v0.70–v0.75):

| Commit | Version | Inhalt | Teststand vom Mac |
|---|---|---|---|
| `7a5158a` | v0.64 | ACA auf Quadraturpunkten für gekrümmte Elemente (`HMatrixParams::point_aca`, Voreinstellung **aus**) | gelaufen |
| `4dbf318` | v0.65 | Nahfeld und Kräfte im Außenraum geschichteter gekrümmter Körper (`exterior_mesh`, `exterior_trace`, `solve_rhs`) | gelaufen |
| `0489883` | v0.66 | Felder in Kernen und Schichten (`near_field`, `locate`, `region_representation`); `tools/mie_nearfield.py` rechnet auch innen | gelaufen |
| `2b82435` | v0.67 | Dipole in Schichten, im Kern und außen (`solve_dipole`, `dipole_rates`, `dipole_near_field`, `project_point_source_curved`) | gelaufen |
| `ac627d5` | v0.68 | Typ-Stubs für Python (`_cbem.pyi`, `py.typed`, `tools/make_stubs.py`, `test_type_stubs`) | gelaufen |
| `9c10b83` | v0.69 | Dipole in chiralen Gebieten (`chiral_dipole_field`, `free_dipole_im`) | gelaufen, volle Suite 31/31 |
| `8f5e08e` | v0.70 | Dipolraten im chiralen Außenraum (je Helizitätskanal) | **nur Prüfprogramm** |
| `5fde86b` | v0.71 | Kräfte bei beliebiger Anregung (Feldauswerter, `emitter_force`, `radiated_momentum`) | **nur kompiliert** |
| `e5725ed` | v0.72 | Dipolkraft im chiralen Medium (`free_dipole_recoil`) | Formeln per Prüfprogramm, BEM-Teil **nie** |
| `04be624` | v0.73 | Dünne Schichten erster Ordnung auf gekrümmten Elementen (`add_thin_coating`, Kantenterme) | **nur Prüfprogramm** |
| `1493c1b` | v0.74 | Felder in Kernen und Schichten für ebene Elemente (`LayeredScatteringProblem`) | **nur Prüfprogramm** |
| `ad41581` | v0.75 | Chirale dünne Schichten erster Ordnung | **nur Prüfprogramm** |

Ältere Branches (`v0.64-point-aca`, `v0.66-innenfelder`, `v0.69-chirale-dipole`, `v0.70-chiraler-aussenraum`,
`v0.71-kraefte-dipol`, `v0.72-chirale-dipolkraft`, `v0.73-duennschicht-gekruemmt`, `v0.74-innenfelder-eben`, `v0.75-chirale-duennschicht`)
sind Vorstufen ohne Abzweigung und vollständig in `main` enthalten. Arbeite nur auf `server-pruefung-v0.75`. Falls du schon nach einer älteren Anweisung auf
einem davon gearbeitet hast, übernimm deine Commits mit `git merge` oder `git cherry-pick`.

### 2.2 Hintergrund zum Lesen

- `CLAUDE.md`: Konventionen, Aufbau, Stolperfallen, offene Aufgaben.
- `docs/results_curved.md`: Herleitungen und Prüfungen der gekrümmten Elemente, darunter die Abschnitte v0.64 bis v0.75 am
  Ende der Datei.
- `docs/results_coated.md`, letzter Abschnitt: v0.74 (ebene Elemente).
- `docs/results_dipole.md`, letzter Abschnitt: chiraler Dipol.

### 2.3 Wichtige Eigenheiten der neuen Versionen

- **v0.64:** Die ACA läuft auf den vier Kernwerten G = (s, v z) zwischen den 7-Punkt-Regeln statt auf den sieben
  Komponenten je Elementpaar. Darstellung, Nachkompression und Produkt bleiben gleich. Die Voreinstellung ist aus; über
  sie entscheidest du in Phase B.
- **v0.70/v0.72:** Zur Helizität s im Sinne von `circular_polarization` gehören der Projektor P_σ mit σ = −s und
  k_s = ω(n + sχ) = `Medium::k(ω, σ)`.
- **v0.73/v0.75:** Die dünne Schicht ist eine Galerkin-Korrektur J_eff = J_G + L_G. Die Flächenableitungen brauchen
  **Kantenterme**, die benachbarte Elemente koppeln (`CurvedCoupling`). Ohne sie versagt das Verfahren (siehe Stolperfallen
  in `CLAUDE.md`).
- **v0.74:** Die Python-Überladung von `LayeredScatteringProblem.near_field` mit `IncidentField` steht absichtlich in
  `bind_sources.cpp`, weil `IncidentField` erst dort registriert ist.

---

## 3. Phase A: Bauen und volle Testsuite

### 3.1 Umgebung und Bau

```bash
git fetch origin && git checkout main && git pull && git checkout -b server-pruefung-v0.75
python3 -m venv ~/venv-cbem && . ~/venv-cbem/bin/activate
pip install pybind11 numpy scipy pybind11-stubgen mypy
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCBEM_BUILD_PYTHON=ON \
      -DPython_EXECUTABLE=$(which python) -DPython3_EXECUTABLE=$(which python)
cmake --build build -j 2>&1 | tee build.log
grep -E "warning|error" build.log      # erwartet: nichts (auf dem Mac ohne Warnungen)
```

Gib `Python3_EXECUTABLE` mit, sonst nimmt `test_glmt` womöglich eine System-Python ohne NumPy.

### 3.2 Volle Suite

```bash
OMP_NUM_THREADS=1 setsid nohup ctest --test-dir build -j <Kernzahl> --output-on-failure --timeout 7200 > ctest.log 2>&1 &
```

Erwartet: **31/31**. Sieh dir neben dem Ergebnis die Ausgaben der Tests an (`ctest --test-dir build -V -R <name>` oder das
Programm direkt starten) und vergleiche sie mit 3.4.

### 3.3 Zusätzliche Prüfungen

```bash
python tools/mie_nearfield.py           # Selbsttests der Innenfelder: ebene Welle 2e-15, Stetigkeit an der Goldkugel ~3e-9
PYTHONPATH=build/python python tools/make_stubs.py --check
```

`make_stubs.py --check` meldet „veraltet“, wenn eine andere Version von pybind11 oder pybind11-stubgen andere Signaturen
erzeugt; die Stubs stammen von pybind11 3.1.0 und pybind11-stubgen 3.0.0. Dann:
1. Erzeuge sie neu: `PYTHONPATH=build/python python tools/make_stubs.py`.
2. Prüfe den Unterschied mit `git diff`.
3. Sind es nur Formatierung oder Typschreibweise, committe sie (`Stubs mit pybind11 X neu erzeugt`). Fehlen echte Namen
   oder Signaturen, ist das ein Fehler in der Anbindung: untersuchen und berichten.

### 3.4 Erwartungswerte je Testteil und Umgang mit Abweichungen

**Bereits gelaufene Teile** (Mac, Apple clang 21). Abweichungen ab der dritten gültigen Stelle sind Plattformrauschen
(andere Rundung, FMA, Bibliotheksfunktionen). Größere Abweichungen untersuchst du, bevor du weitermachst.

| Test, Teil | Größe | Mac |
|---|---|---|
| `test_curved` (10) | Produktfehler Punkte / Elementpaare gegen ε = 10⁻¹⁰, 720 Elemente, k außen; k innen | 3,5·10⁻⁸ / 3,6·10⁻⁸; 1,4·10⁻⁸ / 1,4·10⁻⁸ |
| `test_curved` (10) | Rang Punkte / Elementpaare; Speicherverhältnis; σ_ext Gold 320 Punkte gegen Elementpaare | 12,5/12,5 und 12,9/12,9; 1,000; 7,9·10⁻⁹ |
| `test_curved_layered` (6) | Nahfeld Kern-Schale gegen Mie, 320 / 720 je Fläche; Strahlungsdruck | 0,763 % / 0,190 %; −0,108 % / −0,023 % |
| `test_curved_layered` (6) | `solve_rhs` gegen `solve_plane_wave`; zwei Körper gegen `CurvedScatteringProblem` | 1,6·10⁻¹⁵; 2·10⁻¹⁵ |
| `test_curved_layered` (7) | Goldkugel innen gegen Mie, 320 / 720 | 0,190 % / 0,040 % |
| `test_curved_layered` (7) | Kern-Schale Glas und chiral, 2 × 720: Stetigkeit E_t / H_t; Nullfeld | 4,3·10⁻³ / 1,4–1,5·10⁻³; 8,9·10⁻⁵ |
| `test_curved_layered` (8) | Dipol außen bei 1,3, 720, gegen Mie: radial / tangential gesamt | +0,382 % / +3,935 % |
| `test_curved_layered` (8) | Dipol in neutraler Schale, 2 × 720: radial / tangential; gegen außen | +0,448 % / +4,318 %; +0,07 % / +0,37 % |
| `test_curved_layered` (8) | verlustfreie Kugel: nicht strahlend / gesamt, Dipol in Schale / Kern; Reziprozität | 6,9·10⁻³ / 5,0·10⁻⁵; 1,8·10⁻² / 2,1·10⁻³ |
| `test_curved_layered` (9) | chirale Schale: Absorption; Raten gerade / g_lum ungerade in χ; χ → 0; Helizitätsdipol | −6,9·10⁻³; 2,7·10⁻⁸ / 1,0·10⁻⁷; 2,3·10⁻⁸; g_lum −2 / −2 |
| `test_dipole` (chirales Feld) | χ = 0 gegen `dipole_field`; Maxwell-Residuum; Energiebilanz | 4,7·10⁻¹⁶; 6·10⁻¹⁰; 4·10⁻¹⁵ |

**Zum ersten Mal laufende Teile.** Hier gibt es noch keinen Testlauf, nur Werte aus kleinen Prüfprogrammen. Einige
Grenzen sind vor dem ersten Lauf geschätzt. **Ein Fehlschlag hier ist kein Plattformrauschen.**

| Test, Teil | Prüft | Werte aus dem Prüfprogramm (Mac) | Grenze im Test |
|---|---|---|---|
| `test_curved_layered` (10) | chiraler Außenraum (χ = 0,05), 320 Elemente: unsichtbare Kugel Raten 1, g_lum = frei; Glaskugel nicht strahlend; Symmetrie; χ → 0; Reziprozität | < 10⁻⁸, 4·10⁻⁶; ≤ 8·10⁻⁶; 3·10⁻⁹; 4·10⁻¹⁰; Reziprozität **nie gemessen** | 10⁻⁸/10⁻⁴; 10⁻⁴; 10⁻⁶; 10⁻⁶; 10⁻³ |
| `test_curved_layered` (11a) | Kraft ebene Welle: neuer Auswerter gegen den Weg über `exterior_trace` | – | 10⁻¹² |
| `test_curved_layered` (11b, c) | Impulsbilanz F_Körper + F_em + Π = 0 (Dipol außen, 720) und Kraft auf alles in der Kugel = −Π (Dipol in der Schale) | **nie gemessen**; ebene Elemente erreichen 2–5·10⁻⁴ | 10⁻² **geschätzt** |
| `test_curved_layered` (11d) | chirales Wasser: Π numerisch = `free_dipole_recoil`, F_em + Π = 0 (unsichtbare Kugel, zirkularer Dipol); Impulsbilanz Glaskugel | Formeln gegen Minkowski-Tensor 6·10⁻¹⁴ bzw. 4·10⁻¹²; BEM **nie gemessen** | 10⁻⁶ / 10⁻⁴; 10⁻² **geschätzt** |
| `test_curved_layered` (12) | dünne Schicht Glas auf Gold: leere Schicht bitgleich; Steigung bei d = 0,002 (320); Wirkung d = 0,01 bei f = 0 / f = 1 (720) | Steigung 8,919 (Mie 8,873); +1,8 % / −0,36 % (bei 1 280 Elementen) | 1 %; 4 % / 1 % |
| `test_curved_layered` (13) | chirale dünne Schicht (χ = 0,1): CD bei d = 0,01, f = 0 / f = 1 (720); neutrale Schicht im chiralen Wasser | −4,8 % / +1,4 %; 2·10⁻¹⁵ | 8 % / 3 %; 10⁻¹² |
| `test_layered` (6) | ebene Elemente: Goldkugel innen gegen Mie, 1 280 / 5 120; Außenpunkt bitgleich; Nullfeld | 1,67 % / 0,42 %; 0; 2·10⁻⁴ | 3 % / 0,8 %, Faktor > 3; bitgleich; 10⁻³ |
| `test_dipole` (chirale Kraft) | Rückstoß und Wechselwirkung gegen Minkowski-Tensor | 6·10⁻¹⁴; 4·10⁻¹² (als Prüfprogramm gelaufen) | 10⁻¹²; 10⁻¹⁰ |
| `test_python` | 24 Tests, neu: Prüfungen in `test_curved_layered` (v0.70–v0.75) und `test_layered_interior_fields` | – | – |

**Wenn ein Test fehlschlägt, so vorgehen:**

1. **Ausgabe lesen.** Jeder Testteil druckt die gemessenen Werte. Vergleiche sie mit der Tabelle.
2. **Plattform oder Fehler?**
   - Gemessener Wert wie der Mac-Wert (gleiche Größenordnung, Abweichung erst ab der dritten Stelle), aber knapp über
     der Grenze: Die Grenze war zu eng. Setze sie auf etwa das Doppelte des gemessenen Werts und schreib die Werte von
     Mac und Linux in den Testkommentar.
   - Wert weit weg vom Prüfprogramm, falsches Vorzeichen, NaN, Absturz: **echter Fehler.** Suche die Ursache im Code der
     betreffenden Version, bevor du irgendetwas an Grenzen änderst.
3. **Geschätzte Grenzen (11b–d)** legst du nach der Messung fest: etwa das Doppelte des gemessenen Werts, mit Begründung
   im Kommentar. Liegt eine Impulsbilanz bei 10⁻² oder schlechter, ist das verdächtig, denn die ebenen Elemente erreichen
   2–5·10⁻⁴. Prüfe dann:
   - Konvergiert sie mit dem Netz? Dafür ein kleines Programm mit 320, 720 und 1 280 Elementen schreiben.
   - Ist eine Teilkraft unplausibel (Vorzeichen, Größenordnung)?
   - Liegt die Parallelfläche (Abstand 0,1) sauber zwischen Körper und Emitter?
4. **Fehlerbehebung** als eigener Commit: `Fix v0.7x: <Kurztitel>`, mit Ursache, Prüfung und Zahlen. Danach betroffene
   Tests und die volle Suite erneut laufen lassen. Ändert die Behebung Ergebnisse, die in `docs/results_curved.md` oder
   `CHANGELOG.md` stehen, die Zahlen dort nachtragen.
5. **Kannst du einen Fehler nicht klären,** markiere den Test nicht als bestanden und schalte ihn nicht ab. Beschreibe
   den Fehler genau im Bericht und im PR: Messwerte, Vermutung, was du ausgeschlossen hast.

**Platzhalter, die du mit Messwerten füllst** (in `docs/results_curved.md`):
- Abschnitt „Dipolraten im chiralen Außenraum (v0.70)“, Zeile „Reziprozität im chiralen Wasser“: „noch nicht gemessen“
  ersetzen.
- Abschnitt „Kräfte bei beliebiger Anregung (v0.71)“ und „Dipolkraft im chiralen Medium (v0.72)“: gemessene Impulsbilanzen
  nachtragen, „noch nicht gelaufen“ entfernen.
- Abschnitte v0.73 und v0.75 sowie `docs/results_coated.md` (v0.74): „noch nicht gelaufen“ durch die Werte des Testlaufs
  ersetzen.
- In `CHANGELOG.md` die Hinweise „noch nicht gelaufen“ der Zeilen 0.70–0.75 durch das Ergebnis ersetzen.

Commit für Phase A, wenn alles grün ist: `Tests v0.70-v0.75 auf Linux: Grenzen nach Messung, Platzhalter gefuellt`
(Fehlerbehebungen jeweils vorher als eigene Commits).

---

## 4. Phase B: ACA auf Quadraturpunkten (v0.64) messen und entscheiden

### 4.1 Messung

Das Messprogramm liegt bereit, `prototype/curved/point_aca_build.cpp`; die Kopfzeilen erklären das Bauen. Es baut je
Wellenzahl die H-Matrix mit beiden Verfahren je dreimal und nimmt die kleinste Zeit. Es misst Rang, Speicher und optional
den Produktfehler gegen ε = 10⁻⁸ und löst dann das ganze Streuproblem der Goldkugel mit beiden Verfahren.

```bash
g++ -std=c++17 -O3 -fopenmp -DCBEM_USE_OPENMP -Iinclude prototype/curved/point_aca_build.cpp build/libcbem.a -o point_aca_build
OMP_NUM_THREADS=1  ./point_aca_build 8 --error
OMP_NUM_THREADS=1  ./point_aca_build 16
OMP_NUM_THREADS=12 ./point_aca_build 8 --error
OMP_NUM_THREADS=12 ./point_aca_build 16
./point_aca_build 16                       # alle Kerne, falls mehr als 12
./point_aca_build 24                       # 11 520 Elemente, alle Kerne, falls Zeit und Speicher reichen
```

- n = 8 sind 1 280 Elemente, n = 16 sind 5 120.
- Lass jede Konfiguration **zweimal** laufen. Weichen die Zeiten um mehr als 5 % ab, ist der Rechner nicht ruhig: Ursache
  suchen (andere Jobs, Frequenzskalierung), dann neu messen.
- Erwartung aus einer früheren Messung (`docs/results_curved.md`, „Messung: H-Matrix-Aufbau gekrümmter Elemente“): etwa
  −20 % auf die H-Matrizen und etwa −10 % auf den ganzen Aufbau. Ein grober Lauf auf dem Mac zeigte 6–9 % auf einem Kern;
  er ist nicht belastbar und gehört nicht in Berichte. Dem Nutzer reichen 10 %, weil das Programm oft läuft.

### 4.2 Entscheidungsregel

**Zuerst die Genauigkeit**, sonst nichts weiter:
- Produktfehler mit Punkten höchstens das 1,5-Fache von Elementpaaren,
- mittlerer Rang und Speicher innerhalb von 5 %,
- σ_ext zwischen beiden Verfahren höchstens 10⁻⁷ relativ.

Ist eine Bedingung verletzt, bleibt die Voreinstellung aus, und du beschreibst die Abweichung.

**Dann die Zeit der H-Matrizen** (Zeilen „H-Matrix … min von 3“, beide Wellenzahlen zusammen):

| Gewinn bei n = 16, mit einem Kern **und** mit 12 Threads | Entscheidung |
|---|---|
| ≥ 10 %, und in keiner Konfiguration langsamer | einschalten: `p.point_aca = true` in `curved_hmatrix_params()` (`include/cbem/hmatrix/curved_hmatrix.hpp`) |
| 3–10 %, in keiner Konfiguration langsamer | einschalten, die kleine Wirkung offen dokumentieren |
| < 3 % oder in einer Konfiguration langsamer | aus lassen, Zahlen dokumentieren, in `CLAUDE.md` vermerken, dass es sich hier nicht lohnt |

Nach dem Einschalten erneut laufen lassen: `test_curved`, `test_curved_layered`, `test_curved_near_field`, `test_gmsh`,
`test_python` (alle mit `OMP_NUM_THREADS=1`). Teil (10) von `test_curved` vergleicht beide Verfahren ausdrücklich und
bleibt so. Die Mie-Abweichungen in `test_curved` (4) und `test_curved_layered` (3) dürfen sich höchstens in der siebten
Stelle ändern. Größere Änderungen zeigen, dass die Voreinstellung doch Ergebnisse verschiebt: zurücknehmen und berichten.

Commit: `v0.64: Voreinstellung point_aca nach Messung` bzw. `Messung: ACA auf Quadraturpunkten` (wenn sie aus bleibt).

---

## 5. Phase C: Wohin geht beim Lösen die Zeit? (nur messen, nichts umbauen)

Laut `CLAUDE.md` kostet das Lösen gekrümmter Elemente so viel wie der Aufbau. Für den Nutzer zählt die Summe, weil das
Programm oft läuft. Auf dem Mac war das Lösen bei 5 120 Elementen sogar länger als der Aufbau; dort lag das wohl am
Speicher und ist nicht übertragbar.

Schreibe `prototype/curved/solve_profile.cpp` nach dem Muster von `prototype/curved/build_profile.cpp`. Miss für die
Goldkugel (ε = −11 + 1,2i, ωa = 0,5) mit n = 8 und 16, wenn möglich 24, jeweils mit einem Kern und mit allen Kernen:

1. Aufbau, Lösen, Zahl der GMRES-Iterationen, Zeit je Iteration.
2. Zeit eines Produkts `CurvedHMatrix::apply` je Wellenzahl, wiederholt gemessen, mit Median.
3. Speicher der dichten und der Niedrigrangblöcke (`HStats::entries_dense`, `entries_lowrank`, `entry_bytes`). Daraus die
   effektive Bandbreite eines Produkts in GB/s, zum Vergleich die Speicherbandbreite des Rechners aus einem einfachen
   Kopiertest (großes Feld kopieren, GB/s messen).
4. Welcher Anteil einer Iteration nicht im H-Matrix-Produkt liegt: Transmissionsabbildung, Vorkonditionierer, GMRES.
5. Skalierung des Produkts mit der Threadzahl (1, 2, 4, 8, alle).

Ziel ist eine belastbare Aussage:
- Ist das Produkt durch die Speicherbandbreite oder durch die Rechnung begrenzt?
- Wo liegt der größte Hebel für das Lösen?
- Wie viel ließe sich dort grob gewinnen?

**Baue nichts um.** Ein Vorschlag gehört in den Bericht und als neuer Punkt in die offenen Aufgaben in `CLAUDE.md`.

Commit: `Messung: Loesen gekruemmter Elemente` (Prototyp und Doku).

---

## 6. Phase D: Dokumentation

- `docs/results_curved.md`, Abschnitt „ACA auf Quadraturpunkten (v0.64)“: den Absatz „Laufzeit“ durch die Tabelle aus
  Phase B ersetzen (Rechner, Compiler, Threads) und die Entscheidung mit Begründung nennen.
- `docs/results_curved.md`: neuer Abschnitt „Messung: Lösen gekrümmter Elemente (nach v0.75)“ mit den Ergebnissen aus
  Phase C und dem Schluss.
- `CLAUDE.md`, „Offene Aufgaben“:
  - Punkt 1 mit den gemessenen Zahlen aktualisieren.
  - Das Ergebnis aus Phase C als neuen Punkt eintragen, eingeordnet nach dem gemessenen Hebel.
- Bei eingeschalteter Voreinstellung zusätzlich:
  - `CHANGELOG.md`, Zeile 0.64: „zunächst aus“ ersetzen,
  - der Kommentar zu `curved_hmatrix_params()`,
  - die Modulzeile hmatrix in `docs/ARCHITECTURE.md`.
- Platzhalter aus Phase A (Abschnitt 3.4), falls noch nicht erledigt.
- Nach jeder Änderung an der Python-Anbindung: `tools/make_stubs.py` laufen lassen und die Stubs mit committen.

---

## 7. Phase E: Abschluss

```bash
git push -u origin server-pruefung-v0.75
gh pr create --base main --head server-pruefung-v0.75 \
  --title "Linux-Pruefung v0.64-v0.75: Testlauf, Korrekturen, Messungen ACA auf Quadraturpunkten und Loesen" \
  --body-file pr.md
```

Die PR-Beschreibung (`pr.md`) enthält:
1. eine Übersicht deiner Commits (Korrekturen, Grenzen, Messungen, Doku) in je einer Zeile,
2. die Testergebnisse auf Linux (Suite, erste Läufe der Teile 10–13 und `test_layered` 6 mit den gemessenen Werten,
   geänderte Grenzen mit Begründung, Fehlerbehebungen),
3. die Tabellen aus Phase B und C und die Entscheidung zu `point_aca`,
4. offene Punkte.

**Mergen, wenn grün.** Der Nutzer hat den Merge freigegeben, aber nur unter allen diesen Bedingungen:

1. Die volle Suite auf Linux ist grün: `OMP_NUM_THREADS=1 ctest --test-dir build --output-on-failure` meldet
   „100% tests passed“ (31 von 31), auf dem letzten Commit des Branches, frisch gebaut.
2. `tools/make_stubs.py --check` meldet „Stub-Datei aktuell“.
3. Jede geänderte Grenze ist nach Abschnitt 3.4 begründet: Ursache verstanden, Messwerte im Testkommentar und im PR.
   Eine Grenze, die nur gelockert wurde, damit der Test besteht, zählt **nicht** als grün.
4. Kein echter Fehler ist offen. Ein Fehler, den du gefunden, aber nicht behoben hast, verhindert den Merge.
5. Der PR ist mergebar (`gh pr view --json mergeable` ergibt `MERGEABLE`), `main` ist seit dem Abzweig nicht weitergelaufen
   oder der Merge ist konfliktfrei.

Phase B und C müssen dafür nicht fertig sein; ihre Ergebnisse dürfen in einem späteren PR folgen. Sind alle Bedingungen
erfüllt:

```bash
gh pr merge --merge
```

Mit `--merge`, nicht `--squash` oder `--rebase`: Die Versions-Commits v0.64–v0.75 bleiben einzeln in der History. Den
Branch nicht löschen (ohne `--delete-branch` bleibt er stehen). Prüfe danach mit `git fetch && git log --oneline -3 origin/main`, dass der Merge-Commit auf `main`
liegt.

Ist auch nur eine Bedingung nicht erfüllt: **nicht mergen.** Lass den PR offen, schreibe in den PR und in den Bericht,
welche Bedingung fehlt und warum. Dann entscheidet der Nutzer.

---

## 8. Bericht an den Nutzer

Kurz, mit Zahlen, in dieser Reihenfolge:

1. Volle Suite auf Linux: bestanden oder nicht, mit den Fehlerausgaben. Welche der zum ersten Mal laufenden Teile
   bestanden sofort, welche brauchten eine Grenze (mit Messwert), welche zeigten einen echten Fehler (Ursache,
   Behebung).
2. Tabelle Phase B: je n und Threadzahl die H-Matrix-Zeit beider Verfahren, Gewinn in %, Rang, Speicher, Produktfehler,
   σ-Differenz, Aufbau und Lösen des ganzen Problems. Dazu die Entscheidung nach 4.2.
3. Tabelle Phase C und die Aussage, wo beim Lösen der Hebel liegt, mit grober Schätzung des möglichen Gewinns.
4. Link zum Pull Request und ob er gemergt ist. Wenn nicht: welche Bedingung aus Abschnitt 7 fehlt.
5. Alles, was unerwartet war oder was du nicht klären konntest.

---

## Anhang: Nützliches

- Einzelnen Test mit Ausgabe: `OMP_NUM_THREADS=1 ./build/test_curved_layered` (druckt alle Teilergebnisse; am Ende
  „alle Pruefungen bestanden“ oder die Zahl der Fehler).
- Python-Tests einzeln: `PYTHONPATH=build/python CBEM_TOOLS_DIR=$PWD/tools OMP_NUM_THREADS=1 python bindings/python/tests/test_python.py`.
- Mie-Referenzen: `tools/mie_coated.py` (geschichtet), `tools/mie_chiral_layered.py` (chiral geschichtet),
  `tools/mie_nearfield.py` (Nahfeld außen und innen), `tools/mie_dipole.py` (Dipolraten), `tools/mie_force.py`
  (Strahlungsdruck).
- Typprüfung der Stubs (optional): ein kleines Skript mit `import cliffordbem as cb` gegen `mypy` prüfen. Erwartet sind
  keine Meldungen aus `_cbem.pyi`.
- Frühere Anpassung für macOS: PR #3 auf `main` hat drei Toleranzen gelockert (Spiegelsymmetrie in `test_optical_force`
  und `test_curved_layered` (4), Python-gegen-C++-Rundung in `test_python`). Auf Linux sollten sie mit Abstand bestehen.
