# Arbeitsanweisung 2: CliffordBem v0.76–v0.82 auf dem Linux-Server prüfen (PR #5)

Diese Datei liegt im Wurzelverzeichnis des Branches `v0.76-zweitor-gekruemmt` (Pull Request #5). Sie ist der zweite Auftrag
nach `ARBEITSANWEISUNG_SERVER.md` (auf `main`, v0.64–v0.75). Lies beide ganz, bevor du etwas startest; die Regeln der ersten
(Abschnitt 1) gelten auch hier, mit den Änderungen unten. Außerdem brauchst du das Repository und seine `CLAUDE.md`.

Du hast Zugriff auf GitHub (`git`, `gh`). Prüfe zu Beginn `gh auth status`.

---

## 0. Kurzfassung

Auf PR #5 liegen sieben Versionen und eine Messung, entstanden auf dem Mac (8 GB). Dort liefen nur einzelne Tests, nie die
volle Suite:

| Version | Inhalt | auf dem Mac gelaufen |
|---|---|---|
| v0.76 | Zweitor auf gekrümmten Elementen (`CurvedTwoPortProblem`, `curved_dirac_operator`) | `test_curved_twoport`, Python |
| v0.77 | Felder in Kern und Schichten des Zweitors; `tools/mie_nearfield.py: fields_layered_inside` | ebenso |
| v0.78 | Dipole außen und im Kern im Zweitor (in Schichten abgelehnt); `curved_dipole_rates` herausgelöst | ebenso; Herauslösung bitgleich geprüft |
| v0.79 | Kräfte im Zweitor; `emitter_force_from_gradient`, `curved_radiated_momentum` herausgelöst | ebenso; bitgleich geprüft |
| v0.80 | Vorkonditionierer des Zweitors (innere Schritte, tanh als Chebyshev-Polynom), `fgmres` | `test_curved_twoport`, `test_gmres`, Python |
| (Messung) | Calderón-Vorkonditionierung – ohne Gewinn, nur Doku und `prototype/curved/calderon_*` | – |
| v0.81 | Statische Nahanteile gekrümmter Elemente, **Voreinstellung** (`CurvedNearParams::static_split`) | `test_curved`, `test_curved_near_field`, `test_curved_twoport`, `test_curved_layered`, Python (Teile) |
| v0.82 | Zwischenspeicher `CurvedNearCache` für alle gekrümmten Klassen | `test_curved`, Python (Teile) |

**Wichtig:** v0.81 ändert die Voreinstellung **aller** Rechnungen mit gekrümmten Elementen (Nahblöcke um bis zu etwa 10⁻⁶,
σ um 10⁻⁸–10⁻⁷). Deshalb muss hier die **volle Suite** laufen, nicht nur die neuen Tests.

Deine Arbeit, in dieser Reihenfolge:

| Phase | Inhalt | Ergebnis |
|---|---|---|
| A | Stand mit `main` abgleichen, bauen, volle Suite | alle Tests grün oder Fehler mit Ursache |
| B | Die drei bekannten Fehlschläge in `test_curved_layered` klären (Abschnitt 4) | Ursache, Behebung oder ehrlicher Befund |
| C | Bericht an den Nutzer, PR #5 kommentieren, **mergen, wenn grün** (Abschnitt 5) | Bericht, PR-Kommentar, Merge-Commit |

**Keine Laufzeiten messen.** Der Server ist ein Mehrbenutzer-Rechner; Zeiten dort sind nicht aussagekräftig (Entscheidung des
Nutzers). Zahlen in Berichten sind Genauigkeiten, Iterationen und Operationszahlen.

---

## 1. Abweichende Regeln

1. **Branch:** Arbeite direkt auf `v0.76-zweitor-gekruemmt` (dem Branch von PR #5). Neue Commits ja, History umschreiben nein
   (kein `--force`, kein `rebase` gepushter Commits). Nichts auf `main`.
2. **Mergen nur, wenn grün** (Bedingungen in Abschnitt 5). Schreibe dein Ergebnis in jedem Fall als Kommentar in PR #5
   (`gh pr comment 5`).
3. Ist der erste Auftrag schon abgeschlossen und sein PR in `main` gemergt, übernimm `main` mit `git merge origin/main` in
   diesen Branch (keine Umschreibung) und löse Konflikte. Konflikte sind vor allem in `CHANGELOG.md`, `CLAUDE.md`,
   `README.md`, `docs/results_curved.md` zu erwarten: beide Seiten behalten, Versionen absteigend ordnen. Läuft der erste
   Auftrag noch, arbeite ohne `main`-Abgleich und vermerke das im Bericht.
4. Alles Weitere wie in `ARBEITSANWEISUNG_SERVER.md` Abschnitt 1: `CLAUDE.md` lesen, Commit-Autor, ctest mit
   `OMP_NUM_THREADS=1`, keine Toleranz ohne verstandene Ursache lockern, lange Läufe im Hintergrund mit Protokoll.

---

## 2. Phase A: Bauen und volle Suite

```bash
git fetch origin && git checkout v0.76-zweitor-gekruemmt && git pull
# ggf. Abschnitt 1, Punkt 3: git merge origin/main
python3 -m venv ~/venv-cbem && . ~/venv-cbem/bin/activate      # falls noch nicht vorhanden
pip install pybind11 numpy scipy mpmath pybind11-stubgen mypy
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCBEM_BUILD_PYTHON=ON \
      -DPython_EXECUTABLE=$(which python) -DPython3_EXECUTABLE=$(which python)
cmake --build build -j 2>&1 | tee build.log; grep -E "warning|error" build.log    # erwartet: nichts
OMP_NUM_THREADS=1 ctest --test-dir build --output-on-failure -j <Kerne> 2>&1 | tee ctest.log
PYTHONPATH=build/python python3 tools/make_stubs.py --check
```

`mpmath` braucht `tools/mie_dipole.py: rates_mp` (Mie-Werte nahe an der Kugel). Erwartet: **32 Tests**. Neu gegenüber dem
ersten Auftrag ist `test_curved_twoport`. Bei mir (Mac, 4 Threads) bestanden: `test_curved`, `test_curved_near_field`,
`test_curved_twoport`, `test_gmres` und die Python-Funktionen `test_curved_spectrum_static`, `test_curved_twoport`,
`test_curved_elements`, `test_type_stubs`. `test_curved_layered` hat drei Fehlschläge (Abschnitt 4). Die volle Suite lief
nie.

### 2.1 Erwartete Werte (Mac, Voreinstellung seit v0.81)

`test_curved_twoport` (Goldkern ε = −11 + 1,2i, ωa = 0,5, 320 Elemente je Fläche, falls nicht anders angegeben):

| Teil | Prüft | Wert auf dem Mac | Grenze |
|---|---|---|---|
| (1) | B_G gegen ∂_ν F einer ebenen Welle, 320 / 1 280 Elemente | stark 1,25·10⁻¹ / 6,4·10⁻² (Ordnung 0,96), schwach 5,6·10⁻⁵ / 3,8·10⁻⁶ (Ordnung 3,9) | Ordnung > 0,8 bzw. > 1,7 |
| (2) | neutrale Schicht d = 0,001 gegen homogen | 2,6·10⁻⁵ | 10⁻⁴ |
| (3) | Glas d = 0,05 / 0,2 gegen Aden–Kerker | +0,093 % / +0,029 % (47 / 58 It.) | 3·10⁻³, < 160 It. |
| (4) | d = 0,01 gegen Dünnschicht 1. Ordnung | 2,1·10⁻⁴ | 2·10⁻³ |
| (5) | chirale Schale: CD, Spiegelsymmetrie | −0,47 %, 2·10⁻⁹ | 2 %, 10⁻⁶ σ |
| (6) | Zerlegung einer Schicht; Oxid + Glas; chirale Schicht auf Abstandshalter | 1,1·10⁻⁴; +0,173 %; −0,32 % | 5·10⁻⁴; 3·10⁻³; 2 % |
| (7) | Glas d = 0,3 ungeteilt / drei Teilschichten | +0,489 % / −0,057 % | geteilt besser und < 3·10⁻³ |
| (8) | zwei Körper im Abstand 80 | 1,3·10⁻³ | 5·10⁻³ |
| (9) | Felder: Kern (Wasserschicht) 320/720; Glasschale 2 × 720 Kern/Schale/außen; Nullfeld | 0,262 / 0,061 %; 0,04 / 0,82 / 0,06 %; 5,9·10⁻⁴ / 1,4·10⁻⁴ | 1 / 0,3 %; 0,4 / 2 / 0,4 %; 2·10⁻³ |
| (10) | Dipol außen bei 1,3 (2 × 720) radial/tangential; verlustfreier Kern; Reziprozität | +0,686 / +3,43 %; 2,7·10⁻⁴; 2,3·10⁻⁴ | 1,5 / 6 %; 5·10⁻⁴; 10⁻³ |
| (11) | Kraft ebene Welle; Impulsbilanz Dipol außen / im Kern / chirales Wasser | 0; 3,2·10⁻⁴ / 1,1·10⁻³ / 3,0·10⁻³ | 10⁻¹²; 3·10⁻³ / 10⁻² / 10⁻² |
| (12) | Vorkonditionierer: Iterationen ohne → mit, σ gleich | 107 → 47, 1,5·10⁻⁸ | < 0,6-fach, 10⁻⁶ |

`test_curved` Teil (11): Nahblöcke aus statischen Anteilen gegen direkt 4,8·10⁻⁸ (k = 0,5), 1,1·10⁻⁶ (Gold), 4,5·10⁻⁷
(k = 1,5); σ statisch gegen direkt 1,6·10⁻⁷, zwei Körper 5,1·10⁻⁷; Zwischenspeicher 1 Netz, 1 Treffer. `test_gmres`:
FGMRES mit festem Vorkonditionierer gleich GMRES (gleiche Iterationen, Abstand 5·10⁻¹⁶).

**Bewertung von Abweichungen** wie in `ARBEITSANWEISUNG_SERVER.md` Abschnitt 3.4. Linux (GCC, x86) rundet anders als der
Mac (Apple clang, FMA); Unterschiede im Rauschen (10⁻⁸ und darunter) sind normal.

### 2.2 Bekannte Bitgleichheitsprüfungen

Mehrere Tests vergleichen bitgenau (z. B. `test_curved_layered` (12a): leere dünne Schicht gleich `add_body`). Das gilt nur
mit einem Thread (ctest setzt `OMP_NUM_THREADS=1`); mit mehreren Threads summiert die H-Matrix in nicht festgelegter
Reihenfolge. Läuft ein solcher Teil unter ctest nicht, ist das ein echter Befund.

---

## 3. Was sich durch v0.81 überall ändert

`CurvedNearParams::static_split = true` (Voreinstellung) rechnet die Nahpaare aller gekrümmten Operatoren aus statischen
Anteilen und einem glatten Rest (`docs/results_curved.md`, Abschnitt „Statische Nahanteile“). Erwartet: alle Tests mit
gekrümmten Elementen bestehen unverändert; Zahlen in den Ausgaben dürfen sich ab etwa der siebten Stelle ändern.

- Schlägt ein Test mit gekrümmten Elementen fehl, prüfe zuerst mit `static_split = false` (C++: `CurvedNearParams np;
  np.static_split = false;`, Python: `near.static_split = False`), ob v0.81 die Ursache ist. Wenn ja: Messwerte beider Wege in
  den Bericht; Grenze nur mit verstandener Ursache ändern.
- Python vergleicht an einigen Stellen Klassen bitgenau miteinander (z. B. `test_curved_layered`: ein Körper gleich
  `CurvedScatteringProblem` auf 10⁻¹⁰). Beide nutzen dieselbe Zerlegung; das sollte halten.

---

## 4. Phase B: Drei bekannte Fehlschläge in `test_curved_layered`

Auf dem Mac (4 Threads, nach v0.81) lief `test_curved_layered` zum ersten Mal ganz. Die Teile (8)–(10), (12b/c), (13)
bestanden mit denselben Zahlen wie vor v0.81. Drei Prüfungen schlugen fehl, alle **unabhängig von v0.81** (mit
`static_split = false` bitgleich):

### 4.1 (12a) leere dünne Schicht nicht bitgleich (−8,9·10⁻¹⁵)

Mit 4 Threads erwartet (Abschnitt 2.2). Unter ctest (ein Thread) sollte es bestehen. Wenn nicht: Ursache suchen.

### 4.2 (11d) Impulsbilanz im chiralen Wasser, Glaskugel: 0,10

Der Dipol bei 1,3 liegt nur 0,2 von der Parallelfläche (Kugel Radius 1, Abstand 0,1), deren Quadratur das Dipolfeld nicht
auflöst. Belegt (Mac, v0.79, Zweitor und exakte Formulierung mit denselben Werten): bei z = 1,3 und Parallelfläche 0,15 vom
Dipol beide Formulierungen 0,92–0,96, bei z = 1,5 beide 3,0·10⁻³. **Behebung:** Dipol im Testteil (d) auf `Vec3(0, 0, 1.5)`
setzen, dann laufen lassen und den gemessenen Wert in den Kommentar schreiben. Commit `Fix v0.72: Impulsbilanz im chiralen
Medium, Dipol weiter von der Integrationsflaeche`.

### 4.3 (11b) Impulsbilanz Dipol in der Schale: 0,20 – Ursache offen

Goldkern, Glasschale bis 1,2, Wasser außen, Dipol bei (0, 0, 1,1), 2 × 720 Elemente: Kraft auf die Kugel R = 1,5 gegen −Π.
Gemessen (Mac):

| | Ergebnis |
|---|---|
| Kugelradius R = 1,5 / 2 / 3 / 5 (ntheta 32 und 64 gleich) | 0,23 / 0,030 / 0,018 / 0,014 |
| Dipol im Kern derselben Geometrie, R = 1,5 | 1,4·10⁻⁴ |
| verlustfreier Kern (ε = 4), Dipol in der Schale / im Kern | 0,69 / 6,5·10⁻⁴ |
| Zweitor (v0.79), Dipol im Kern | 1,1·10⁻³ |

Die Bilanz ist für jedes Feld eine Identität, das außerhalb der Kugel die Maxwell-Gleichungen erfüllt: Kraft und Π kommen
aus derselben Außenspur (Nahfeld über `exterior_near_field_curved`, Fernfeld über `far_field_curved`). Dass der Fehler mit R
fällt, deutet auf ungenaue Nahfeldauswertung nahe der Schale (die Außenspur ist am Dipol spitz, 0,1 unter der Fläche). Die
verbleibenden 1,4 % bei R = 5 erklärt das nicht.

Vorgehen:

1. Reproduziere die Tabelle (Prüfprogramm nach dem Muster von `prototype/curved/`; `CurvedLayeredScatteringProblem`,
   `dipole_field_evaluator`, `force_on_sphere`, `radiated_momentum`).
2. Prüfe die Konsistenz von Nah- und Fernfeld derselben Spur direkt: Feld aus `exterior_near_field_curved` bei großem Radius
   (R = 20 … 50) gegen `far_field_curved` · e^{ikR}/R. Weicht das ab, liegt der Fehler in einer der beiden Auswertungen.
3. Hängt der Rest vom Netz ab (320 / 720 / 1 280 Elemente)? Vom Abstand des Dipols zur Außenfläche (1,05 / 1,1 / 1,15)?
4. Ist die Ursache gefunden und im Code: Behebung als eigener Commit `Fix v0.71: ...` mit Zahlen. Ist sie in der
   Testgeometrie (z. B. R zu klein): Testteil anpassen, Begründung in den Kommentar. Bleibt sie offen: Testteil unverändert
   lassen, Befund mit allen Messwerten in den Bericht.

---

## 5. Phase C: Bericht und PR

1. Kommentar in PR #5 (`gh pr comment 5 --body-file bericht.md`) mit:
   - Volle Suite auf Linux: bestanden oder nicht, mit Fehlerausgaben.
   - Abweichungen gegen Abschnitt 2.1 (nur, was über das Rauschen hinausgeht).
   - Ergebnis zu 4.1–4.3 mit Messwerten; Commits, die du gemacht hast.
   - Ob `main` übernommen wurde (Abschnitt 1, Punkt 3).
2. Dieselben Punkte kurz an den Nutzer.
3. Bei Änderungen an der Python-Anbindung die Stubs neu erzeugen (`tools/make_stubs.py`) und mit committen.

**Mergen, wenn grün.** Der Nutzer hat den Merge von PR #5 freigegeben, aber nur unter allen diesen Bedingungen:

1. Die volle Suite auf Linux ist grün: `OMP_NUM_THREADS=1 ctest --test-dir build --output-on-failure` meldet
   „100% tests passed“ (32 von 32), auf dem letzten Commit des Branches, frisch gebaut (nach einem etwaigen Merge von `main`).
2. `tools/make_stubs.py --check` meldet „Stub-Datei aktuell“.
3. Jede geänderte Grenze ist begründet (Ursache verstanden, Messwerte im Testkommentar und im PR). Eine Grenze, die nur
   gelockert wurde, damit der Test besteht, zählt **nicht** als grün. Das gilt besonders für 4.3: Bleibt die Ursache der
   Impulsbilanz in der Schale offen und schlägt der Testteil deshalb fehl, ist die Suite nicht grün.
4. Kein echter Fehler ist offen.
5. Der PR ist mergebar (`gh pr view 5 --json mergeable` ergibt `MERGEABLE`).

Dann `gh pr merge 5 --merge` (nicht `--squash`, nicht `--rebase`: die Versions-Commits bleiben einzeln) und mit
`git fetch && git log --oneline -3 origin/main` prüfen, dass der Merge-Commit auf `main` liegt. Fehlt auch nur eine
Bedingung: nicht mergen, im PR-Kommentar und im Bericht schreiben, welche und warum.

Keine Laufzeiten.
