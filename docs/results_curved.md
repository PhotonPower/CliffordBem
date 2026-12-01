# Gekrümmte Elemente: Messung (Stufe 1, v0.44), lineare Dichten (Stufe 2a, v0.45), quadratische Geometrie (Stufe 1b, v0.46), gekrümmte Elemente im Kern (Stufe 2b, v0.47), Gmsh-Netze zweiter Ordnung (v0.48), schnellere Nahquadratur (v0.49), schnellere H-Matrix (v0.50), schnellere Geometrie (v0.51), Gauß-Regeln in der Nahquadratur (v0.52), anisotropes Sauter-Schwab (v0.53), schnelleres H-Matrix-Produkt (v0.54), ACA-Toleranz (v0.56), gepaartes Sauter-Schwab und H-Matrix (v0.57), Nahfeld und Kräfte (v0.58), chirales Außenmedium (v0.59), Nahfeldkosten und Python-Felder (v0.60), ACA auf Quadraturpunkten (v0.64), Nahfeld und Kräfte für geschichtete Körper (v0.65), Felder in Kernen und Schichten (v0.66), Dipole in Schichten (v0.67), Dipole in chiralen Gebieten (v0.69), Dipolraten im chiralen Außenraum (v0.70), Kräfte bei beliebiger Anregung (v0.71), Dipolkraft im chiralen Medium (v0.72), dünne Schichten erster Ordnung (v0.73), chirale dünne Schichten (v0.75)

**Frage.** Lohnen gekrümmte Elemente? Vorab war geschätzt worden, dass der Fehler der Kugelstreuung zu rund 90 % aus der
Geometrie (eingeschriebenes Polyeder) stammt und gekrümmte Elemente ihn etwa zehnfach senken. Grundlage war ein Vergleich
mit Mie für eine Kugel gleichen Volumens. Diese Schätzung hat sich **nicht** bestätigt: Exakte Geometrie allein halbiert den
Fehler bei Glas und verdoppelt ihn bei Gold. Erst zusammen mit unstetig linearen Dichten sinkt der Fehler um zwei bis drei
Größenordnungen.

Skripte: `prototype/curved/curved_galerkin.py` (Messung), `prototype/curved/analyze.py` (Extrapolation, Tabellen);
Rohdaten: `results/curved_sphere_glass.csv`, `results/curved_sphere_gold.csv`. Der C++-Kern ist unverändert.

## Methode

Die Ikosaederkugel n entsteht durch radiale Projektion eines baryzentrischen Gitters auf den Ikosaederflächen. Das Gitter
n·m enthält alle Punkte des Gitters n, und die groben Kanten liegen auf denselben Großkreisen. Jedes gekrümmte grobe
Element J (Kugeldreieck) wird daher **exakt** von m² feinen ebenen Dreiecken i parkettiert.

- **Teilraum.** Stückweise konstante Dichten auf den gekrümmten Elementen: Basis P_iJ = √(a_i/A_J) (i ∈ J), A_J = Σ a_i,
  Spalten orthonormal. Unstetig lineare Dichten: je Element und Blade drei Funktionen (baryzentrische Koordinaten der
  Parametrisierung), auf dem feinen Netz als Mittelwerte je feinem Dreieck dargestellt (Mittelwert einer linearen Funktion
  = Wert im Schwerpunkt), je Element orthonormiert.
- **Galerkin-Projektion.** T_grob = Pᵀ T_fein P mit dem Transmissionsoperator T₁ des Kerns auf dem feinen Netz. Das erfasst
  die im Element variierende Normale, die im Cauchy-Operator und in der Transmissionsabbildung J steht. Rechte Seite
  Pᵀ b_fein, Streuspur P(h − b), Extinktion aus dem Fernfeld auf dem feinen Netz. GMRES mit dem Operator als
  Python-Funktion (`cb.gmres`), vorkonditioniert mit Pᵀ M_fein P.
- **Ebene Vergleichsgeometrie.** Die feinen Punkte werden zentral auf die Ebene ihres groben Dreiecks projiziert. Großkreise
  werden dabei zu Geraden, die Unterteilung bleibt konform; so entstehen ebene Elemente, gleich fein integriert.
- **Extrapolation m → ∞.** Die feinen Polyeder (gekrümmte Geometrie) und die Darstellung linearer Funktionen durch feine
  Konstanten nähern den Grenzfall mit einem Restfehler, der wie 1/m² fällt. Extrapoliert wird mit Q_∞ + c/m² + d/m⁴ aus den
  drei feinsten Punkten; die Abweichung zur Extrapolation mit c/m² aus zwei Punkten ist die angegebene Unsicherheit. Feine
  Netze bis 8 000 Dreiecke (Speichergrenze 3 GB), also m ≤ 5 bei 320, m ≤ 4 bei 500 und m ≤ 3 bei 720 groben Elementen.

Fälle wie in `results_scattering.md`: Glas ε = 2,25, ωa = 1 (Mie Q_ext = 0,215098); Gold ε = −11 + 1,2i, ωa = 0,5
(Mie Q_ext = 0,590018). Ebene Welle in z-Richtung, x-polarisiert; Voreinstellungen von `HMatrixParams` und `EntryParams`,
GMRES-Toleranz 10⁻⁸.

### Gegenproben

| Prüfung | Ergebnis |
|---|---|
| m = 1 gegen `ScatteringProblem` | bitgleich; bei 1 280 Elementen 0,211964 (Glas) und 0,600720 (Gold) wie in `results_scattering.md` |
| ebene Unterteilung, konstante Dichten, m = 1, 2, 3 (320 Elemente, Glas) | −5,6805 %, −5,6800 %, −5,6799 %: dieselbe Rechnung bis auf die Quadratur (5·10⁻⁶) |
| 1/m²-Gesetz (Glas, 320, gekrümmt/konstant) | aus m = 1, 2 vorhergesagt m = 3: +1,81 %, gemessen +1,85 %; Folge −5,68 / +0,64 / +1,85 / +2,28 / +2,48 % |
| jedes grobe Element enthält m² feine Dreiecke | geprüft (Zuordnung über den Kegel über dem Kugeldreieck) |

## Ergebnisse

Relativer Fehler von Q_ext gegen Mie; „eben/konstant“ ist die heutige Rechnung (m = 1), die übrigen Spalten sind nach
m → ∞ extrapoliert (Unsicherheit in Klammern; „2 P.“: nur zwei Punkte, ohne Unsicherheitsangabe).

**Glas** (ε = 2,25, ωa = 1)

| Elemente | eben/konstant (heute) | gekrümmt/konstant | eben/linear | gekrümmt/linear |
|---:|---:|---:|---:|---:|
| 320 | −5,681 % | +2,832 % (±0,002) | −6,163 % (±0,001) | **+0,013 %** (±0,002) |
| 500 | −3,680 % | +1,830 % (±0,001) | −4,000 % (±0,0001) | **+0,005 %** (±0,001) |
| 720 | −2,573 % | +1,278 % (±0,002) | −2,80 % (2 P.) | +0,001 % (2 P.) |
| 1 280 | −1,457 % | +0,72 % (2 P.) | – | – |

**Gold** (ε = −11 + 1,2i, ωa = 0,5)

| Elemente | eben/konstant (heute) | gekrümmt/konstant | eben/linear | gekrümmt/linear |
|---:|---:|---:|---:|---:|
| 320 | +7,306 % | +16,26 % (±0,02) | −5,79 % (±0,01) | **−0,073 %** (±0,006) |
| 500 | +4,684 % | +10,28 % (±0,01) | −3,87 % (±0,01) | **−0,023 %** (±0,002) |
| 720 | +3,246 % | +7,03 % (±0,01) | −2,73 % (2 P.) | −0,007 % (2 P.) |
| 1 280 | +1,814 % | +3,83 % (2 P.) | – | – |

**Modellabhängigkeit für gekrümmt/linear.** Der Grenzwert entsteht aus der Auslöschung großer Zahlen (Glas, 320 Elemente:
−1,45 / −0,65 / −0,36 / −0,23 % für m = 2…5). Mit acht Fehlermodellen (1/m²; 1/m² + 1/m⁴; 1/m + 1/m²; 1/m² + 1/m³;
jeweils mit und ohne m = 2) liegt er bei

| | 320 Elemente | 500 Elemente |
|---|---:|---:|
| Glas | +0,007 … +0,022 % | +0,003 … +0,008 % |
| Gold | −0,120 … −0,047 % | −0,037 … −0,017 % |

Die Aussage „höchstens etwa 0,02 % (Glas) bzw. 0,12 % (Gold) bei 320 Elementen“ hängt daher nicht am Modell.

## Deutung

1. **Die stückweise konstanten Dichten haben einen eigenen, großen Fehler.** Mit exakter Geometrie bleibt er allein übrig:
   +2,8 % (Glas) und +16 % (Gold) bei 320 Elementen. Bei Gold ist er besonders groß, weil die Oberflächenladung der
   plasmonischen Antwort stark variiert.
2. **Das eingeschriebene Polyeder kompensiert ihn teilweise.** Der Geometriefehler (sichtbar in eben/linear: −6,2 % bzw.
   −5,8 %) hat das entgegengesetzte Vorzeichen. Die beiden Fehler addieren sich aber nicht: −6,16 % + 2,83 % = −3,33 % gegen
   gemessen −5,68 % (Glas, 320); bei Gold +10,5 % gegen +7,3 %. Die Kompensation ist qualitativ, keine Zerlegung.
3. **Darum war die Volumenabschätzung irreführend.** Sie unterstellte, dass die BEM auf dem Polyeder fast exakt rechnet;
   tatsächlich enthält der Rest nach der Volumenkorrektur den Dichtefehler. Für Gold sagte sie die Verschlechterung durch
   exakte Geometrie sogar richtig voraus (Rest +3,6 % bei 1 280 Elementen, gemessen +3,8 %).
4. **Lineare Dichten allein helfen nicht**: Auf ebenen Elementen bleibt der Geometriefehler, der Fehler wird betragsmäßig
   bei Glas etwas größer (−6,2 % statt −5,7 %), bei Gold etwas kleiner (−5,8 % statt +7,3 %).
5. **Beides zusammen** senkt den Fehler bei 320 Elementen von 5,7 % auf höchstens 0,02 % (Glas, Faktor ≥ 250) und von
   7,3 % auf höchstens 0,12 % (Gold, Faktor ≥ 60).

**Konvergenzordnung.** Konstante Dichten konvergieren in allen drei Varianten mit O(h²) = O(N⁻¹) (gekrümmt/konstant, Glas:
2,83 % → 0,72 % von 320 auf 1 280 Elemente, Faktor 3,9). Gekrümmt/linear fällt deutlich schneller: von 320 auf 500
Elemente (N × 1,56) um den Faktor 2,6 (Glas) bzw. 3,2 (Gold), verträglich mit O(h⁴) = O(N⁻²). Das passt zur doppelten
Konvergenzordnung von Fernfeldfunktionalen in der Galerkin-BEM (h^{2(p+1)}: h² für konstante, h⁴ für lineare Dichten).
Die Ordnung ist aus zwei bis drei Netzen geschätzt und mit Vorsicht zu lesen.

**Aufwand, grob.** Gekrümmt/linear mit 320 Elementen hat 320 · 3 · 8 = 7 680 Unbekannte. Für denselben Fehler bräuchten
ebene Elemente mit konstanten Dichten (Fehler ≈ C/N, C aus 1 280 Elementen) bei Glas 90 000–150 000 Elemente (für
0,02 % bzw. 0,013 %), bei Gold je nach Modell 19 000–49 000 Elemente (0,12 % bzw. 0,047 %), also zwischen 150 000 und gut
einer Million Unbekannten. Eine Unbekannte der linearen Formulierung ist teurer
(Formfunktionen in der Nahfeldquadratur, mehr Kernkomponenten); der Vorteil bleibt dennoch groß, ist aber erst in Stufe 2
zu messen.

## Grenzen der Messung

- Nur die Kugel, je eine Frequenz, nur die Extinktion. Feldwerte im Nahfeld konvergieren punktweise langsamer als
  Fernfeldfunktionale; für Nahfeld und Kräfte ist der Gewinn eigens zu prüfen.
- Exakte Geometrie. Im Kern würde eine Näherung verwendet (z. B. quadratische Elemente aus Gmsh). Für interpolierende
  Flächen vom Grad k sind Flächen- und Volumenfehler O(h^{2k}), für k = 2 also O(h⁴); das reicht voraussichtlich für die
  volle Ordnung, ist aber nicht gemessen. Messbar wäre es mit demselben Verfahren: feine Punkte auf das quadratische
  Interpolationspolynom statt auf die Kugel legen (Stufe 1b).
- Extrapolation in m mit höchstens fünf Punkten; die Unsicherheit ist aus den Modellen geschätzt, nicht bewiesen.
- Würfel und andere Körper mit Kanten profitieren an ebenen Seiten nicht; dort dominiert die Kantensingularität.

## Konsequenz für Stufe 2

Gekrümmte Elemente lohnen sich **nur zusammen mit unstetig linearen Dichten**. Der Umbau betrifft:

- Geometrie: Elemente mit Parametrisierung (quadratisch), Jacobi-Determinante und variabler Normale.
- Eintragsauswertung: Die Normale steht im Integral, und es gibt drei Formfunktionen je Element. Dadurch entstehen mehr
  Kernkomponenten und größere H-Matrix-Blöcke.
- Nahfeldquadratur: Sauter-Schwab in Parameterkoordinaten mit Formfunktionen; die analytischen Dreiecksintegrale entfallen
  für gekrümmte Paare.
- Transmissionsabbildung als Elementmassenmatrix (24 × 24 je Element), Vorkonditionierer, rechte Seiten, Fernfeld,
  Nahfeld, Kräfte, Python-Anbindung.

Vor dem Umbau empfiehlt sich Stufe 1b (quadratische statt exakter Geometrie), weil sie entscheidet, ob quadratische Elemente
genügen.

## Stufe 2a: unstetig lineare Dichten im Kern (v0.45)

Der Kern kann jetzt mit unstetig linearen Dichten auf ebenen Dreiecken rechnen (`LinearScatteringProblem`, 24 Unbekannte je
Dreieck). Das ist die Hälfte der Kombination, die sich in Stufe 1 als lohnend erwiesen hat; die gekrümmte Geometrie folgt
in Stufe 2b. Auf ebenen Elementen allein bringt das an der Kugel erwartungsgemäß keinen Gewinn. Der Wert dieses Schritts
liegt darin, dass er sich unabhängig prüfen lässt.

**Aufbau.**
- Je Element wird eine orthonormierte Basis ψ_a = Σ_k S_ak λ_k verwendet, S = G^{−1/2}, analytisch:
  √(12/A)·1 + (√(3/A) − √(12/A))·𝟙𝟙ᵀ/3. Die Massenmatrix ist damit die Identität, und T₁ = ½(1+E₂) + ½(1−E₁)J
  behält seine Form; J wirkt auf ebenen Elementen blockweise.
- Die Einträge K^{ab}_c(i,j) haben 3×3 Formfunktionen × 4 Kernkomponenten je Elementpaar. Fern-, Nah-, Sauter-Schwab- und
  halbanalytische Zweige sind dieselben wie für konstante Dichten.
- Neu sind die analytischen Innenintegrale ∫λ_b/r und ∫λ_b(x−y)/r³ (`triangle_integrals_linear`). Sie werden über den Satz
  von Gauß in der Ebene auf Kantenintegrale von R, 1/R und ρ/R zurückgeführt.
- Im Selbstterm verschwindet der singuläre Anteil Φ₀ für lineare Dichten nicht. Er wird antisymmetrisiert integriert,
  ½[λ_a(x)λ_b(y) − λ_a(y)λ_b(x)], und ist so absolut integrierbar.
- H-Matrix: Der Clusterbaum läuft über die Elemente, mit je drei zusammenhängenden Indizes. Dichte Blöcke und ACA-Zeilen bzw.
  -Spalten werden je Elementpaar einmal ausgewertet. Der Pfad für konstante Dichten ist unverändert.

**Prüfungen** (`tests/test_linear.cpp`, Python `test_linear_densities`):

| Prüfung | Ergebnis |
|---|---|
| Innenintegrale gegen Brute-Force-Quadratur (28 672 Punkte; nahe Punkte: die Referenz konvergiert gegen die Formel) | 4,6·10⁻¹⁰ |
| Σ_ab K^{ab} = Einträge der konstanten Dichten (Summe der λ = 1), Kugel: fern, nah, Ecke, Kante, Selbstterm | ≤ 6·10⁻¹⁵ |
| dasselbe am gradierten Würfel; gestreckte Selbstterme halbanalytisch (Sauter-Schwab stagniert dort bei 3·10⁻⁵) | ≤ 4·10⁻¹⁵, Selbstterm 1,4·10⁻⁵ (fällt mit `sa_order`: 3,6·10⁻⁶ bei 20, 9,7·10⁻⁷ bei 28) |
| Mittelwert der linearen Projektion = konstante Projektion | 2,6·10⁻¹⁶ |
| Plemelj E b = b (ebene Welle, 320 Elemente, k = 0,665) | linear 4,9·10⁻⁴, konstant 4,6·10⁻³ |
| chirale Kugel: χ → 0 wie achiral; σ_s(χ) = σ_−s(−χ) | 10⁻⁹; 10⁻⁸ (ACA ε = 10⁻⁶; die Kompression erhält die Symmetrie nicht: 4·10⁻⁶ bei ε = 10⁻⁴) |

**Gegen die Vorhersage aus Stufe 1.** Stufe 1 hat eben/linear mit einem völlig anderen Verfahren berechnet: als
Galerkin-Projektion auf feinen Unterteilungen mit konstanten Dichten, extrapoliert in m. Beide Rechnungen stimmen bei
Fehlern von 4–6 % auf 0,002–0,02 Prozentpunkte überein:

| Fall | Stufe 1 (extrapoliert) | Stufe 2a (direkt) |
|---|---:|---:|
| Glas, 320 Elemente | −6,163 % (±0,001) | −6,165 % |
| Glas, 500 Elemente | −4,000 % | −4,001 % |
| Gold, 320 Elemente | −5,79 % (±0,014) | −5,81 % |
| Gold, 500 Elemente | −3,87 % (±0,012) | −3,88 % |

**Kosten** (Gold, voreingestellte Parameter): Die Zahl der Unbekannten verdreifacht sich. Die H-Matrizen werden bei 320
Dreiecken 7,2-mal und bei 1 280 Dreiecken 4,9-mal so groß (89,7 statt 12,5 MB bzw. 540 statt 110 MB). Das Verhältnis
nähert sich mit wachsendem Netz dem Faktor 3 der Niedrigrangteile, weil der Nahfeldanteil (Faktor 9) relativ abnimmt.
GMRES braucht etwa gleich viele Iterationen (26 gegen 28–29).

**Umfang von 2a.** Unterstützt sind ein oder mehrere Körper (auch chiral), ein achirales Außenmedium, ebene Wellen und
beliebige rechte Seiten, Extinktion und Vorwärtsamplitude, jeweils auch in Python. Noch nicht unterstützt sind das chirale
Außenmedium (Fernfeld je Helizität), Nahfeld und Kräfte, Block- und HODLR-Vorkonditionierung sowie die geschichteten
Probleme.

**Nächster Schritt.** Stufe 2b bringt gekrümmte Elemente im Kern. Nach Stufe 1b (unten) genügen dafür quadratische
Elemente. Dazu gehören Parametrisierung, Jacobi-Determinante und die Normale im Integral. Prüfziel ist
quadratisch/linear aus Stufe 1b: −0,020 % (Glas) und −0,12 % (Gold) bei 320 Elementen.

## Stufe 1b: quadratische statt exakter Geometrie (v0.46)

**Frage.** Erhält eine quadratisch interpolierte Geometrie die schnelle Konvergenz der exakten Kugel? Diese Geometrie bekäme
der Kern später aus Gmsh (`Mesh.ElementOrder 2`).

**Verfahren.** Das Verfahren von Stufe 1 bleibt, nur die Geometrieabbildung wird getauscht (`--geometry quadratic`):

- Parameter sind wie zuvor die Kegelkoordinaten λ über dem groben Element.
- Exakte Geometrie: X(λ) = Σλ_k V_k / |Σλ_k V_k|.
- Quadratische Geometrie (6-Knoten-Element): X(λ) = Σ λ_k(2λ_k − 1) V_k + Σ 4λ_aλ_b M_ab. Die Ecken V_k liegen auf der
  Kugel, die Kantenmitten M_ab = (V_a + V_b)/|V_a + V_b| ebenfalls, wie bei Gmsh.
- Dichtebasis, feine Unterteilung und Extrapolation sind unverändert. Der Vergleich trennt damit allein die Wirkung der
  Geometrienäherung ab.

**Gegenproben.**

| Prüfung | Ergebnis |
|---|---|
| Konformität: Punkte auf groben Kanten, von beiden Nachbarn berechnet | 10⁻¹⁵ |
| m = 1 (nur Ecken) gleich der heutigen Rechnung | 0,202879 wie zuvor |
| radialer Abstand der quadratischen Fläche von der Kugel (m = 4) | 1,07·10⁻⁴ (320 El.) → 6,9·10⁻⁶ (1 280 El.), Faktor 15,6 |
| Volumenfehler der quadratischen Fläche (in m extrapoliert, da das feine Polyeder selbst facettiert ist) | −2,2·10⁻³ (80) → −1,46·10⁻⁴ (320) → −9,5·10⁻⁶ (1 280): O(h⁴); eben: O(h²) |

Der Volumenfehler fällt wie O(h⁴), wie von der Theorie für Interpolation vom Grad k erwartet (O(h^{2k})).

**Ergebnisse** (Fehler von Q_ext gegen Mie, nach m → ∞ extrapoliert; Spanne über acht Fehlermodelle wie in Stufe 1):

| Fall | heute (eben, konstant) | exakt, linear | quadratisch, linear |
|---|---:|---:|---:|
| Glas, 320 Elemente | −5,681 % | +0,013 % (+0,007 … +0,022) | **−0,020 %** (−0,027 … −0,012) |
| Glas, 500 Elemente | −3,680 % | +0,005 % (+0,003 … +0,008) | **−0,003 %** (−0,006 … +0,005) |
| Glas, 720 Elemente | −2,573 % | +0,001 % (2 P.) | −0,003 % (2 P.) |
| Gold, 320 Elemente | +7,306 % | −0,073 % (−0,120 … −0,047) | **−0,118 %** (−0,182 … −0,080) |
| Gold, 500 Elemente | +4,684 % | −0,023 % (−0,037 … −0,017) | **−0,039 %** (−0,065 … −0,028) |
| Gold, 720 Elemente | +3,246 % | −0,007 % (2 P.) | −0,012 % (2 P.) |

**Deutung.**
- **Quadratische Elemente genügen.** Bei Gold fällt der Fehler von 320 über 500 auf 720 Elemente um die Faktoren 3,0 und
  3,2. O(h⁴) entspräche bei diesen Netzschritten den Faktoren 2,4 und 2,1; gemessen ist sogar etwas mehr, wie bei
  exakter Geometrie (3,2). Gegenüber heute ist der Fehler bei 320 Elementen 60-mal (Gold) bzw. fast 300-mal (Glas) kleiner.
- **Der Preis der Näherung** ist ein Fehler, der bei Gold etwa 1,6-mal so groß ist wie mit exakter Geometrie; bei Glas
  liegt er in derselben Größenordnung mit anderem Vorzeichen. Die Differenz zur exakten Geometrie passt zum Volumenfehler:
  Bei Glas mit 320 Elementen sagt σ ∝ V² für den Volumenfehler −1,46·10⁻⁴ etwa −0,03 % voraus, gemessen sind −0,033 %.
- **Höhere Geometrieordnung** (kubische Elemente) würde bei festem Netz höchstens diesen Faktor 1,6 bringen. Sie lohnt den
  Aufwand nicht; für Stufe 2b genügen quadratische Elemente.

**Grenzen.** Wie in Stufe 1: nur die Kugel, je eine Frequenz, nur die Extinktion; Extrapolation mit höchstens fünf Punkten.
Die Kantenmitten liegen hier exakt auf der Kugel. Bei Gmsh liegen sie auf der CAD-Fläche, bei Netzen ohne CAD-Beschreibung
muss die Fläche anders rekonstruiert werden.

## Stufe 2b: gekrümmte Elemente im Kern (v0.47)

Der Kern rechnet jetzt auf quadratischen (gekrümmten) Elementen mit unstetig linearen Dichten (`CurvedScatteringProblem`,
24 Unbekannte je Element). Das ist die Kombination, die sich in Stufe 1 als lohnend erwiesen hat.

**Ergebnis** (Fehler von σ_ext gegen Mie, ebene Welle, Voreinstellungen):

| Elemente | Glas, heute | **Glas, gekrümmt** | Gold, heute | **Gold, gekrümmt** |
|---:|---:|---:|---:|---:|
| 320 | −5,68 % | **−0,012 %** | +7,31 % | **−0,0067 %** |
| 500 | −3,68 % | **−0,0048 %** | +4,68 % | **−0,0023 %** |
| 720 | −2,57 % | **−0,0027 %** | +3,25 % | **−0,0010 %** |
| 1 280 | −1,46 % | – | +1,81 % | −0,00006 % |

Bei 320 Elementen ist der Fehler etwa 500-mal (Glas) bzw. 1 000-mal (Gold) kleiner als heute. Gold mit 320 gekrümmten
Elementen ist genauer als die heutige Rechnung mit 11 520 Elementen (+0,19 %). Der Fehler fällt etwa wie O(h⁴): bei Gold
von 320 auf 500 auf 720 Elemente um die Faktoren 2,9 und 2,3, erwartet sind 2,4 und 2,1. Bei 1 280 Elementen liegt Gold
nahe am Vorzeichenwechsel bzw. am Rauschboden der Kompression (6·10⁻⁷ relativ); eine Ordnung ist daraus nicht abzulesen.
Strengere Parameter (ACA ε = 10⁻⁶, Sauter-Schwab-Ordnung 8, Nahquadratur 0,2/0,1) ändern Gold bei 320 Elementen nur von
−0,0067 % auf −0,0068 %.

**Aufbau.**
- `QuadraticMesh`: 6-Knoten-Elemente wie Gmsh `ElementOrder 2` (Ecken des ebenen Netzes, Kantenmitten auf der Fläche),
  Parametrisierung über dem Referenzdreieck, dS = |X_u × X_v| du dv, Normale je Punkt. Die Basis ist je Element orthonormal
  bezüglich der gekrümmten Fläche: ψ = L⁻¹λ mit der Cholesky-Zerlegung der numerisch integrierten Gram-Matrix.
- `CurvedKernelEntries`: Die Normale variiert im Element und steht deshalb im Integral. G(z)·n(y) = s·n + v·(z·n) +
  v·(z∧n) hat sieben Komponenten (Skalar, Vektor, Bivektor), nicht 4×3 = 12. Fernpaare werden mit Gauß 7×7 im
  Parameterraum gerechnet, benachbarte Paare mit Sauter-Schwab in Parameterkoordinaten. Im Selbstterm wird
  Φ₀(x−y)n(y) = K_a + K_s zerlegt: K_a = Φ₀(n(x)+n(y))/2 ist antisymmetrisch und wird als Hauptwert mit antisymmetrisierten
  Gewichten integriert, K_s = Φ₀(n(y)−n(x))/2 ist schwach singulär. Nahe, getrennte Paare werden doppelt adaptiv
  integriert; analytische Innenintegrale gibt es auf gekrümmten Elementen nicht.
- `CurvedHMatrix` für sieben Komponenten (Baum über Elementen, je drei Indizes, Joint-ACA), `CurvedCauchyOperator`.
- `CurvedTransmissionOperator`: J(n(x)) variiert im Element und bildet lineare Dichten nicht auf lineare ab. Die exakte
  Komposition E₁J wäre ein Kern mit 64 Komponenten. Verwendet wird die Galerkin-Projektion J_G (24×24 je Element). Der
  Prototyp hat das vorab gemessen: Der Zusatzfehler beträgt etwa 20 % des Diskretisierungsfehlers (Glas, 320 Elemente:
  +0,005 %; Gold: +0,023 %) und fällt selbst wie O(h⁴). Vorkonditionierung 2(1 + J_G)⁻¹ je Element.

**Prüfungen** (`tests/test_curved.cpp`, Python `test_curved_elements`):

| Prüfung | Ergebnis |
|---|---|
| ebene Elemente (Mitten auf den Sehnen): Flächen, Normalen, Basis | 10⁻¹⁵ |
| Volumen der quadratischen Kugel, 320 Elemente | −1,458·10⁻⁴ (Prototyp Stufe 1b: −1,460·10⁻⁴), O(h⁴) (Faktor 15,7) |
| ebene Gegenprobe der Einträge gegen `LinearKernelEntries`: fern, Ecke, Kante, Selbstterm | ≤ 4,4·10⁻¹⁵ |
| dasselbe für nahe, getrennte Paare | 5,8·10⁻⁶; das ist der Fehler der Referenz (Rest mit 7 Gauß-Punkten); die doppelt adaptive Quadratur konvergiert in sich auf 2·10⁻⁷ |
| ebene Gegenprobe des Streuproblems gegen `LinearScatteringProblem` | 1,9·10⁻⁶ |
| Plemelj auf der gekrümmten Fläche: E h = h (innere Lösung), E h = −h (äußere, Dipol) | O(h²) (Faktor 2,2 bei 320 → 720) |
| Gegentest: Selbstterm ohne K_s | Fehler 40-mal größer und nur O(h): der Plemelj-Test erkennt einen falschen Selbstterm |
| chirale Kugel: σ_s(χ) = σ_−s(−χ) | 10⁻⁸ |

**Abweichung von der Vorhersage bei Gold.** Für Glas trifft der Kern die Vorhersage aus Stufe 1b einschließlich der
J_G-Korrektur (vorhergesagt etwa −0,015 % bei 320 Elementen, gemessen −0,012 %). Für Gold ist er etwa zehnmal besser als
vorhergesagt (etwa −0,09 % vorhergesagt, gemessen −0,007 %). Drei Befunde sprechen für den Kern und gegen die Vorhersage:

1. Der Kern ist numerisch konvergiert; strengere Parameter ändern das Ergebnis nicht.
2. Der Fehler geht wie O(h⁴) gegen null. Ein Fehlerterm im Kern würde typischerweise stagnieren oder langsamer fallen.
3. Der Plemelj-Test bestätigt den gekrümmten Operator, und ein absichtlich verfälschter Selbstterm fällt darin deutlich auf.

Die Vorhersage für Gold beruhte auf einer Extrapolation, die große Zahlen auslöschen musste (+1,82 → +0,79 → +0,42 % für
m = 2…4, extrapoliert auf −0,07 bis −0,12 %). Ihre Unsicherheit war offenbar größer als die angegebene Spanne über die
Fehlermodelle. Endgültig bewiesen ist das nicht.

**Kosten.** Gekrümmte Elemente mit 320 Elementen brauchen auf einem Kern 27 s Aufbau, davon 25 s für die doppelt adaptive
Nahquadratur, und 155 MB. Die heutige Rechnung braucht für einen vergleichbaren Fehler (Gold +0,19 % bei 11 520
Elementen) deutlich mehr Speicher und Zeit. Die Nahquadratur ist der erste Ansatzpunkt für eine Optimierung, etwa über
Singularitätssubtraktion mit den analytischen Integralen des Sehnendreiecks.

**Umfang von 2b.** Wie in 2a: ein oder mehrere Körper (auch chiral), achirales Außenmedium, ebene Wellen und beliebige
rechte Seiten, Extinktion, Vorwärtsamplitude und Fernfeld, jeweils auch in Python. Noch nicht unterstützt: das chirale
Außenmedium, Nahfeld und Kräfte, Block- und HODLR-Vorkonditionierung sowie geschichtete Körper. Gmsh-Netze zweiter
Ordnung liest v0.48 (unten). Netze mit Kanten und Ecken (Würfel) profitieren an den ebenen Seiten
nicht.

## Gmsh-Netze zweiter Ordnung (v0.48)

`read_gmsh_quadratic` liest 6-Knoten-Dreiecke (Gmsh-Elementtyp 9) aus MSH 2.2 und 4.1 (ASCII) als `QuadraticMesh`. Die
Kantenmitten liegen dann auf der CAD-Fläche, nicht auf einer nachträglichen Projektion. Körper werden wie bisher nach
physikalischer Gruppe bzw. Entität getrennt und über das Vorzeichen des Volumens nach außen orientiert. Beim Umdrehen
(v₀, v₂, v₁) werden die Kantenmitten zu (M₂₀, M₁₂, M₀₁) mitgetauscht. Andere Elementtypen (Punkte, Linien und
Volumenelemente, auch zweiter Ordnung) werden übersprungen, parametrische Knotenkoordinaten (`Mesh.SaveParametric`)
gelesen und verworfen. `read_gmsh` liest aus denselben Dateien die Ecken; bisher brach es bei Typ 9 im Format 4.1 ab.
`write_gmsh22_quadratic` schreibt konforme Netze zweiter Ordnung (eine Mitte je Kante). Netze erster Ordnung lehnt
`read_gmsh_quadratic` mit einem Hinweis ab (mit `Mesh.ElementOrder = 2` vernetzen oder `make_quadratic` verwenden).

**Prüfungen** (`test_gmsh`, Python `test_gmsh_second_order`) an einer echten Gmsh-Datei (`data/meshes/sphere_r1_order2_gmsh41.msh`:
CAD-Kugel aus OpenCASCADE, Gmsh 4.15.2, 320 Elemente, mit Punkten, Linien zweiter Ordnung und parametrischen Koordinaten):

| Prüfung | Ergebnis |
|---|---|
| Kantenmitten auf der Kugel | \|M\| − 1 = 2·10⁻¹⁶ (CAD-genau) |
| Formate 2.2 und 4.1, mit und ohne physikalische Gruppen | gleiche Netze |
| Volumen, quadratisch / eben | −1,54·10⁻⁴ / −3,50·10⁻²; von 254 auf 540 Elemente fällt der quadratische Fehler um 4,5 = (540/254)², also O(h⁴) |
| Rundreise mit zwei Körpern, einer absichtlich innen orientiert | Mitten und Volumen exakt |
| Netz erster Ordnung | abgelehnt |

**Streuung auf echten Gmsh-Netzen** (Fehler gegen Mie; „eben/konstant“ aus den Ecken derselben Datei):

| Fall | Elemente | gekrümmt | eben/konstant |
|---|---:|---:|---:|
| Glas, ωa = 1 | 254 | −0,017 % | −7,26 % |
| Glas | 320 | −0,010 % | −5,83 % |
| Glas | 540 | −0,0044 % | −3,53 % |
| Gold, ε = −11 + 1,2i, ωa = 0,5 | 254 | −0,028 % | +10,31 % |
| Gold | 540 | −0,0023 % | +4,57 % |

**Ein empfindlicher Fall.** Eine Goldkugel mit 20 nm Durchmesser in Wasser bei 700 nm (ωa = 0,09, fern der Resonanz)
hat eine winzige Extinktion (Q = 0,018), die fast reine Absorption ∝ Im α ist. Mit |Re ε|/Im ε = 15,5 verstärken sich
relative Fehler der Polarisierbarkeit etwa um diesen Faktor:

| Elemente (Ikosaederkugel) | gekrümmt | eben/konstant |
|---:|---:|---:|
| 320 | +0,72 % | +72 % |
| 720 | +0,145 % | +32 % |
| 2 880 | – | +8,0 % |

Gekrümmt fällt der Fehler um den Faktor 5,0 bei vorhergesagten (720/320)² = 5,06, also O(h⁴); eben fällt er mit O(h²).
Fern der Resonanz absorbierende Metallteilchen sind damit ein Fall, in dem die gekrümmten Elemente den Unterschied
zwischen brauchbar und unbrauchbar ausmachen.

**Beispiel** `examples/python/gmsh_curved.py`: ein Gold-Nanostäbchen (Zylinder mit Halbkugelkappen, 50 × 20 nm) in Wasser
bei 700 nm, longitudinal angeregt, mit Gmsh vernetzt. Bei 196 bzw. 366 Elementen liegen ebene Elemente 29 % bzw. 15 % über
dem feinsten gekrümmten Wert, gekrümmte ändern sich nur um 0,3 %. Ohne das Python-Paket gmsh rechnet das Skript die
mitgelieferte Kugel.

## Schnellere Nahquadratur (v0.49)

**Ausgangslage.** Bei 320 gekrümmten Elementen gingen 25 von 27 s Aufbau in die Nahquadratur, und davon 88 % in die nahen,
nicht benachbarten Elementpaare: 12 660 Paare zu je 600 µs. Sauter-Schwab für die benachbarten Paare (Ecke 150 µs, Kante
370 µs, Selbstterm 730 µs) war mit zusammen 12 % unkritisch. Die ebenen linearen Elemente brauchen für dieselben Paare
21 µs, weil ihr Innenintegral analytisch ist.

**Verfahren: Singularitätssubtraktion am Tangentialdreieck.** Für jeden äußeren Punkt x wird der Fußpunkt u* auf dem
gekrümmten Element bestimmt (Projektion auf das Sehnendreieck, zwei Newton-Schritte). Dort wird der singuläre Kern über
dem Tangentialdreieck X_aff(u) = X(u*) + X_u(u − u*) + X_v(v − v*) mit der Normalen n(u*) und der Jacobi-Determinante
J(u*) analytisch integriert (`triangle_integrals_linear`, die Gewichte λ_b sind exakt linear) und abgezogen. Im Rest
stimmen die Positionen bei u* bis O(|u − u*|²), Normale und Jacobi-Determinante bis O(|u − u*|); er verhält sich dort wie
1/r statt 1/r³ und wird mit einem gröberen adaptiven Kriterium integriert. Ein Sehnendreieck statt des Tangentialdreiecks
genügt nicht: Die Normale variiert über ein Element um etwa h/R (15 % bei 320 Elementen).

**Genauigkeit und Zeit der Einträge** (nahe, getrennte Paare; Fehler gegen das streng gerechnete doppelt adaptive
Verfahren, 0,12/0,06):

| Verfahren | 320 Elemente | µs je Paar | 1 280 Elemente | µs je Paar |
|---|---:|---:|---:|---:|
| doppelt adaptiv 0,3/0,15 (bis v0.48) | 3,0·10⁻⁶ | 593 | 4,5·10⁻⁶ | 624 |
| **Subtraktion 0,3/0,3 (Voreinstellung)** | 5,2·10⁻⁶ | 250 | 4,8·10⁻⁶ | 263 |
| Subtraktion 0,35/0,35 | 8,7·10⁻⁶ | 156 | 1,3·10⁻⁵ | 170 |
| Subtraktion 0,5/0,5 (schnell) | 2,3·10⁻⁵ | 50 | 3,0·10⁻⁵ | 57 |

**Wirkung auf die Streurechnung:**

| Fall | Aufbau bis v0.48 | Aufbau v0.49 | Änderung von σ_ext |
|---|---:|---:|---:|
| Gold, 320 Elemente | 19,2 s (Nahfeld 17,6 s) | 9,7 s (8,3 s) | 2·10⁻⁶ relativ |
| Glas, 320 Elemente | 18,5 s (17,0 s) | 10,0 s (8,5 s) | 4·10⁻⁸ |
| Gold, 1 280 Elemente | 88,8 s (64,6 s) | 55,1 s (32,1 s) | 9·10⁻⁷ |
| Gold, 320, schnell 0,5/0,5 | | 4,9 s (3,4 s) | 2·10⁻⁵ |

Die Voreinstellung halbiert den Aufbau bei unveränderter Genauigkeit. Die schnelle Einstellung ist so genau wie die
analytische Nahquadratur der ebenen Elemente (deren Voreinstellung liegt bei 1,7·10⁻⁵). Bei Gold mit 320 Elementen
verschiebt sie σ_ext aber um etwa 30 % des Diskretisierungsfehlers (−0,0045 % statt −0,0069 %). Für gekrümmte Elemente
ist sie deshalb nicht die Voreinstellung.

**Was nicht geholfen hat.**
- Die Gewichte λ_b n J um u* linear abzuziehen (als Kombination der λ_k, ebenfalls analytisch) änderte nichts
  (2,3·10⁻⁵ wie zuvor).
- Den Rest in Polarkoordinaten um u* zu integrieren (die Jacobi-Determinante hebt die 1/r-Spitze auf), war ab 4 Punkten je
  Richtung konvergiert, aber teurer als die adaptive Korrektur.
- Begrenzend ist die äußere Integration. Mit dem Kriterium 0,5 liegt sie bei 2·10⁻⁵, wie bei den ebenen Elementen.
  Beide Varianten wurden wieder entfernt.

**Prüfung** (`test_curved`, Teil 5): Subtraktion gegen das streng gerechnete doppelt adaptive Verfahren,
Voreinstellung 4,7·10⁻⁶, schnell 2,1·10⁻⁵. Python: σ_ext mit Subtraktion und doppelt adaptiv auf 10⁻⁶ gleich. Das
doppelt adaptive Verfahren bleibt als Referenz wählbar (`CurvedNearParams(subtract=False)`).

**Nächster Engpass.** Bei 1 280 Elementen braucht die H-Matrix mit sieben Komponenten jetzt 23 von 55 s, die
Nahquadratur 32 s.

## Schnellere H-Matrix mit sieben Komponenten (v0.50)

**Messung** (Gold ε = −11 + 1,2i, ωa = 0,5, 1 280 Elemente, ein Kern, Windows/MinGW g++ 16; je Wellenzahl k = 0,5 bzw.
k = 0,09 + 1,66i). Die Zahlen gelten für diesen Rechner: Hier braucht die H-Matrix nur 14 von 56 s Aufbau, die
Nahquadratur 42 s. Die Aufteilung im vorigen Abschnitt („23 von 55 s“) stammt von einem anderen Rechner.

| Anteil je H-Matrix (k = 0,5) | Zeit |
|---|---:|
| Fernblöcke in der ACA (1,06 Mio. Elementpaare, davon 0,83 Mio. verschieden) | 4,0 s |
| dichte Blöcke (281 000 Paare, davon 66 000 nah aus dem Cache) | 0,9 s |
| Nachkompression | 0,9 s |
| übrige ACA-Algebra | 1,0 s |
| gesamt | 6,8 s |

- Die ACA wertet 61 % aller 1,36 Mio. zulässigen Elementpaare aus: Die Blöcke sind klein (im Mittel 16 × 16 Elemente),
  jede ACA-Zeile kostet eine ganze Elementzeile, und bei Rang 7 sind nach wenigen Schritten fast alle Paare berechnet.
  Zeilen- und Spaltenzwischenspeicher waren getrennt, 22 % der Paare wurden doppelt berechnet.
- Ein Fernblock (49 Punktpaare) kostete 3,0 µs: Kern 1,45 µs (komplexes `exp`), Komponenten 0,36 µs, Akkumulation in
  3 × 3 × 7 Einträge und Umrechnung in die ψ-Basis (`to_psi`) etwa 1,2 µs.

**Änderungen.**
- Zeilen- und Spaltenzwischenspeicher der ACA lesen Elementpaare, die schon in der anderen Richtung berechnet sind, von
  dort (`CurvedHMatrix`).
- `block_far` rechnet direkt in der ψ-Basis: Die Gewichte w ψ_a an den Quadraturpunkten werden je Element einmal
  berechnet, die Kontraktion läuft zweistufig (erst über y, dann über x; 21 statt 63 Produkte je Punktpaar), `to_psi`
  entfällt.
- `dirac_kernel_fast`: e^{ikr} = e^{−Im k r}(cos Re k r + i sin Re k r) in reeller Arithmetik, 22 statt 29 ns je
  Auswertung, Abweichung ≤ 7·10⁻¹⁶. Nur im gekrümmten Pfad (Fern-, Nah-, Sauter-Schwab-Quadratur); der konstante Pfad
  behält `dirac_kernel_full` und bleibt bitgleich.

**Ergebnis** (ein Kern):

| Fall | Aufbau v0.49 | Aufbau v0.50 | H-Matrizen v0.49 → v0.50 | Änderung von σ_ext |
|---|---:|---:|---:|---:|
| Glas, 320 Elemente | 11,6 s | 10,6 s | | 0 (12 Stellen) |
| Gold, 320 Elemente | 11,7 s | 10,8 s | | 0 (12 Stellen) |
| Gold, 1 280 Elemente | 56,1 s | 49,0 s | 14,4 → 10,3 s | 1,3·10⁻⁸ relativ |

Mit 12 Threads braucht der ganze Aufbau bei 1 280 Elementen 9,1 s (H-Matrizen 1,9 s, Nahquadratur 7,3 s).

**Prüfung** (`test_curved`, Teil 6): `block_far` gegen S L Sᵀ der λ-Blöcke 9,5·10⁻¹⁶; `dirac_kernel_fast` gegen
`dirac_kernel_full` 6,8·10⁻¹⁶. Alle übrigen Werte von `test_curved` und `test_gmsh` unverändert.

**Plattform.** Auf diesem Rechner liefert schon v0.49 bei Gold mit 320 Elementen −0,0065 % gegen Mie statt −0,0069 %
(Linux). Der Unterschied von 4·10⁻⁶ liegt in der Größenordnung der Nahquadratur.

**Nächste Schritte.** Weiter ließe sich die H-Matrix durch eine ACA auf den Quadraturpunkten beschleunigen (etwa 4-mal
weniger Kernauswertungen, dann dominiert die ACA-Algebra; geschätzt Faktor 1,5). Der Speicher (475 MB je H-Matrix bei
1 280 Elementen, davon 280 MB in dichten Blöcken) ist ein eigener Punkt. Auf diesem Rechner ist der größere Hebel die
Nahquadratur: 39 von 49 s; der schnellere Kern ändert dort fast nichts, die Zeit geht in die analytischen Integrale und
die Geometrie.

## Schnellere Geometrie in der Nahquadratur (v0.51)

**Messung** (Gold, 1 280 Elemente, ein Kern, je Wellenzahl 19,3 s Nahquadratur): Sauter-Schwab für benachbarte Paare
5,1 s (31 Mio. Punkte in 16 580 Paaren), nahe getrennte Paare 14,3 s. Dort laufen an 2,8 Mio. äußeren Punkten
Fußpunkt und analytische Integrale (419 ns je Aufruf), dazu 107 Mio. Korrekturpunkte (≈ 38 je äußerem Punkt) und
28 Mio. Unterteilungsknoten. Ein Korrekturpunkt kostete etwa 100 ns, davon 42 ns Geometrie: `QuadraticMesh::jacobian`
(29 ns) und `QuadraticMesh::X` (13 ns) sammeln die Knoten je Aufruf über die Konnektivität und werten die Formfunktionen
getrennt aus.

**Änderung.** `CurvedKernelEntries` speichert je Element die ausmultiplizierte Geometrie
X(u, v) = A + B u + C v + D u² + E uv + F v² (u = λ₁, v = λ₂) und wertet X, Tangenten und Jacobi-Determinante inline aus –
in Fern-, Nah-, Sauter-Schwab-Quadratur, Unterteilung und Fußpunktsuche. `QuadraticMesh` bleibt unverändert.

**Ergebnis** (ein Kern):

| Fall | Aufbau v0.50 | Aufbau v0.51 | Nahquadratur v0.50 → v0.51 | Änderung von σ_ext |
|---|---:|---:|---:|---:|
| Glas, 320 Elemente | 10,6 s | 8,2 s | 9,7 → 7,4 s | 9·10⁻¹⁰ |
| Gold, 320 Elemente | 10,8 s | 8,4 s | 10,0 → 7,6 s | 5·10⁻⁹ |
| Gold, 1 280 Elemente | 49,0 s | 39,5 s | 38,7 → 29,4 s | 6·10⁻¹⁰ |

σ_ext ändert sich um mehr als die Rundung, weil die Rundung einzelne adaptive Unterteilungsentscheidungen kippt; das liegt
drei Größenordnungen unter dem Fehler der Nahquadratur (5·10⁻⁶). Mit 12 Threads braucht der Aufbau bei 1 280 Elementen
7,0 s (Nahquadratur 5,1 s, H-Matrizen 1,8 s), zu Beginn von v0.50 waren es 9,1 s. `test_curved` und `test_gmsh`
bestehen unverändert (ebene Gegenprobe der Einträge weiterhin ≤ 2·10⁻¹⁴).

**Was die Korrektur begrenzt** (nahe getrennte Paare, 320 Elemente, k = 1,3 + 0,05i, Fehler gegen das streng gerechnete
doppelt adaptive Verfahren):

| äußere Regel / Korrektur | größter Fehler | mittlerer Fehler | µs je Paar |
|---|---:|---:|---:|
| 0,3 / 0,3 (Voreinstellung) | 5,2·10⁻⁶ | 1,7·10⁻⁶ | 278 |
| 0,3 / 0,4 | 1,1·10⁻⁵ | 5,7·10⁻⁶ | 171 |
| 0,3 / 0,5 | 1,9·10⁻⁵ | 1,0·10⁻⁵ | 138 |
| 0,4 / 0,4 | 1,3·10⁻⁵ | 6,6·10⁻⁶ | 108 |
| 0,5 / 0,5 | 2,3·10⁻⁵ | 1,2·10⁻⁵ | 51 |

Bei der Voreinstellung begrenzt die Korrektur, nicht die äußere Regel: Schon 0,3/0,4 verdoppelt den Fehler. Der Rest
nach der Subtraktion verhält sich wie 1/r, getragen von zwei Termen gleicher Ordnung (Variation von n J und Krümmung
X − X_aff). Weniger Korrekturpunkte bei gleicher Genauigkeit verlangen, beide abzuziehen; den Abzug von n J allein hatte
v0.49 ohne Gewinn versucht.

## Gauß-Regeln in der Nahquadratur (v0.52)

**Frage.** Nach v0.51 begrenzte die Korrektur die Genauigkeit der Nahquadratur. Vermutet war der Rest nach der
Subtraktion, der sich wie 1/r verhält. Er hat zwei Anteile gleicher Ordnung: die Variation von N = X_u × X_v = J n und
die Krümmung X − X_aff = q(δ) = Dδu² + Eδuδv + Fδv².

**Prototyp Stufe 2** (`prototype/curved/second_order_subtraction.cpp`, nicht im Kern): zusätzlich abgezogen
λ_b(u*) [K₀(z_a)(N_u δu + N_v δv) − DK₀(z_a)[q(δ)] N*] mit DK₀(z)[q] = (q − 3(ẑ·q)ẑ)/(4πr³). Der erste Teil folgt aus
`triangle_integrals_linear`, ∫ δ_k K₀ du = (Ig_k − u*_k ΣIg_b)/(4π J*); der Krümmungsvektor wurde für die Messung fein
numerisch integriert. Gemessen wurde das Innenintegral an 18 140 Punkten x (320 Elemente, k = 1,3 + 0,05i) gegen eine
Referenz, die gegen die ungeteilte adaptive Quadratur auf 1,2·10⁻¹⁰ stimmt:

| Blattregel (ohne Unterteilung) | ohne Subtraktion | Stufe 1 (v0.49) | Stufe 2 |
|---|---:|---:|---:|
| Dunavant 7 (Grad 5) | 9,9·10⁻⁴ | 1,9·10⁻⁴ | 1,0·10⁻⁴ |
| Gauß 4 × 4 (16 Punkte) | 9,9·10⁻⁵ | 2,4·10⁻⁵ | 1,4·10⁻⁵ |
| Gauß 5 × 5 (25 Punkte) | 6,8·10⁻⁶ | 1,7·10⁻⁶ | 1,5·10⁻⁶ |
| Gauß 6 × 6 (36 Punkte) | 5,1·10⁻⁷ | 1,4·10⁻⁷ | 1,3·10⁻⁷ |

Dunavant 7 mit der Unterteilung 0,3 braucht 30 Punkte für 8,4·10⁻⁶. Der Krümmungsterm bringt nur einen Faktor 1,4: Nicht
die Singularität am Fußpunkt begrenzt, sondern der Grad der Blattregel. Der Integrand ist auf der Skala des Abstands
glatt, dort sind Regeln hohen Grades viel wirksamer als Unterteilung. Stufe 2 wurde deshalb nicht eingebaut.

**Änderung.** `QuadRule::conical(n)`: Gauß-Legendre n × n auf dem Quadrat mit Duffy-Abbildung (exakt bis Grad 2n − 2).
`CurvedNearParams::outer_rule` und `correction_rule` wählen die Blattregel der äußeren Integration und der Korrektur
(0 = Dunavant 7). Neue Voreinstellung: Gauß 5 × 5, Kriterien 1,5/1,5. Die Adaptivität bleibt, damit sehr nahe Punkte
(gradierte, unregelmäßige Netze) weiter unterteilt werden.

**Abstimmung** (`prototype/curved/near_rules.cpp`; nahe getrennte Paare gegen Gauß 8 × 8 mit 0,3/0,3; diese Referenz stimmt mit dem streng gerechneten
doppelt adaptiven Verfahren auf 0,7–1,2·10⁻⁷):

| Einstellung | Ikosaeder 320 | Ikosaeder 1 280 | Gmsh-Kugel 320 | µs je Paar |
|---|---:|---:|---:|---:|
| Dunavant 7, 0,3/0,3 (v0.49) | 5,2·10⁻⁶ | 4,8·10⁻⁶ | 9,5·10⁻⁶ | 217–244 |
| Dunavant 7, 0,5/0,5 (schnell bis v0.51) | 2,3·10⁻⁵ | 3,9·10⁻⁵ | 3,6·10⁻⁵ | 49–53 |
| **Gauß 5, 1,5/1,5 (Voreinstellung)** | 6,2·10⁻⁷ | 1,1·10⁻⁶ | 2,6·10⁻⁶ | 69–82 |
| Gauß 4, 1,0/1,0 (schnell) | 2,5·10⁻⁵ | 2,5·10⁻⁵ | 3,7·10⁻⁵ | 50–51 |
| Gauß 6, 1,5/1,5 | 2,6·10⁻⁸ | | 1,9·10⁻⁷ | 137–174 |
| Gauß 7, 2,0/2,0 | 5,1·10⁻⁹ | | | 233 |

Größere Kriterien als 1,5 ändern auf den Kugeln fast nichts mehr (dort wird dann kaum noch unterteilt).

**Wirkung auf die Streurechnung** (ein Kern; „streng“: Gauß 7 × 7 mit 1,0/1,0):

| Fall | σ_ext v0.51 gegen streng | v0.52 gegen streng | Aufbau v0.51 → v0.52 |
|---|---:|---:|---:|
| Glas, 320 Elemente | 4,6·10⁻⁸ | 2,6·10⁻⁹ | 7,8 → 3,9 s |
| Gold, 320 Elemente | 2,7·10⁻⁶ | 4,7·10⁻⁸ | 7,8 → 3,8 s |
| Gold, 1 280 Elemente | 9,5·10⁻⁷ | 1,5·10⁻⁸ | 36,9 → 22,6 s (Nahquadratur 27,6 → 12,7 s) |

Die Voreinstellung ist 20- bis 60-mal genauer und halbiert den Aufbau. Die schnelle Einstellung (Gauß 4) liegt bei
1,3·10⁻⁶ (Gold 320) und spart gegenüber der Voreinstellung nur noch 10–15 % des Aufbaus.

**Nebenbefund.** Gold mit 320 Elementen gibt jetzt −0,0067 % gegen Mie, mit der strengen Quadratur ebenso. Die früheren
Werte −0,0069 % (Linux) und −0,0065 % (Windows) unterschieden sich um den Quadraturfehler von v0.49 (2,7·10⁻⁶), der auf
beiden Plattformen verschieden ausfiel.

**Prüfung.** `test_curved` (5): Voreinstellung 6,1·10⁻⁷ (Schwelle 3·10⁻⁶, vorher 1·10⁻⁵), schnell 1,9·10⁻⁵, Dunavant 7
mit 0,3/0,3 4,7·10⁻⁶ gegen das streng gerechnete doppelt adaptive Verfahren. Python: Felder `outer_rule`,
`correction_rule`, Voreinstellung und schnelle Einstellung gegen doppelt adaptiv.

**Nächster Engpass.** Bei 1 280 Elementen braucht die Nahquadratur 12,7 s; davon entfallen jetzt etwa 5 s auf
Sauter-Schwab (benachbarte Paare). Die H-Matrizen brauchen 10 s.

## Anisotrope Sauter-Schwab-Regeln (v0.53)

**Messung** (`prototype/curved/ss_orders.cpp`; Einträge benachbarter Paare gegen isotrope Ordnung 12, Gold innen
k = 0,09 + 1,66i). Nach v0.52 war Sauter-Schwab die größte Fehlerquelle der Quadratur: Bei isotroper Ordnung 5 (bis v0.52)
lagen die Einträge auf dem Ikosaeder (320 Elemente) bei 2,9·10⁻⁶ (Ecke), 6,0·10⁻⁶ (Kante) und 2,6·10⁻⁵ (Selbstterm), σ_ext
von Gold um 9,8·10⁻⁷ neben der Ordnung 9 – 20-mal mehr als die Nahquadratur. Die isotrope Ordnung konvergiert etwa eine
Dekade je Ordnung; auf der Gmsh-Kugel nur etwa Faktor 4, mit Ausreißern bei verzerrten Elementen (längste Kante/Höhe
1,7–3,1, gleichseitig 1,15): dort Ecke bis 3,9·10⁻⁴, Selbstterm bis 3,5·10⁻⁴ bei Medianen wie auf dem Ikosaeder.

**Welche Richtung begrenzt.** Eine Richtung der Sauter-Schwab-Abbildung (ξ, η₁, η₂, η₃) von 5 auf 8 angehoben:

| Ordnungen (ξ, η₁, η₂, η₃) | Ecke | Kante | Selbstterm |
|---|---:|---:|---:|
| 5, 5, 5, 5 | 2,9·10⁻⁶ | 6,0·10⁻⁶ | 2,6·10⁻⁵ |
| 8, 5, 5, 5 | 2,9·10⁻⁶ | 6,0·10⁻⁶ | 2,6·10⁻⁵ |
| 5, 8, 5, 5 | 1,8·10⁻⁶ | 6,0·10⁻⁶ | 2,6·10⁻⁵ |
| 5, 5, 8, 5 | 2,8·10⁻⁶ | 6,1·10⁻⁶ | 2,6·10⁻⁵ |
| 5, 5, 5, 8 | 2,9·10⁻⁶ | 6,2·10⁻⁶ | **3,9·10⁻⁸** |

Der Selbstterm hängt allein an η₃; die Kante an η₂ und η₃ gemeinsam (4, 5, 7, 7: 3,5·10⁻⁷), die Ecke an η₁ und η₂ (5, 6, 6, 5:
2,2·10⁻⁷). ξ genügt mit 4 (Kante, Selbstterm) bzw. 5 (Ecke); ξ = 3 ist überall zu wenig. Die Drehung der Ecken des
Selbstterms (größter Winkel an die Referenzecke) ändert nichts, die Regel ist über ihre sechs Teilsimplizes symmetrisch.

**Änderung.** `PairRule::sauter_schwab(Adjacency, std::array<int, 4>)` mit eigener Ordnung je Richtung;
`CurvedNearParams::ss_orders` je Nachbarschaft, Voreinstellung Ecke 5, 6, 6, 5 (900 Punkte je Teilgebiet), Kante 4, 4, 6, 6
(576), Selbstterm 4, 4, 3, 7 (336); erste Zahl 0: isotrop mit `EntryParams::ss_order`. Die Pfade konstanter und linearer
Dichten bleiben isotrop.

| Typ (Ikosaeder 320) | isotrop 5 | anisotrop | µs je Paar |
|---|---:|---:|---|
| Ecke | 2,9·10⁻⁶ | 2,2·10⁻⁷ | 102 → 152 |
| Kante | 6,0·10⁻⁶ | 6,0·10⁻⁷ | 251 → 230 |
| Selbstterm | 2,6·10⁻⁵ | 3,8·10⁻⁷ | 683 → 358 |

Auf der Gmsh-Kugel sinkt der größte Fehler des Selbstterms von 3,5·10⁻⁴ auf 1,1·10⁻⁵, der Kante von 1,0·10⁻⁴ auf 2,0·10⁻⁵,
der Ecke von 3,9·10⁻⁴ auf 9,3·10⁻⁵ (die Ausreißer bleiben, aber seltener und kleiner).

**Wirkung auf die Streurechnung** (σ_ext gegen isotrope Ordnung 9):

| Fall | isotrop 5 (bis v0.52) | anisotrop (v0.53) | isotrop 6 |
|---|---:|---:|---:|
| Ikosaeder 320, Gold | 9,8·10⁻⁷ | 2,0·10⁻⁸ | 6,2·10⁻⁸ |
| Gmsh-Kugel 320, Glas | 9,6·10⁻⁷ | 3,5·10⁻⁸ | 4,8·10⁻⁷ |
| Gmsh-Kugel 320, Gold | 2,2·10⁻⁵ | 1,4·10⁻⁷ | 5,2·10⁻⁶ |

Die anisotrope Regel ist genauer als isotrop 6 und so teuer wie isotrop 5: Aufbau Gold 1 280 auf einem Kern 22,0 s
(isotrop 5) gegen 22,1 s. Auf der Gmsh-Kugel war der Sauter-Schwab-Fehler von Gold (2,2·10⁻⁵) bisher größer als alle
übrigen Quadraturfehler zusammen.

**Prüfung.** `test_curved` (7): anisotrop gegen isotrop 12 auf 180 Elementen: Ecke 1,7·10⁻⁷, Kante 1,2·10⁻⁶,
Selbstterm 1,0·10⁻⁶ (isotrop 5: 2,5·10⁻⁶, 5,2·10⁻⁶, 2,2·10⁻⁵). Die ebene Gegenprobe (2) gegen `LinearKernelEntries`
läuft mit der isotropen Regel, damit sie bitgenau bleibt.

## Schnelleres H-Matrix-Produkt (v0.54)

**Messung** (Gold, 1 280 Elemente, ein Kern; `prototype/curved/hmatrix_params.cpp`). Das Lösen kostete so viel wie der
ganze Aufbau: bei tol = 10⁻⁶ 23 Iterationen in 20,5 s, bei 10⁻¹⁰ 45 Iterationen in 38,7 s (Aufbau 22 s). Je Iteration
werden zwei H-Matrizen angewendet, je 0,42 s. Eine H-Matrix hält 481 MB (dichte Blöcke 283 MB); das Produkt lief damit
mit 1,1 GB/s, die Speicherbandbreite eines Kerns liegt bei 7,2 GB/s.

Ursachen:
- GCC prüft nach jeder komplexen Multiplikation `std::complex<double>` auf NaN und springt dann in `__muldc3` (C99
  Anhang G). Die innere Schleife des Produkts enthielt 48 solche Aufrufstellen; die Verzweigung verhindert die
  Vektorisierung.
- Die 8 Komponenten des Ergebnisses wurden nach jeder Operation zurückgeschrieben (`y` und `z` könnten für den Compiler
  denselben Speicher bezeichnen).

**Änderung** (`CurvedHMatrix::apply`): innere Schleife y += k z in reeller Arithmetik (ac − bd, ad + bc, die Rechnung
des schnellen Zweigs von `std::complex`), Ergebnis in lokalen Akkumulatoren. Die Reihenfolge der Additionen bleibt; die
Ergebnisse sind bitgleich (σ_ext von Gold auf 17 Stellen, gleiche Iterationszahlen).

| | v0.53 | v0.54 | v0.54 mit `-DCBEM_NATIVE=ON` |
|---|---:|---:|---:|
| Produkt, dichte Blöcke | 0,27 s | 0,127 s | 0,058 s |
| Produkt, niedrigrangige Blöcke | 0,15 s | 0,098 s | 0,047 s |
| Lösen Gold 320, tol 10⁻¹⁰ (47 It.) | 7,4 s | 3,8 s | |
| Lösen Gold 1 280, tol 10⁻¹⁰ (45 It.) | 38,7 s | 22,3 s | |

Mit `-march=native` (AVX2, FMA) halbiert sich das Produkt noch einmal; die dichten Blöcke laufen dann mit 4,9 GB/s nahe
der Bandbreite, und der Aufbau wird 15 % schneller (Ergebnisse wegen FMA nicht mehr bitgleich). `CBEM_NATIVE` bleibt
in der Voreinstellung aus (portable Programme und Wheels); für eigene Rechnungen lohnt es sich.

**Partition** (gleiche Messung, Fehler des Produkts gegen ε = 10⁻⁸):

| leaf / eta / sep_factor | Aufbau | Produkt | Speicher (dicht) | Fehler |
|---|---:|---:|---:|---:|
| 32 / 1 / 3 (Voreinstellung) | 5,2 s | 0,42 s | 481 MB (283) | 1,4·10⁻⁶ |
| 64 / 1 / 3 | 4,8 s | 0,57 s | 631 MB (491) | 9,1·10⁻⁷ |
| 32 / 2 / 3 | 4,1 s | 0,39 s | 438 MB (283) | 1,6·10⁻⁶ |
| 64 / 2 / 2 | 4,2 s | 0,36 s | 405 MB (252) | 2,3·10⁻⁶ |

(Zeiten vor der Änderung des Produkts.) `eta = 2` spart 20 % des Aufbaus bei kaum größerem Fehler. `HMatrixParams` gilt
für alle Pfade; die Voreinstellung bleibt deshalb.

**Nächste Schritte.** Dieselbe Umstellung für `KernelHMatrix` (konstante und lineare Dichten; 45 Aufrufstellen von
`__muldc3`), HODLR (23) und dichte Blöcke (34) – bitgleich, also ohne Änderung der Ergebnisse. Danach Speicherung in
einfacher Genauigkeit (complex64): halbiert den Speicher und, weil die dichten Blöcke mit `-march=native` an der
Bandbreite liegen, etwa auch das Produkt.

## ACA-Toleranz 10⁻⁵ für gekrümmte Elemente (v0.56)

Seit v0.52/v0.53 liegen die Quadraturfehler bei etwa 2·10⁻⁸ auf σ_ext; der Kompressionsfehler der ACA mit ε = 10⁻⁴
(1,5·10⁻⁶) dominierte. Messung (ein Kern, H-Matrix in einfacher Genauigkeit, Fehler gegen ε = 10⁻⁷):

| Gold 1 280 | Fehler σ_ext | Aufbau | Speicher | Lösen (tol 10⁻¹⁰) |
|---|---:|---:|---:|---:|
| ε = 10⁻⁴ | 1,5·10⁻⁶ | 21,6 s | 477 MB | 45 It. × 0,499 s = 22,5 s |
| ε = 10⁻⁵ | 1,6·10⁻⁷ | 22,8 s | 549 MB | 43 It. × 0,551 s = 23,7 s |
| ε = 10⁻⁶ | 1,7·10⁻¹⁰ | 25,5 s | 626 MB | 43 It. × 0,651 s = 28,0 s |

Bei 320 Elementen: 1,7·10⁻⁶ (10⁻⁴), 4,4·10⁻⁸ (10⁻⁵), 2,7·10⁻⁹ (10⁻⁶) bei gleicher Zeit. Voreinstellung für gekrümmte
Elemente jetzt 10⁻⁵ (`curved_hmatrix_params()`, Standardwert von `CurvedHMatrix`, `CurvedScatteringProblem` und der
Python-Anbindung); 10–40-mal genauer für etwa 5 % Zeit und 15 % Speicher. Die übrigen Pfade bleiben bei 10⁻⁴. Gold mit
320 Elementen gibt jetzt −0,0068 % gegen Mie (40 statt 47 Iterationen).

## Aufbau: gepaartes Sauter-Schwab, H-Matrix eta = 2 mit ε = 10⁻⁶ (v0.57)

**Messung** (`prototype/curved/build_profile.cpp`; Gold, 1 280 Elemente, ein Kern, Stand v0.56): Aufbau 24,1 s, davon
H-Matrizen 10,9 s (45 %), getrennte Nahpaare 6,5 s (27 %), Sauter-Schwab 6,3 s (26 %; davon Eckpaare 3,5 s, Kantenpaare
1,9 s, Selbstterme 0,9 s), Rest (Transmission, ψ, Quadratur) 0,05 s.

**Gepaartes Sauter-Schwab.** Eine Regel auf τ_i × τ_j integriert auch das Paar (j, i): x′ = y auf τ_j, y′ = x auf τ_i,
z′ = −z, die Normale gehört zu x. Für Ecken- und Kantenpaare werden beide Blöcke in einem Durchgang berechnet
(`lambda_sauter_schwab_pair`); Kern und Geometrie je Punkt nur einmal. Der Block (i, j) bleibt bitgleich, der Block (j, i)
ist so genau wie direkt gerechnet (gegen isotrope Ordnung 12: Ecke 1,7·10⁻⁷, Kante 1,2·10⁻⁶). Nahfeld-Cache 13,1 → 11,4 s.

**H-Matrix.** Partition bei ε = 10⁻⁵ (`prototype/curved/hmatrix_params.cpp`, Produkt mit Zufallsvektor gegen ε = 10⁻⁸):
eta = 2 spart 14 % Aufbau, 10 % Produkt und 11 % Speicher bei gleichem Fehler des Produkts (1,7·10⁻⁷ statt 1,5·10⁻⁷);
größere Blätter oder sep_factor = 2 bringen nichts oder verschlechtern den Fehler. σ_ext reagiert aber empfindlicher
(Gold, gegen eta = 1 mit ε = 10⁻⁷):

| eta / ε | Fehler 320 | Fehler 1 280 | Aufbau 1 280 | Speicher | Lösen 1 280 |
|---|---:|---:|---:|---:|---:|
| 1 / 10⁻⁵ (v0.56) | 4,4·10⁻⁸ | 1,6·10⁻⁷ | 21,8 s | 549 MB | 23,8 s |
| 2 / 10⁻⁵ | 5,9·10⁻⁷ | 5,9·10⁻⁷ | 20,2 s | 486 MB | 21,8 s |
| 1,5 / 10⁻⁵ | 5,9·10⁻⁷ | 5,5·10⁻⁷ | 20,4 s | 499 MB | 21,8 s |
| **2 / 10⁻⁶ (v0.57)** | 3,7·10⁻⁹ | 3,1·10⁻⁸ | 22,6 s | 548 MB | 23,8 s |
| 1,5 / 10⁻⁶ | 3,7·10⁻⁹ | 2,4·10⁻⁸ | 22,6 s | 565 MB | 24,4 s |

(Zeiten mit gepaartem Sauter-Schwab.) eta = 2 mit ε = 10⁻⁶ kostet so viel wie die Voreinstellung von v0.56 und ist 5- bis
12-mal genauer; die ACA ist damit so genau wie die Quadratur (≈ 2·10⁻⁸). Neue Voreinstellung in `curved_hmatrix_params()`.

**Ergebnis.** Aufbau Gold 1 280: 24,1 s (v0.56) → 23,0 s (Nahfeld 11,4 s), σ_ext 1,6·10⁻⁷ → 3·10⁻⁸ neben der Rechnung
mit ε = 10⁻⁷. Gold 320: −0,0068 % gegen Mie (40 Iterationen).

**Prüfung.** `test_curved` (7): gepaarte Blöcke (j, i) gegen isotrop 12, Block (i, j) bitgleich zur Einzelrechnung.

## Messung: H-Matrix-Aufbau gekrümmter Elemente (nach v0.57)

**Aufteilung** (Gold, 1 280 Elemente, ein Kern, eta = 2, ε = 10⁻⁶; je Wellenzahl 5,4–5,9 s): dichte Blöcke 0,6–0,7 s
(281 000 Elementpaare), Blockauswertungen der ACA 2,2–2,3 s (850 000 von 1,36 Mio. zulässigen Paaren, 63 %), ACA-Algebra
1,0–1,1 s, Nachkompression 1,5–1,7 s. Die Blöcke haben im Mittel 22 × 22 Elemente bei Rang 15; die ACA wertet deshalb
fast jedes Paar aus.

**Nachkompression.** Sie senkt den Rang von 18,6 auf 15,0, spart 11 % Speicher (311 → 278 MB) und 12 % Zeit je Produkt
(0,308 → 0,270 s) und kostet 1,7 s Aufbau je Wellenzahl. Bei 45 Iterationen mit zwei Produkten gleicht sich das aus; sie
bleibt.

**ACA auf Quadraturpunkten** (`prototype/curved/point_aca.cpp`; 30 zufällige zulässige Clusterpaare, ε = 10⁻⁶): Statt
Elementpaaren (7 × 7 Punkte, 7 Komponenten) werden einzelne Punktzeilen und -spalten der vier Kernkomponenten (s, v z)
gezogen.

| Clustergröße | Elementebene: Rang, Kernauswertungen, Zeit | Punktebene: Rang, Kernauswertungen, Zeit |
|---|---|---|
| 22 Elemente | 13,0; 23 700; 2,18 ms | 13,2; 4 480; 1,43 ms |
| 44 Elemente | 16,0; 63 200; 5,83 ms | 16,0; 11 100; 4,07 ms |

Gleicher Rang, fünfmal weniger Kernauswertungen, aber nur ein Drittel weniger Zeit: ACA-Algebra und Nachkompression
überwiegen dann. Mit der Umrechnung der Punktfaktoren auf die Basis (≈ 0,2 ms je Block) bliebe etwa −24 % auf den
ACA-Teil, −20 % auf die H-Matrizen und etwa −10 % auf den Aufbau (23 → 21 s). Nicht eingebaut; der Aufbau ist auf
H-Matrizen (≈ 11 s), getrennte Nahpaare (6,5 s) und Sauter-Schwab (≈ 4,6 s) verteilt, und mit 12 Threads dauert er bei
1 280 Elementen etwa 4 s.

## Nahfeld und Kräfte auf gekrümmten Elementen (v0.58)

**Verfahren.** Das Streufeld im Außenraum ist das Cauchy-Integral der Streuspur h_s = h − b mit der Normalen im Integral:
F_s(x) = Σ_τ Σ_a [∫_τ ψ_a(y) Φ_k(x − y) n(y) dS_y] u_{τ,a}, mit den Koeffizienten u_{τ,a} der 24N-Spur und demselben
Vorzeichen wie bei konstanten Dichten. Die Integrale in der Klammer sind die sieben Kernkomponenten der Einträge;
`CurvedKernelEntries::point_integrals` wertet sie fern (Abstand zum Schwerpunkt > 4 Umkreisradien) mit der 7-Punkt-Regel aus,
nah mit der Singularitätssubtraktion der nahen Paare (Fußpunkt, Tangentialdreieck, Gauß-Korrektur). Die Markierungen
„innen“ und „zu nah“ beziehen sich auf das Sehnennetz; als zu nah gilt zusätzlich der Bereich der größten Wölbung, in dem
ein Punkt zwischen Sehne und gekrümmter Fläche liegen kann. Die Kraftfunktionen (`force_on_sphere`, `force_on_offset`,
`fields_with_gradients`) arbeiten unverändert über den Feldauswerter `make_plane_wave_eval_curved` bzw.
`make_near_field_eval_curved`; `project_incident_curved` projiziert beliebige einfallende Felder (Strahlen, Dipole) auf die
gekrümmte Spur.

**Nahfeld gegen Mie** (Goldkugel ε = −11 + 1,2i in Wasser, ωa = 0,5, zirkular polarisiert; Abweichung von |E|² und der
optischen Chiralität C an vier Punkten in 0,05 bis 1 Radien Abstand):

| Elemente | (1,05, 0, 0) | (0, 0, 1,2) | (0,72, 0,58, 0,77) | (2, 0, 0) |
|---|---|---|---|---|
| konstant, 1 280 | −1,7 % / −0,3 % | −5,7 % / +2,4 % | −3,1 % / −0,8 % | −1,3 % / −0,02 % |
| gekrümmt, 180 | −0,60 % / −1,13 % | −0,80 % / +0,81 % | −0,48 % / −0,09 % | −0,15 % / +0,04 % |
| gekrümmt, 320 | +0,67 % / +0,16 % | −0,17 % / −0,08 % | −0,18 % / −0,05 % | −0,05 % / +0,01 % |
| gekrümmt, 720 | +0,16 % / +0,04 % | −0,04 % / +0,02 % | −0,04 % / −0,01 % | −0,01 % / +0,002 % |
| gekrümmt, 1 280 | +0,046 % / +0,012 % | −0,015 % / +0,008 % | −0,011 % / −0,003 % | −0,004 % / +0,001 % |

Bei 1 280 Elementen 40- bis 400-mal genauer als konstante Dichten; schon 320 gekrümmte Elemente sind genauer als 1 280
ebene. Von 320 auf 1 280 Elemente fällt der Fehler um den Faktor 14 (O(h⁴): 16).

**Strahlungsdruck gegen Mie** (linear polarisiert, Mie 10,629788036; Kugel R = 1,5 bzw. Parallelfläche des Sehnennetzes
im Abstand 0,2):

| Elemente | Kugel | Parallelfläche | Querkraft |
|---|---:|---:|---:|
| konstant, 1 280 | −1,52 % | −1,54 % | |
| gekrümmt, 180 | −0,357 % | −0,368 % | 2·10⁻⁹ |
| gekrümmt, 320 | −0,120 % | −0,123 % | 4·10⁻⁹ |
| gekrümmt, 720 | −0,025 % | −0,026 % | 1·10⁻⁸ |
| gekrümmt, 1 280 | −0,0081 % | −0,0083 % | 7·10⁻⁹ |

Bei 1 280 Elementen 190-mal genauer als konstante Dichten. Die Quadratur auf der Kugel (32 bzw. 48 Ringe) ändert den
Wert nicht.

**Kosten.** Direkte Summation über Punkte × Elemente: vier Punkte bei 1 280 Elementen 0,01 s, die Kraft über die Kugel
(32 × 64 Punkte) 0,3 s mit 12 Threads.

**Prüfung** (`test_curved_near_field`, Python `test_curved_elements`): allgemeine Projektion gegen die der ebenen Welle
(6·10⁻¹⁶), Fernfeldgrenze (7,6·10⁻⁴ bei R = 400 wie im ebenen Pfad), Nahfeld und Strahlungsdruck gegen Mie bei 320 und
720 Elementen mit Konvergenzordnung, Kugel gegen Parallelfläche, Querkraft, Markierungen (innen, Wölbung).

**Offen.** Kraft aus den Randspuren und aus dem Fernfeld (`force_from_traces`, `force_from_far_field`) für gekrümmte
Elemente; H-Matrix für viele Auswertepunkte (wie `NearFieldOperator`); chirales Außenmedium; einfallende Felder aus Python.

## Chirales Außenmedium für lineare und gekrümmte Elemente (v0.59)

**Verfahren** wie im Pfad konstanter Dichten (`results_chiral.md`, v0.21): Außenoperator P₊E_{k₊} + P₋E_{k₋} aus zwei
Cauchy-Operatoren (`ChiralCauchyOperator`), einfallende Helizitätswelle mit k_σ (`plane_wave_incidence`; lineare
Polarisation ist keine Eigenmode und wird abgelehnt), Extinktion und Vorwärtsamplitude nach dem optischen Theorem im
Kanal σ aus P_σ h_s. Die Transmissionsabbildung J (`transmission_map`, an jedem Quadraturpunkt) behandelte chirale Medien
auf beiden Seiten schon. Das Nahfeld auf gekrümmten Elementen rechnet das Streufeld je Helizität mit k_± (wie
`exterior_near_field`), die Kraftfunktionen folgen über den Feldauswerter.

**Goldkugel in chiralem Wasser** (ε = 1,7689, χ = 0,05; Gold ε = −11 + 1,2i; ωa = 0,5) gegen die chirale Mie-Lösung
(σ₊ = 11,765497, σ₋ = 11,912810, `tools/mie_chiral_layered.py`):

| Elemente | konstant σ₊ / σ₋ / CD | linear σ₊ / σ₋ / CD | gekrümmt σ₊ / σ₋ / CD |
|---|---|---|---|
| 180 | | −9,69 % / −9,84 % / −21,5 % | −0,367 % / −0,370 % / −0,63 % |
| 320 | −5,08 % / −5,28 % / −21,0 % | −5,71 % / −5,80 % / −12,6 % | −0,123 % / −0,124 % / −0,21 % |
| 720 | −2,37 % / −2,46 % / −9,7 % | −2,64 % / −2,68 % / −5,8 % | −0,026 % / −0,026 % / −0,044 % |
| 1 280 | −1,36 % / −1,41 % / −5,6 % | −1,51 % / −1,53 % / −3,3 % | −0,0083 % / −0,0084 % / −0,014 % |
| 2 880 | −0,61 % / −0,64 % / −2,5 % | | |

Der Zirkulardichroismus CD = σ₊ − σ₋ ist eine Differenz von 1,2 % der Extinktion; sein relativer Fehler ist im ebenen
Pfad viermal so groß wie der von σ. Gekrümmte Elemente geben ihn bei 320 Elementen 100-mal, bei 1 280 Elementen 400-mal
genauer als konstante Dichten (etwa O(h⁴)). Lineare Dichten auf ebenen Elementen verbessern σ nicht (die Geometrie
dominiert, wie in Stufe 2a), wohl aber den CD um den Faktor 1,7.

**Gegenproben** (`test_curved` (9), `test_linear` (7), `test_curved_near_field` (6)): Kugel aus dem Außenmedium
unsichtbar (σ = 8·10⁻¹⁷ bzw. 10⁻¹⁷), lineare Polarisation abgelehnt, Grenzfall χ = 10⁻⁹ gegen achiral (gekrümmt
1,8·10⁻¹⁰, linear 3,2·10⁻⁸, Nahfeld 4,5·10⁻⁹), Spiegelsymmetrie σ₊(χ) = σ₋(−χ) (gekrümmt 7·10⁻⁹ mit ε = 10⁻⁶,
linear 1,6·10⁻⁶ mit ε = 10⁻⁴).

## Nahfeld: Kosten großer Karten und einfallende Felder aus Python (v0.60)

**Kosten** (`prototype/curved/near_field_cost.cpp`; Goldkugel in Wasser, Karte in der Ebene y = 0, 12 Threads): Die
direkte Summation kostet etwa 0,1 µs je Punkt und Element (ein Kern etwa 0,7–0,9 µs).

| Elemente | Punkte | gekrümmt, direkt | eben (ab 2 000 Punkten H-Matrix) |
|---|---:|---:|---:|
| 1 280 | 9 800 | 1,6 s | 0,43 s |
| 5 120 | 10 000 | 6,6 s | 0,88 s |
| 5 120 | 40 000 | 27,4 s | 2,7 s |

Die Kraft über die Kugel (32 × 64 Punkte) braucht 0,4 s (1 280 Elemente) bzw. 1,5 s (5 120 Elemente). Da 1 280
gekrümmte Elemente genauer sind als 5 120 ebene, kostet eine Karte mit 40 000 Punkten bei gleicher Genauigkeit etwa 7 s
statt 2,7 s.

**Aufteilung** (ein Kern, 1 280 Elemente, 2 868 Punkte): nahe Paare (Singularitätssubtraktion) 13 800 mit zusammen
0,04 s; ferne Paare 3,7 Mio. zu je 0,47 µs für die Integrale (davon die 7 Kernauswertungen etwa die Hälfte), dazu das
Produkt mit der Dichte.

**Was nicht geholfen hat.**
- Die Dichte je Quadraturpunkt vorab einzurechnen (D_{τ,p,c} = Σ_a w ψ_a(y_p) e_c u_{τ,a}) und je Punkt und Element nur
  noch Kern, Komponenten und Produkte zu rechnen: 7 × 7 × 8 = 392 komplexe Produkte je Paar statt 7 × 3 × 7 + 3 × 7 × 8 =
  315, also mehr Arbeit (es gibt 7 Quadraturpunkte, aber nur 3 Basisfunktionen); ein Kern 0,9 statt 0,7 µs je Paar.
- Kachelung (Blöcke von 64 Punkten je Element) gegen den Speicherverkehr: keine Änderung, der Speicher begrenzt nicht.

Beides wurde zurückgenommen. Wesentlich schneller wird die Karte nur mit einer H-Matrix für die Auswertepunkte (wie
`NearFieldOperator` im ebenen Pfad).

**Einfallende Felder aus Python.** `CustomField.project` wählt für ein `QuadraticMesh` die Projektion auf die gekrümmte
Spur (`projection_points_curved`, `project_samples_curved`: dieselbe Regel wie `project_incident_curved`, ein
vektorisierter Aufruf von `fields(x)`); `exterior_near_field_curved` und `near_field_evaluator_curved` nehmen Python-Felder
wie der ebene Pfad (Streufeld ohne GIL, `fields(x)` einmal je Auswertung). Prüfung (Python `test_curved_elements`): eine
ebene Welle als Python-Feld gibt dieselbe Spur (10⁻¹³), dasselbe Nahfeld (10⁻¹²) und dieselbe Kraft (10⁻¹⁰) wie die des
Kerns.

## Messung: Vorkonditionierung gekrümmter Elemente (nach v0.60)

**Iterationen** (`prototype/curved/precond_baseline.cpp`; Kugel, ebene Welle; Vorkonditionierer 2(1 + J_G)⁻¹ je Element):

| Fall | Elemente | tol 10⁻⁶ mit / ohne | tol 10⁻¹⁰ mit / ohne |
|---|---:|---:|---:|
| Glas (ε = 2,25, ωa = 1) | 320 / 1 280 | 10 / 11 | 15 / 16 |
| Gold (ε = −11 + 1,2i, ωa = 0,5) | 320 | 26 / 28 | 46 / 48 |
| Gold | 1 280 | 23 / 27 | 43 / 47 |
| Gold in Wasser | 320 / 1 280 | 27 / 28, 25 / 27 | 49 / 50, 45 / 48 |

Die Iterationszahl hängt nicht vom Netz ab. Der elementweise Vorkonditionierer ändert sie kaum. Je Iteration kostet fast
nur der Operator (1 280 Elemente, 12 Threads: 0,12 s; Vorkonditionierer 0,001 s, GMRES-Verwaltung 0,01 s).

**Spektrum** (`prototype/curved/precond_spectrum.cpp`; Arnoldi mit 100 Schritten auf T M, 320 Elemente): Bei Gold liegen
die Ritz-Werte breit zwischen etwa 0,15 − 0,52i … 0,20 − 0,65i und 1,83 + 0,51i … 1,92 + 0,55i, ohne einzelne
Ausreißer. Das sind die Eigenwerte des Hauptsymbols von 2(1 + J)⁻¹T₁, die AP 1 für ε = −11 + 1,2i angibt
(0,19 − 0,54i; 0,47 + 0,81i; 1,54 − 0,81i; 1,81 + 0,54i). Die Iterationszahl ist also durch den Materialkontrast
festgelegt, nicht durch Netz oder Geometrie. Lokale Vorkonditionierer (Blöcke, HODLR) können daran nichts ändern; das
entspricht dem Befund für glatte plasmonische Körper im ebenen Pfad (`results_preconditioning.md`). Ändern ließe es sich
nur über den Operator selbst (Vorkonditionierung vom Calderón-Typ – gemessen nach v0.80 und ohne Gewinn, Abschnitt
„Messung: Calderón-Vorkonditionierung“) oder, bei vielen rechten Seiten, über Recycling und Deflation.

**Toleranz** (Fehler von σ_ext gegen tol 10⁻¹², 1 280 Elemente):

| tol | Glas | Gold | Gold in Wasser |
|---|---|---|---|
| 10⁻⁴ | 7 It., 2,4·10⁻⁴ | 16 It., 7,5·10⁻⁶ | 18 It., 2,4·10⁻⁶ |
| 10⁻⁶ (Voreinstellung) | 10 It., 2,6·10⁻⁷ | 23 It., 4,0·10⁻⁷ | 25 It., 1,0·10⁻⁷ |
| 10⁻⁷ | 11 It., 7,3·10⁻⁸ | 27 It., 9,3·10⁻⁹ | 30 It., 5,0·10⁻⁹ |
| 10⁻⁸ | 12 It., 1,7·10⁻⁹ | 32 It., 7,3·10⁻¹⁰ | 35 It., 2,1·10⁻¹⁰ |

Die Voreinstellung 10⁻⁶ hält σ_ext auf 4·10⁻⁷, weit unter dem Diskretisierungsfehler (gegen Mie etwa 7·10⁻⁵ bei
1 280 Elementen). Für Vergleiche auf Quadraturgenauigkeit (≈ 3·10⁻⁸) genügt 10⁻⁷; 10⁻¹⁰ (Tests, Messungen) kostet fast
die doppelte Zahl an Iterationen.

## Messung: Krylov-Recycling gekrümmter Elemente (nach v0.60)

`prototype/curved/recycling_rhs.cpp`: zwölf rechte Seiten wie bei der Orientierungsmittelung (sechs Einfallsrichtungen, je
zwei Polarisationen), nacheinander gelöst mit GMRES, `RecyclingGmres` (bis 120 Richtungen) und `GcroDr` (k = 20, m = 80);
Kugel, ωa = 0,5. Iterationen gesamt und Zeit (12 Threads):

| Fall | Elemente, tol | GMRES | Recycling 120 | GCRO-DR 20/80 |
|---|---|---:|---:|---:|
| Gold (ε = −11 + 1,2i) | 320, 10⁻⁶ | 312 It., 6,8 s | 288 It., 7,5 s | 299 It., 7,2 s |
| Gold | 320, 10⁻¹⁰ | 552 It., 11,9 s | 575 It., 14,6 s | 554 It., 12,9 s |
| Gold | 1 280, 10⁻⁶ | 276 It., 38,5 s | 273 It., 40,6 s | 289 It., 39,9 s |
| nahe Dipolresonanz (ε = −2,3 + 0,2i) | 320, 10⁻⁶ | 396 It., 8,6 s | 382 It., 10,2 s | 348 It., 8,4 s |
| nahe Dipolresonanz | 320, 10⁻¹⁰ | 763 It., 16,1 s | 811 It., 19,6 s | 641 It., 15,0 s |
| nahe Dipolresonanz | 1 280, 10⁻⁶ | 348 It., 46,2 s | 384 It., 57,3 s | 356 It., 49,0 s |

Recycling spart höchstens 16 % der Iterationen (GCRO-DR, Resonanz, 10⁻¹⁰) und kaum Zeit, weil die Orthogonalisierung gegen
die gespeicherten Richtungen hinzukommt; oft braucht es sogar mehr Iterationen als GMRES. Das folgt aus dem Spektrum (Messung
oben): Die Eigenwerte liegen breit auf den vier Ästen des Hauptsymbols, ohne einzelne Ausreißer, die ein kleiner Unterraum
abfangen könnte; die Dipolresonanz der Kugel hebt sich bei diesem Materialkontrast nicht genug ab. Im ebenen Pfad waren es
10 % bei ε = −11 und 30–40 % nahe einer Resonanz (`results_dipole.md`), bei groberen Netzen mit stärkeren Ausreißern.
`CurvedScatteringProblem` bekommt daher kein `use_recycling`; die Lösungen stimmen auf tol überein (Abweichung ≤ 2·10⁻⁶).

## Nahfeldkarten mit H-Matrix (v0.61)

**Ansatz.** Wie `NearFieldOperator` im ebenen Pfad: Zeilen sind die Auswertepunkte, Spalten die Elemente, Clusterbäume
über Punkte und Schwerpunkte. Ein Block ist zulässig, wenn min(diam) ≤ η dist, dist > 3 h_max, |k| diam ≤ 20 und
zusätzlich dist > 4 r_max (r = größter Abstand der Ecken vom Schwerpunkt plus Wölbung): Dann rechnet `point_integrals` für
alle Paare des Blocks mit der 7-Punkt-Fernregel, und das Feld des Blocks ist eine Summe über Quadraturpunkte,
F(x) = Σ_q (s + v z) W_q mit z = x − y_q und W_q = n_q Σ_a w_q ψ_a(y_q) u_a. Nahe Blöcke rechnen direkt mit `point_integrals`
(Singularitätssubtraktion wie bisher).

**Messung** (`prototype/curved/near_field_hmatrix.cpp`; Goldkugel in Wasser, Karte in der Ebene y = 0, 12 Threads; Fehler
gegen die direkte Summation bezogen auf max |F_s|). Zwei Varianten der ACA+ in zulässigen Blöcken:
- **E (Elementebene):** Einträge sind die 21 Integrale `point_integrals` je Punkt und Element (3 Basisfunktionen × 7
  Komponenten).
- **P (Punktebene):** Einträge sind die 4 Komponenten des Dirac-Kerns (s, v z) je Punkt und Quadraturpunkt (28 Spalten je
  Element).

| Fall (η = 2, eps 10⁻⁴) | Aufbau + Anwendung | Fehler | Rang | Kernauswertungen |
|---|---:|---:|---:|---:|
| 1 280 × 9 968, direkt | 1,61 s | – | – | 100 % |
| E, Blatt 32 | 0,51 + 0,04 s | 3,0·10⁻⁵ | 8,2 | 15,5 % |
| P, Blatt 32 / 64 / 128 | 0,41 / 0,43 / 0,45 s + 0,05–0,10 s | 2,5 / 2,3 / 6,7·10⁻⁵ | 8,2–8,9 | 5,9 / 5,2 / 4,5 % |
| P, Blatt 64, ohne Nachkompression | 0,23 + 0,08 s | 2,0·10⁻⁵ | 12,5 | 5,2 % |
| 5 120 × 39 912, direkt | 26,6 s | – | – | 100 % |
| E, Blatt 32 | 3,03 + 0,14 s | 3,5·10⁻⁵ | 8,8 | 5,5 % |
| P, Blatt 64 | 2,76 + 0,27 s | 4,0·10⁻⁵ | 9,5 | 1,7 % |
| P, Blatt 64, ohne Nachkompression | 1,83 + 0,40 s | 4,2·10⁻⁵ | 13,7 | 1,7 % |

Mit eps = 10⁻⁶ (P, Blatt 64): 1 280 × 9 968 0,89 + 0,08 s mit, 0,40 + 0,11 s ohne Nachkompression; 5 120 × 39 912
7,05 + 0,38 s mit, 3,13 + 0,52 s ohne; Fehler jeweils 2,6–2,8·10⁻⁷.

Was die Zeit bestimmt:
- **Arithmetik der ACA, nicht die Kernauswertungen.** P braucht nur 1,7 % der Kernauswertungen der direkten Summation.
  Fast die ganze Zeit geht in die Arithmetik der ACA+ (Reste, Kreuzterme, Referenzen: O(r²(m + 28 n)) je Block; 5 120 × 39 912:
  19 s Rechenzeit über alle Threads) und in die Nachkompression (QR und SVD, 12 s; bei eps = 10⁻⁶ 44 s).
- **Nachkompression.** Für eine einmalige Anwendung ist sie überflüssig: Ohne sie wird der Aufbau 35–55 % schneller, das
  Produkt etwas langsamer (höherer Rang), der Fehler bleibt.
- **Betragsquadrate statt `std::abs`.** In der Pivotsuche ersetzt (`std::abs` einer komplexen Zahl ruft `hypot`), sparen sie
  nur 5–20 % der ACA-Zeit; `aca.cpp` (gemeinsamer Code) bleibt unverändert.
- **E gegen P.** E ist ähnlich schnell, braucht aber dreimal so viele Kernauswertungen (jede Zeile rechnet `point_integrals`).
- **Speicher.** Gespeichert bräuchte die H-Matrix 1,1–2,4 GB bei 40 000 Punkten, vor allem für die dichten Blöcke
  (21 komplexe Zahlen je Paar). Daher wird jeder Block nach dem Aufbau sofort angewandt und verworfen.

Bei der ersten Messung war der Prototyp ohne `-DCBEM_USE_OPENMP` gebaut; seine eigenen Schleifen liefen dann auf einem Kern,
und die H-Matrix sah fünfmal langsamer aus (Summe der Blockzeiten = Wandzeit).

**Umsetzung** (`scattered_field_curved_hmatrix`): Variante P, η = 2, Blattgröße 64, ACA+ ohne Nachkompression, jeder Block
sofort angewandt (Summen je Thread). `exterior_near_field_curved` nutzt sie ab `hmatrix_min_points` Punkten mit
`NearFieldOptions` (Voreinstellung `curved_near_field_options()`: 4 000 Punkte, eps = 10⁻⁶; eben 2 000 Punkte und 10⁻⁴).
Die Toleranz 10⁻⁶ hält den Fehler bei 3·10⁻⁷ von max |F_s|, weit unter dem Diskretisierungsfehler (|E|² 5·10⁻⁴ bei 1 280
Elementen); 10⁻⁴ gäbe 4·10⁻⁵.

**Kosten** (`prototype/curved/near_field_cost.cpp`, Bibliothek, 12 Threads):

| Punkte | 1 280: direkt / H-Matrix | eben | 5 120: direkt / H-Matrix | eben |
|---:|---:|---:|---:|---:|
| 1 000 | 0,19 / 0,22 s | 0,10 s | 0,81 / 1,38 s | 0,40 s |
| 1 976 | 0,34 / 0,31 s | 0,18 s | 1,55 / 1,82 s | 0,76 s |
| 4 000 | 0,66 / 0,40 s | 0,20 s | 2,98 / 2,26 s | 0,56 s |
| 9 968 | 1,68 / 0,56 s | 0,46 s | 7,39 / 2,79 s | 0,97 s |
| 39 912 | 6,71 / 1,36 s | 1,44 s | 30,6 / 4,36 s | 2,90 s |

Fehler des Gesamtfelds E höchstens 3,2·10⁻⁷ (bezogen auf max |E|). Die Schwelle liegt bei 4 000 Punkten, weil die H-Matrix
mit 5 120 Elementen erst ab etwa 3 000 Punkten gewinnt. Für die Kraft über die Kugel (32 × 64 = 2 048 Punkte) bleibt die
direkte Summation schneller: 1 280 Elemente 0,36 statt 0,43 s, 5 120 Elemente 1,53 statt 2,73 s. Kräfte rechnen daher wie
bisher (gleiche Werte). Da 1 280 gekrümmte Elemente genauer sind als 5 120 ebene, kostet eine Karte mit 40 000 Punkten bei
gleicher Genauigkeit jetzt 1,4 s statt 2,9 s eben (vorher gekrümmt 7 s).

**Prüfung** (`test_curved_near_field`, Teil 7; 320 Elemente, 4 140 Punkte bis 0,01 Radien vor der Kugel): eps 10⁻⁶ Fehler
1,5·10⁻⁷, eps 10⁻⁴ 2,1·10⁻⁵, Gesamtfeld im chiralen Außenmedium (zwei Helizitäten, χ = 0,05) 1,2·10⁻⁷; Python
(`test_curved_elements`): H-Matrix gegen direkte Summation und `options`.

## Geschichtete Körper auf gekrümmten Elementen (v0.62)

**Formulierung** wie `LayeredScatteringProblem` (`results_coated.md`): je Fläche die Außenspur (24 Unbekannte je Element),
je Gebiet ein `CurvedCauchyOperator` auf seinem Rand (Flächen mit ihren eigenen Außennormalen, Vorzeichen in der Dichte),
je Fläche die Galerkin-Projektion J_G der Transmissionsabbildung für ihr Mediumpaar (`curved_transmission_blocks`, aus
`CurvedTransmissionOperator` herausgezogen, bitgleich). Für einen homogenen Körper ist das System T₁ von
`CurvedScatteringProblem`.

**Messung vor dem Einbau** (`prototype/curved/layered.cpp`, System aus den Bausteinen zusammengesetzt; Goldkern ε = −11 + 1,2i
mit Radius 1, Glasschale ε = 2,25 der Dicke d, ωa = 0,5, gegen Aden-Kerker `tools/mie_coated.py`; konstante Dichten mit
`LayeredScatteringProblem` auf denselben Ikosaedernetzen; n = 8: 1 280 Elemente je Fläche; 12 Threads):

| d | n | gekrümmt: σ_ext | Schichtwirkung gegen ohne Schicht | konstant: σ_ext | Schichtwirkung gegen neutral | Aufbau gekrümmt |
|---:|---:|---:|---:|---:|---:|---:|
| 0,2 | 4 | +8·10⁻⁶ | +1·10⁻⁵ | +1,36 % | −2,6 % | 3,1 s |
| | 8 | +2·10⁻⁶ | < 10⁻⁵ | +0,32 % | −0,71 % | 17 s |
| 0,05 | 4 | +1,7·10⁻⁴ | +0,08 % | +2,23 % | −4,5 % | 24 s |
| | 8 | +2,5·10⁻⁵ | +0,012 % | +0,90 % | −1,3 % | 44 s |
| 0,02 | 4 | +4·10⁻⁵ | +0,05 % | −0,07 % | −4,4 % | 104 s |
| | 8 | +1,6·10⁻⁵ | +0,017 % | +0,48 % | −2,2 % | 135 s |
| 0,01 | 4 | −2·10⁻⁶ | −0,004 % | −1,91 % | +2,5 % | 323 s |
| | 8 | +8·10⁻⁶ | +0,017 % | −0,04 % | −1,5 % | 443 s |

(Exakt: σ_ext = 4,3428, 2,3366, 2,0368, 1,9436; ohne Schicht 1,8536.) Lösen: 2,5 s (n = 4) bzw. 15 s (n = 8), 37–44
Iterationen wie konstant.

- **Genauigkeit:** Gekrümmte Elemente sind 100- bis 1 000-mal genauer.
- **Kein neutraler Vergleich nötig:** Der Konsistenzfehler dünner Schichten im konstanten Pfad (neutrale Schale bis 6,7 %
  daneben) ist gekrümmt höchstens 0,08 %. Die Wirkung der Schicht stimmt direkt gegen die Rechnung ohne Schicht auf etwa
  2·10⁻⁴, auch bei d/h = 0,03. Die Differenz zur neutralen Rechnung ist gekrümmt sogar ungenauer (bis 1,5 % bei n = 4,
  d = 0,01): Die beschichtete Rechnung ist genauer als die neutrale, deren Fehler sich dann nicht mehr heraushebt, sondern
  hinzukommt.
- **Zufällige Treffer im konstanten Pfad:** Einzelwerte wie −0,04 % (n = 8, d = 0,01) sind Fehlerausgleich; die Schichtwirkung
  ist dort um 1,5 % falsch.

**Nahquadratur über die Schicht.** Ohne Anpassung wächst der Aufbau mit abnehmendem d stark: n = 4, d = 0,05: 76 s; d = 0,02:
mehr als 10 Minuten (abgebrochen). Die äußere Integration verfeinert das Element, bis jedes Teilstück klein gegen seinen
Abstand zum inneren Element ist, bei parallelen Flächen also flächig auf die Größe d. Zwei Änderungen
(`CurvedNearParams::adapt_to_boundary`, Voreinstellung für geschichtete Körper `curved_layered_near_params()`; sonst aus,
bestehende Rechnungen bitgleich):
1. **Randabstand** wie im ebenen Pfad (`results_coated.md`): Liegt ein Teilstück ganz auf einer Seite der Fläche des inneren
   Elements (Höhen der Ecken über ihren Fußpunkten mit gleichem Vorzeichen), ist das Innenintegral tangential glatt und nur über
   dem Rand des inneren Elements singulär; dann zählt der Abstand zum Rand.
2. **Abstände zur gekrümmten Fläche** statt zum Sehnendreieck minus 4/3 der Wölbung: über den Fußpunkt (`tangent_at`) bzw. die
   quadratischen Randkurven (Goldener Schnitt). Bei n = 4 ist die Wölbung (etwa 0,011) so groß wie die Schicht; die
   Sehnenschätzung ließ den Abstand dann auf fast null schrumpfen.

Kosten je Element der Schale gegen alle nahen Elemente des Kerns (`prototype/curved/layered_pairs.cpp`, n = 4, etwa 50 Paare,
ein Thread; in Klammern das übereinanderliegende Paar):

| d (d/h) | Voreinstellung | nur Randabstand | Randabstand und gekrümmte Abstände |
|---|---:|---:|---:|
| 0,2 (0,56) | 0,008 s (1 ms) | 0,008 s | 0,007 s (1 ms) |
| 0,05 (0,16) | 0,18 s (86 ms) | 0,16 s | 0,135 s (54 ms) |
| 0,02 (0,07) | 2,5 s (1,65 s) | 1,7 s | 0,63 s (0,36 s) |
| 0,01 (0,03) | – | 7,0 s | 2,0 s (1,15 s) |

Die Einträge ändern sich um höchstens 1,7·10⁻⁸ (bezogen auf den größten Eintrag). Lockerere Kriterien sparen weitere 30–35 %
(äußeres Kriterium 3: Abweichung 3·10⁻⁸ bis 1·10⁻⁷; Korrektur 3: 1–7·10⁻⁶), sind aber nicht eingestellt. Die verbleibenden
Kosten wachsen etwa wie (h/d)^1,5, die Hälfte trägt das übereinanderliegende Paar: Dort verfeinert die äußere Integration ein
Band der Breite d um die Kanten, über denen die Kanten des inneren Elements liegen. Weniger würde eine zu den Kanten hin
gradierte äußere Regel kosten (offen).

**Umsetzung** (`CurvedLayeredScatteringProblem`, `curved_layered_problem.hpp`): `CurvedLayeredGeometry` mit `add_body`,
`add_layered_body`, `add_coated_body` (Parallelflächen über `offset_surface(QuadraticMesh)`: Ecken und Kantenmitten entlang der
gemittelten Normalen der angrenzenden gekrümmten Elemente; Kugel n = 4, d = 0,1: Radiusfehler der Knoten 4·10⁻⁹), auch
mehrere Körper und chirale Schichten oder Außenmedien. **Prüfung** (`test_curved_layered`, n = 4):
- ohne Schicht wie `CurvedScatteringProblem` (ein und zwei Körper, gleiche Nahquadratur: σ auf 12 Stellen gleich);
- gegen Aden-Kerker: Schale 0,2: Q_ext 8·10⁻⁶; Schale 0,1: 2·10⁻⁴ (auch über `add_coated_body`); Doppelschale (Glas bis 1,1,
  ε = 4 bis 1,2): 5·10⁻⁴; S(0) jeweils 4–6·10⁻⁴ (der Imaginärteil ist schon für die homogene Kugel bei 320 Elementen auf 1·10⁻³
  genau, bei 1 280 auf 7·10⁻⁵); optisches Theorem;
- chirale Glasschale (χ = 0,1) gegen `tools/mie_chiral_layered.py`: σ₊ 2·10⁻⁶, σ₋ 2·10⁻⁵, Zirkulardichroismus auf 1 %,
  Spiegelsymmetrie σ_s(χ) = σ_{−s}(−χ) auf 2·10⁻⁹;
- Nahquadratur mit Randabstand gegen die Voreinstellung über eine Schicht d = 0,05: 1,7·10⁻⁸.

## Aufbau dünner Schichten (v0.63)

**Wohin die Zeit geht** (`prototype/curved/thin_layer_cost.cpp` mit einer gezählten Kopie der Nahquadratur; n = 4, ein Thread,
Element 0 der Schale gegen die nahen Elemente des Kerns, Voreinstellung v0.62):

| d (d/h) | übereinanderliegendes Paar: äußere Blätter / Korrekturblätter je Außenpunkt / Zeit | übrige Paare je Paar |
|---|---|---|
| 0,05 (0,16) | 60 / 19 / 53 ms | 4,7 / 6,7 / 1,7 ms |
| 0,02 (0,07) | 204 / 35 / 361 ms | 8,8 / 14 / 5,9 ms |
| 0,01 (0,03) | 486 / 49 / 1 140 ms | 16 / 22 / 17 ms |
| 0,005 (0,02) | 994 / 63 / 3 040 ms | 27 / 31 / 40 ms |

Jedes Blatt hat 25 Punkte; das übereinanderliegende Paar braucht bei d = 0,01 etwa 15 Mio. Kernauswertungen. Die äußeren
Blätter wachsen etwa wie h/d (Band der Breite d um die Kanten), die Korrekturblätter um etwa 14 je Halbierung von d (adaptive
Verfeinerung um den Fußpunkt bis auf die Größe d).

**Kriterien und Regeln** (`prototype/curved/thin_layer_rules.cpp`; Fehler je Paar bezogen auf dessen größten Eintrag, gegen
eine Referenz mit Kriterien 0,6/0,6 und Gauß 6 × 6):

| Variante | n = 4, d = 0,02 | n = 4, d = 0,01 | n = 8, d = 0,01 | Fehler je Paar |
|---|---:|---:|---:|---:|
| v0.62 (äußeres Kriterium 1,5, Korrektur 1,5, Gauß 5) | 0,61 s | 1,89 s | 0,56 s | 0,9–1,3·10⁻⁶ |
| äußeres Kriterium 3 | 0,39 s | 1,26 s | 0,37 s | 1,0–1,3·10⁻⁶ |
| äußeres Kriterium 5 | 0,36 s | 1,15 s | 0,31 s | 1,0–1,3·10⁻⁶ (global etwas größer) |
| Korrektur 2 / 3 | 0,33 / 0,28 s | 1,09 / 0,86 s | 0,34 / 0,33 s | 1,3–2,3·10⁻⁶ / 3–7·10⁻⁶ |
| Gauß 4 statt 5 | 0,11 s | 0,35 s | 0,11 s | 3–6·10⁻⁵ |

Das äußere Kriterium 3 kostet keine Genauigkeit: Über einer Schicht ist das Innenintegral tangential sehr glatt.

**Korrektur in Polarkoordinaten** (`CurvedNearParams::polar_radial`, `polar_angular`, `polar_below`;
`prototype/curved/thin_layer_polar.cpp`). Das Referenzdreieck wird am Fußpunkt in drei Teildreiecke zerlegt und jedes am
Lotfußpunkt auf seiner Gegenkante noch einmal geteilt. Je Teil wird Gauß entlang der Kante verwendet, sinh-gestaucht mit der
Skala Lotabstand durch Kantenlänge, und radial Gauß nach ρ = δ sinh(μt) mit δ = Abstand des Punktes von der Fläche durch die
Länge des Strahls. Ohne die Teilung am Lotfußpunkt lagen Punkte über der Nähe einer Kante bei 5–7·10⁻⁴, weil der Integrand
entlang der Kante auf der Skala des Kantenabstands variiert.

| Fall | adaptiv | polar 8 × 6 | polar 10 × 8 | polar 8 × 6 unter 0,3 h |
|---|---|---|---|---|
| Schicht n = 4, d = 0,02 | 0,43 s / 1,3·10⁻⁶ | 0,24 s / 5·10⁻⁷ | 0,39 s / 5·10⁻⁷ | 0,21 s / 1,3·10⁻⁶ |
| Schicht n = 4, d = 0,01 | 1,39 s / 1,0·10⁻⁶ | 0,51 s / 6·10⁻⁷ | 0,81 s / 6·10⁻⁷ | 0,47 s / 1,1·10⁻⁶ |
| Schicht n = 8, d = 0,01 | 0,37 s / 1,3·10⁻⁶ | 0,25 s / 1,3·10⁻⁶ | 0,39 s / 1,3·10⁻⁶ | 0,21 s / 1,3·10⁻⁶ |
| Schicht n = 8, d = 0,002 | 4,7 s / 1,3·10⁻⁶ | 1,32 s / 1,3·10⁻⁶ | 2,2 s / 1,3·10⁻⁶ | 1,31 s / 1,3·10⁻⁶ |
| eine Fläche, nahe Paare | 0,002 s / 8·10⁻⁷ | 0,016 s / 6·10⁻⁷ | 0,025 s / 6·10⁻⁷ | 0,002 s / 8·10⁻⁷ |

(Zeiten je Element, alle mit äußerem Kriterium 3.) Die polare Regel hängt nicht vom Abstand ab; für Punkte weiter weg (eine
Fläche) genügt adaptiv ein Blatt, daher die Schwelle. Im Nahfeld (24 Punkte 0,001 … 0,3 über Mitte, Kanten und Ecke eines
Elements) ist polar 10 × 8 auf 1,4·10⁻⁷ genau. Adaptiv sind es bis Höhe 0,1 schon 3·10⁻⁷; der größte adaptive Fehler (6·10⁻⁶)
liegt in Höhe 0,3, etwa eine Elementgröße, wo ein einziges Blatt verwendet wird.

**Gesamtproblem** (`prototype/curved/layered_build.cpp`, Goldkern mit Glasschale d = 0,01, 12 Threads):

| | v0.62 | äußeres Kriterium 3 | dazu polar 8 × 6 unter 0,3 h (Voreinstellung v0.63) |
|---|---:|---:|---:|
| 2 × 320 Elemente: Aufbau / σ gegen Aden-Kerker | 288 s / −2,04·10⁻⁶ | 217 s / −2,09·10⁻⁶ | 80 s / −3,17·10⁻⁶ |
| 2 × 1 280 Elemente | 427 s / +7,93·10⁻⁶ | 321 s / +7,90·10⁻⁶ | 161 s / +7,94·10⁻⁶ |

Bei d = 0,02 und n = 4 verkürzt das äußere Kriterium allein den Aufbau von 99 auf 74 s; σ ändert sich in der achten Stelle.
`curved_layered_near_params()` enthält seit v0.63 beides; `CurvedNearParams{}` ist unverändert. Es bleibt das Band der Breite d
um die Kanten übereinanderliegender Elemente (etwa h/d äußere Blätter); dafür wäre eine zu den Kanten hin gradierte äußere
Regel nötig.

**Prüfung** (`test_curved_layered`, Teil 5): Einträge über eine Schicht d = 0,02 (d/h = 0,07) mit der Voreinstellung gegen die
Referenz 1,3·10⁻⁶ je Paar; Nahfeldpunkte mit polar 10 × 8: 1,4·10⁻⁷ (adaptiv 6,1·10⁻⁶ in Höhe 0,3).

## ACA auf Quadraturpunkten (v0.64)

**Idee** (Messung nach v0.57, `prototype/curved/point_aca.cpp`): In einem zulässigen Block rechnet `block_far` mit der
7-Punkt-Regel je Element. Die sieben Komponenten hängen linear von den vier Kernwerten G = (s, v z_x, v z_y, v z_z) ab, mit
Koeffizienten aus der Normalen n(y_q):

  K_c^{ab}(s, t) = Σ_p Σ_q (w ψ_a)(x_p) (w ψ_b)(y_q) A_c(G(x_p − y_q), n(y_q)).

Die ACA auf Elementpaaren wertet für jede Zeile eine ganze Elementzeile aus (7 × 7 Punktpaare je Element) und berechnet bei
Blöcken von im Mittel 22 × 22 Elementen und Rang 15 fast jedes Paar. Die ACA auf den Punkten approximiert stattdessen G
(Zeilen: Punkte x, Spalten: (Kernwert, Punkt y)), wie die gemeinsame ACA der ebenen Elemente, und braucht etwa fünfmal
weniger Kernauswertungen.

**Umsetzung** (`HMatrixParams::point_aca`, nur `CurvedHMatrix`): ACA bzw. ACA+ auf G mit derselben Toleranz, dann

- U(3 s + a, k) = Σ_p (w ψ_a)(x_p) u_k(x_p),
- V(c n + 3 t + b, k) = Σ_q (w ψ_b)(y_q) A_c(w_k(y_q), n(y_q)),

also dieselbe Darstellung wie bisher (U: m × r, V: 7n × r), danach dieselbe Nachkompression. Produkt, einfache Genauigkeit
und Speicherformat bleiben unverändert. Spalten werden je Punkt y zwischengespeichert, Zeilen lesen dort mit. Nicht mit
`exact_in_lowrank` (dort Elementebene). Voreinstellung zunächst aus.

**Genauigkeit** (`test_curved`, Teil 10; 720 Elemente, double, Produkt gegen die Elementebene mit ε = 10⁻¹⁰):

| k | Punkte: Fehler / Rang | Elementpaare: Fehler / Rang | Speicher Punkte / Elementpaare |
|---|---:|---:|---:|
| 0,5 (außen) | 3,5·10⁻⁸ / 12,5 | 3,6·10⁻⁸ / 12,5 | 1,000 |
| 0,09 + 1,66i (Gold) | 1,4·10⁻⁸ / 12,9 | 1,4·10⁻⁸ / 12,9 | 1,000 |

σ_ext der Goldkugel (320 Elemente) ändert sich um 7,9·10⁻⁹ relativ, weit unter der Quadratur (≈ 2·10⁻⁸).

**Laufzeit:** noch nicht gemessen (Aufbau 1 280 und 5 120 Elemente, ein Kern und alle Kerne). Der Linux-Rechner ist ein
Mehrbenutzer-Rechner, der Mac hat zu wenig Speicher; Laufzeiten brauchen einen Rechner ohne fremde Last. Danach wird über
die Voreinstellung in `curved_hmatrix_params()` entschieden.

## Nahfeld und Kräfte für geschichtete Körper (v0.65)

Das Feld im Außenraum hängt nur von der Spur auf seinem Rand ab, also auf den äußeren Flächen aller Körper.
`CurvedLayeredScatteringProblem` gibt diesen Rand (`exterior_mesh()`, nach außen orientiert, eigene Nummerierung) und die
Gesamtspur darauf (`exterior_trace(h)`) heraus. Damit arbeiten `exterior_near_field_curved`, `make_near_field_eval_curved`,
`make_plane_wave_eval_curved` und die Kraftfunktionen unverändert wie beim homogenen Körper. Punkte innerhalb der äußeren
Flächen, auch in den Schichten, werden als innen markiert. `solve_rhs(be)` nimmt die Spur eines beliebigen einfallenden
Feldes auf `exterior_mesh()` (z. B. `project_incident_curved`: Strahlen, Dipole außerhalb, Felder aus Python).

**Prüfung** (`test_curved_layered`, Teil 6; Goldkern Radius 1 mit Glasschale bis 1,2 in Wasser, ωa = 0,5; Referenzen
`tools/mie_nearfield.py` und `tools/mie_force.py` mit geschichteter Kugel, an der homogenen Goldkugel gegen
`test_curved_near_field` gegengeprüft):

| Elemente je Fläche | Nahfeld \|E\|² und C, 4 Punkte 1,25–2,0 (zirkular) | Strahlungsdruck, Kugel r = 1,5 | Parallelfläche gegen Kugel |
|---:|---:|---:|---:|
| 320 | 0,76 % | −0,108 % | 1,0·10⁻⁵ |
| 720 | 0,19 % | −0,023 % | 1,2·10⁻⁶ |

Die Fehler fallen um den Faktor 4,0 bzw. 4,8 (O(h⁴) wäre 5,1), wie beim homogenen Körper (v0.58). Dazu: `solve_rhs` mit der
Projektion der ebenen Welle gleich `solve_plane_wave` (1,6·10⁻¹⁵), zwei Körper ohne Schicht gleich `CurvedScatteringProblem`
(2·10⁻¹⁵), Punkt in der Schale als innen markiert, keine Querkraft. Python: `exterior_mesh`, `exterior_trace`,
`exterior_medium`, `solve_rhs`.

**Offen:** Felder in Kernen und Schichten (Cauchy-Integrale der Spuren auf dem Rand des jeweiligen Gebiets mit dessen Medium;
es fehlt auch eine Referenz, `tools/mie_nearfield.py` rechnet nur außen), Dipole in Schichten.

## Felder in Kernen und Schichten (v0.66)

`CurvedLayeredScatteringProblem::near_field` liefert das Gesamtfeld an beliebigen Punkten, auch in Kernen und Schichten.
Jeder Punkt wird dem Gebiet zugeordnet, in dem er liegt: der innersten umschließenden Fläche, bestimmt über die Windungszahl
am Sehnennetz (`locate`). Das Feld eines inneren Gebiets R ist die Cauchy-Darstellung aus den Spuren auf seinem Rand, mit
dem Medium von R und im chiralen Fall je Helizität mit k_±:

  F(x) = Σ_s ∫_s Φ_{k_R}(x − y) ν(y) u_s(y) dS_y,

mit ν = n und u = h an Flächen in R, ν = −n und u = J_G h an Flächen um R. Für den Außenraum ist das die bisherige Formel
mit dem einfallenden Feld (v0.65). `region_representation(r, h, x)` gibt die Darstellung eines Gebiets an beliebigen Punkten.
Außerhalb von R muss sie verschwinden (Nullfeld); das prüft Spuren und Vorzeichen unabhängig von einer Referenz.

**Referenz:** `tools/mie_nearfield.py` rechnet seit v0.66 auch innerhalb einer homogenen Kugel (`fields_inside`;
Bohren-Huffman c_n, d_n). Selbsttests: Eine Kugel aus dem Außenmedium hat innen die ebene Welle (2·10⁻¹⁵); an der
Goldkugel sind E_t, H_t und εE_n zwischen innen und außen stetig (bis 3·10⁻⁹ bei ±10⁻⁹ Abstand). Für geschichtete Kugeln
gibt es innen keine Referenz; dort prüfen die Stetigkeit an den Grenzflächen und das Nullfeld.

**Prüfung** (`test_curved_layered`, Teil 7; Wasser, ωa = 0,5, zirkular):

| Fall | 320 Elemente je Fläche | 720 Elemente je Fläche |
|---|---:|---:|
| Goldkugel innen gegen Mie, \|E\|² und C an 4 Punkten (r = 0,5 … 0,85) | 0,190 % | 0,040 % |
| Kern-Schale (Glas), Stetigkeit E_t / H_t, größte Abweichung | 1,0·10⁻² / 1,7·10⁻³ | 4,3·10⁻³ / 1,4·10⁻³ |
| Kern-Schale (chirales Glas, χ = 0,1), Stetigkeit E_t / H_t | | 4,3·10⁻³ / 1,5·10⁻³ |
| Nullfeld der inneren Gebiete, bezogen auf das Feld darin (Glas / chiral) | | 8,9·10⁻⁵ / 8,9·10⁻⁵ |

Innen konvergiert das Feld wie außen etwa mit O(h⁴) (Faktor 4,75). Die Stetigkeit wird an der Fläche aus den Abständen
δ = 0,02 und 2δ extrapoliert; ohne Extrapolation läge sie bei 2–4·10⁻². Die Abweichung hängt zwischen δ = 0,04 und 0,01
kaum von δ ab und fällt von 320 auf 720 Elemente an der Goldfläche um den Faktor 1,95 (O(h²): 2,25). Direkt an der Fläche
konvergiert das Feld also wie der lokale Fehler der linearen Dichten; erst in einigen Elementgrößen Abstand gilt O(h⁴).
Punkte näher als die Wölbung der Elemente (bei 320 Elementen etwa 0,02) werden als zu nah markiert; dort ist auch die
Zuordnung zum Gebiet unsicher.

Python: `near_field` (ebene Welle, Kernfeld oder Feld aus Python; das Python-Feld kommt nur im Außenraum dazu), dict mit
`region`; `region_representation`, `locate`.

**Offen:** dasselbe für ebene Elemente (`LayeredScatteringProblem`), Dipole in Schichten (Quelle in einem inneren Gebiet:
rechte Seite auf dessen Rand, Feld der Quelle im Gebiet dazu).

## Dipole in Schichten, im Kern und außen (v0.67)

**Formulierung.** Die Quelle liegt in einem achiralen Gebiet R₀ (Schicht, Kern oder Außenraum). Dort ist das Feld das
Dipolfeld im Medium von R₀ plus ein in R₀ quellfreies Feld. Die Gebietsprojektion ½(u − E_{R₀}(σu)) lässt das Dipolfeld
unverändert, denn es ist im Komplement von R₀ monogen (für das unbeschränkte Komplement mit Ausstrahlung bei k_{R₀}), und
annulliert den quellfreien Anteil. Die rechte Seite ist daher an jeder Fläche des Randes von R₀ die Spur des Dipolfeldes,
egal ob R₀ innen oder außen an der Fläche liegt; alle anderen Gebiete sind quellfrei. Für den Außenraum ist das die
bisherige Anregung. Im Quellgebiet wird die Dipolspur von der Spur auf seiner Seite abgezogen und das Dipolfeld addiert
(`near_field_source`), sonst wie v0.66.

**Projektion** (`project_point_source_curved`): je Element sub = clamp(⌈4h/Abstand⌉, 2, 24) Teildreiecke mit je 7 Punkten
auf der gekrümmten Fläche, wie `project_dipole` für ebene Elemente.

**Raten** (`dipole_rates`): gesamt aus dem Streufeld am Dipolort (Darstellung von R₀ aus Spur minus Dipolspur), relativ
zum freien Dipol in R₀; strahlend aus dem Fernfeld im Außenraum, P_rad = √ε_a/2 ∫|E_∞|² dΩ, bezogen auf
P₀ = ωk³(|p|²/ε + |m|²/μ)/(12π) in R₀ (für den Dipol im Außenraum dasselbe wie das numerische P₀ der ebenen Elemente);
nicht strahlend = gesamt − strahlend. Helizitätsanteile und g_lum wie `dipole_rates`.

**Prüfung** (Wasser, ωa = 0,5; Mie: `tools/mie_dipole.py`, Dipol bei r = 1,3 vor der Goldkugel, Abstand 0,3):

| Fall | 320 | 720 | 1 280 Elemente je Fläche |
|---|---:|---:|---:|
| außen, tangential, gesamt / strahlend gegen Mie | +21,1 % / +0,22 % | +3,94 % / +0,009 % | +1,12 % / +0,003 % |
| außen, radial, gesamt / strahlend | +0,99 % / −0,11 % | +0,38 % / −0,031 % | +0,17 % / −0,010 % |
| neutrale Schale (Wasser bis 1,4, Dipol darin), tangential | +22,0 % / −2,4 % | +4,32 % / −0,70 % | +1,24 % / −0,21 % |
| neutrale Schale, radial | +1,21 % / +0,51 % | +0,45 % / +0,10 % | +0,19 % / +0,025 % |
| verlustfrei (Kern ε = 4, Glas bis 1,2), Dipol in der Schale r = 1,1: nicht strahlend / gesamt | −3,4·10⁻² | −6,9·10⁻³ | −1,7·10⁻³ |
| dasselbe, Dipol im Kern r = 0,5 | 2,4·10⁻⁴ | 5,0·10⁻⁵ | 1,6·10⁻⁵ |
| Reziprozität p₂·E₁(x₂) = p₁·E₂(x₁), Schale–außen / Schale–Kern | 2,7·10⁻² / 4,3·10⁻³ | 1,8·10⁻² / 2,1·10⁻³ | 7,0·10⁻³ / 1,5·10⁻⁴ |

Der Abstand 0,3 ist bei 320 Elementen etwa eine Elementgröße; erst ab h ≈ d/2 wird die Konvergenz asymptotisch, zuletzt
etwa O(h⁴) (Faktor 3,5 von 720 auf 1 280; O(h⁴): 3,2). Der Dipol in der neutralen Schale verhält sich wie der außen; der
Rest stammt von der zusätzlichen Fläche 0,1 neben dem Dipol. Am langsamsten konvergiert die Reziprozität für einen Dipol
0,08 unter der äußeren Fläche. Für Emitter dicht an einer Fläche gilt wie bei ebenen Elementen: Das Netz braucht dort
Elemente deutlich kleiner als der Abstand.

Test `test_curved_layered`, Teil 8 (720 Elemente je Fläche). Python: `solve_dipole`, `dipole_rhs`, `dipole_rates`,
`dipole_near_field`, `project_point_source_curved`.

**Offen:** Dipole in chiralen Gebieten (Dipolfeld je Helizität), konform zum Emitter verdichtete gekrümmte Netze.

## Dipole in chiralen Gebieten (v0.69)

**Feld des Dipols im Pasteur-Medium** (`chiral_dipole_field`, D = εE + iχH, B = μH − iχE). Zwei ebene Helizitätswellen
mit k_± des achiralen Dipolfeldes zu überlagern reicht nicht. Die Kopplung über χ ändert schon das Nahfeld: Ein
elektrischer Dipol erzeugt dort auch H ~ 1/r³. Mit η = √(μ/ε) und n = √(εμ) erfüllt Q_s = E + isηH (s = ±1, Bezeichnung
wie `circular_polarization`)

  ∇×Q_s = λ_s Q_s + isηJ − M,   λ_s = s k_s,   k_s = ω(n + sχ),

und mit J = −iωp δ, M = −iωm δ (wie `dipole_field`) und a_s = sηωp + iωm folgt

  Q_s = (λ_s² + ∇∇·)(a_s g_s)/λ_s + ∇g_s × a_s,   E = (Q_+ + Q_−)/2,   H = (Q_+ − Q_−)/(2iη).

Für χ = 0 ist das `dipole_field`. Im statischen Grenzfall gilt E ≈ E_stat/(ε − χ²/μ) und H ≈ (iχ/μ)E, wie die direkte
Lösung von ∇·D = ρ, ∇·B = 0 verlangt. Die abgestrahlte Leistung ist (ω/2)·`free_dipole_im` mit

  Im[p*·E₀ + m*·H₀] = ω/(12π) [ηS₂|p|² + S₂|m|²/η + 2S₁ Im(m*·p)],   S₂ = k₊² + k₋²,   S₁ = k₊² − k₋²;

die beiden Summanden sind die Leistungen je Helizität. Ein linearer Dipol strahlt im chiralen Medium ungleich in die
Helizitäten: g_lum = 2(k₊² − k₋²)/(k₊² + k₋²).

**Prüfung des Feldes** (`test_dipole`): χ = 0 gegen `dipole_field` 4,7·10⁻¹⁶; Residuum der chiralen Maxwell-Gleichungen
(Differenzen vierter Ordnung, elektrisch und magnetisch) 6·10⁻¹⁰; Poynting-Fluss durch Kugeln vom Radius 0,5 und 3 gegen
(ω/2)·`free_dipole_im` 4·10⁻¹⁵; g_lum des linearen Dipols wie die Formel.

**Im Löser:** `DipoleField` nimmt chirale Medien an (achiral unverändert `dipole_field`), `dipole_rhs` damit auch chirale
Gebiete. Die Raten sind auf den freien Dipol im chiralen Quellmedium bezogen (`free_dipole_im`); g_lum frei kommt dort aus
den Leistungen je Helizität. Raten im chiralen Außenraum seit v0.70.

**Prüfung im Löser** (`test_curved_layered`, Teil 9; Kern ε = 4, Glasschale bis 1,2 mit χ = ±0,1 in Wasser, Dipol bei
r = 1,1 in der Schale, 2 × 720 Elemente):

| Prüfung | Ergebnis |
|---|---:|
| Energiebilanz (verlustfrei): nicht strahlend / gesamt, radial und tangential | −6,9·10⁻³ (radial), wie achiral |
| Raten gerade in χ, g_lum ungerade (inversionssymmetrische Kugel, lineares p) | 2,7·10⁻⁸ / 1,0·10⁻⁷ (ACA-Toleranz 10⁻⁶) |
| χ = 10⁻⁷ gegen achiral | 2,3·10⁻⁸ |
| Helizitätsdipol m = iηp: g_lum frei aus `free_dipole_im` (χ = 10⁻⁷) gegen Fernfeldmuster (χ = 0) | −2,000000 / −2,000000 |
| Reziprozität p₂·E₁(x₂) = p₁·E₂(x₁), Schale–außen / Schale–Schale | 1,8·10⁻² / 2,0·10⁻³ |

Die Energiebilanz und die Reziprozität verhalten sich wie im achiralen Fall bei gleichem Netz (v0.67). Bei 320 Elementen
betrug die Absorption radial −3,4·10⁻² wie achiral; der Rest ist Diskretisierung und konvergiert wie dort.

Python: `chiral_dipole_field`, `free_dipole_im`; `DipoleField` und `solve_dipole` auch in chiralen Gebieten.

**Offen:** Kräfte auf Emitter im chiralen Medium (Raten im chiralen Außenraum seit v0.70).

## Dipolraten im chiralen Außenraum (v0.70)

Im chiralen Außenraum strahlt das Feld in zwei Helizitätskanälen mit verschiedenen Wellenzahlen. Zur Helizität s (wie
`circular_polarization`) gehört der Projektor P_σ mit σ = −s und k_s = ω(n + sχ) = `Medium::k(ω, σ)`; geprüft an
`plane_wave_incidence` und `helicity_projector_sign`. Je Kanal ist das Fernfeld P_σ·`far_field_curved`(P_σ h_s, k_s).
Liegt der Dipol im Außenraum, kommt sein freies Feld im selben Kanal dazu (aus `chiral_dipole_field`):

  E_∞^(s) = k_s [s (x̂×a_s)×x̂ + i x̂×a_s] e^{−ik_s x̂·r₀}/(8π),   a_s = sηωp + iωm.

Für χ = 0 ist die Summe der Kanäle das bisherige Fernfeld des Dipols (k²/ε = kηω). Entgegengesetzte Helizitäten sind in
gleicher Richtung orthogonal; die Leistung ist daher die Summe der Kanäle, je Kanal √(ε/μ)/2 ∫|E_∞|² dΩ. rad_plus,
rad_minus und g_lum sind die Kanalleistungen selbst. Achiraler Außenraum: unverändert.

**Prüfung** (`test_curved_layered`, Teil 10; chirales Wasser χ = 0,05, ωa = 0,5, 320 Elemente):

| Prüfung | Ergebnis |
|---|---:|
| unsichtbare Kugel (aus dem Außenmedium), Dipol außen bei 1,3: gesamt − 1, strahlend − 1, g_lum − g_lum frei | < 10⁻⁸, < 10⁻⁸, 4·10⁻⁶ |
| dasselbe, Dipol innen: strahlend − 1 | 1,1·10⁻⁴ |
| verlustfreie Glaskugel, Dipol bei 1,3: nicht strahlend / gesamt | 3·10⁻⁸ (radial), 8·10⁻⁶ (tangential) |
| Raten gerade, g_lum ungerade in χ; χ = 10⁻⁷ gegen achiral | 3·10⁻⁹; 4·10⁻¹⁰ |
| Reziprozität im chiralen Wasser | noch nicht gemessen (Testlauf ausstehend) |

Bei der unsichtbaren Kugel trifft das berechnete Fernfeld des freien Dipols das analytische g_lum (2(P₊ − P₋)/(P₊ + P₋)
aus `free_dipole_im`, +0,150164). Das bestätigt die Fernfeldformel und die Zuordnung der Kanäle unabhängig voneinander.

**Offen:** Kräfte auf Emitter im chiralen Medium; Dipolraten der ebenen Elemente im chiralen Außenraum.

## Kräfte bei beliebiger Anregung (v0.71)

**Feldauswerter** (`field_evaluator`, `plane_wave_evaluator`, `dipole_field_evaluator`): das Gesamtfeld an beliebigen Punkten
(`near_field_source`) als `NearFieldEval`. Damit arbeiten `force_on_sphere`, `force_on_offset` (Körper:
`exterior_mesh().flat`) und `fields_with_gradients` auch bei Dipolanregung und für Emitter in Schichten; im chiralen
Außenraum mit dem Minkowski-Tensor (v0.36). Die Auswerter halten Kopien von h und b; das Problem muss leben (Python:
`keep_alive`).

**Kraft auf den Emitter** (`emitter_force`, achirales Quellgebiet): wie bei ebenen Elementen
F_em = ½Re[Σ p_j ∇E_s,j* + Σ m_j ∇H_s,j*] − (ωk³/12π) Re(p × m*), mit dem Streufeld allein (Dipolspur im Quellgebiet
abgezogen) und zentralen Differenzen. Chirale Quellgebiete seit v0.72.

**Abgestrahlter Impuls** (`radiated_momentum`): je Helizitätskanal (k_s/ω)·√(ε/μ)/2 ∫|E_∞|² x̂ dΩ (achiral ein Kanal),
mit dem freien Dipol im Außenraum wie in v0.70. Impulserhaltung: F_Körper + F_em + Π = 0; für einen Emitter im Körper ist die
Kraft auf alles innerhalb einer umschließenden Kugel gleich −Π.

**Prüfung:** `test_curved_layered`, Teil 11 (Auswerter gegen den Weg über `exterior_trace`, Impulsbilanz Dipol außen und
in der Schale, freier linearer Dipol im chiralen Medium ohne Rückstoß, Ablehnung im chiralen Quellgebiet) und
`test_python` sind geschrieben, aber noch nicht gelaufen. Die Grenzen der Impulsbilanz (10⁻²) sind vor dem ersten Lauf
geschätzt; ebene Elemente erreichen 2–5·10⁻⁴.

Dipolkraft im chiralen Medium seit v0.72 (nächster Abschnitt).

## Dipolkraft im chiralen Medium (v0.72)

**Herleitung.** Die zeitgemittelte Kraft auf die freien Quellen eines homogenen Mediums ist ½Re∫(ρE* + J×B*) dV, für
magnetische Quellen dual ½Re∫(ρ_m H* − M×D*) dV. Für den Dipol (J = −iωpδ, ρ = −∇·(pδ), M = −iωmδ, ρ_m = −∇·(mδ)) folgt mit
∇×E_s = iωB_s und ∇×H_s = −iωD_s, die für jedes Medium gelten:

  ½Re[(p·∇)E_s* + p×(∇×E_s*)] = ½Re ∇(p·E_s*),   ebenso ½Re ∇(m·H_s*).

**Der Wechselwirkungsteil ist also derselbe wie im achiralen Medium**, nur mit den tatsächlichen E_s, H_s. Dazu kommt der
Rückstoß der eigenen Abstrahlung, −Π_frei (`free_dipole_recoil`). Je Helizität ist |E_∞|² über die Kugel bis auf ein gerades
Muster 2s Im(x̂·(a_s*×a_s)); integriert

  Π_frei = Σ_s s k_s³ √(ε/μ) Im(a_s*×a_s)/(48πω),   a_s = sηωp + iωm.

Achiral ist das (ωk³/12π) Re(p×m*), der bisherige Term. Im chiralen Medium erfährt auch ein rein elektrischer, zirkular
schwingender Dipol einen Rückstoß, weil Σ_s s k_s³ ≠ 0: Er strahlt die beiden Helizitäten ungleich ab.

**Prüfung** (`test_dipole`, ohne BEM; ε = 2,25, μ = 1,3, χ = 0,25 und 0):

| Prüfung | Abweichung |
|---|---:|
| Fluss des Minkowski-Tensors um den freien Dipol gegen −Π_frei (zirkular, allgemein, mit m; Radius 0,5 und 3) | ≤ 6·10⁻¹⁴ |
| Fluss um Dipol 1 im Feld eines zweiten Dipols gegen ½Re[p₁·∇E₂* + m₁·∇H₂*] − Π_frei,1 | 4·10⁻¹² (Differenzen) |
| χ = 0: Π_frei gegen (ωk³/12π) Re(p×m*) | Rundung |

`emitter_force` nimmt damit chirale Quellgebiete an; der achirale Pfad ist unverändert. Testteil (11d) in
`test_curved_layered` und die Python-Prüfung (unsichtbare Kugel im chiralen Wasser mit zirkularem Dipol: numerisches Π
gleich `free_dipole_recoil`, F_em + Π = 0; Glaskugel: Impulsbilanz mit dem Minkowski-Tensor) sind geschrieben, aber noch
nicht gelaufen.

## Dünne Schichten erster Ordnung auf gekrümmten Elementen (v0.73)

**Modell** wie die Sprungform der ebenen Elemente (`thin_layer_problem.hpp`, `Jump1`). Eine Schicht der Dicke d auf der
Referenzfläche ändert die Sprünge der Felder:

  [E_t] = a_E ∇_Γ D_n − iω b_H n×H_t,   [H_t] = a_H ∇_Γ B_n + iω b_E n×E_t,   [D_n] = −b_E div_Γ E_t,   [B_n] = −b_H div_Γ H_t,

mit a_E = Σ d(1/ε_c − 1/ε_X), b_E = Σ d(ε_c − ε_X) (ebenso für μ) und dem verdrängten Medium X: innen der Anteil f
(`inner_fraction`), außen 1 − f. Die Innenspur ist J h minus Sprung. Galerkin: J_eff = J_G + L_G. Damit wirkt die Schicht
überall, wo J_G vorkommt (Lösung, Felder im Kern, Dipole, Kräfte); der Vorkonditionierer bleibt 2(1 + J_G)^{-1}.

**Flächenableitungen.** Lineare Dichten haben im Element einen echten Flächengradienten. ∇_Γ und div_Γ einer Basisfunktion
mit konstantem Koeffizienten folgen exakt aus der quadratischen Geometrie: Metrik g^{ij}, Ableitungen der Normalen,
div_Γ(Pa ψ) = a·∇_Γψ − (n·a) ψ div_Γ n. Nur diese gebrochene Ableitung zu nehmen reicht aber nicht. Konsistent ist erst die
partielle Integration im Element mit dem Kantenmittel der Nachbarspuren:

  ∫_τ ψ_a ∇_Γ f = gebrochen + ½∮_∂τ ψ_a (f_Nachbar − f_eigen) ν,   ebenso div_Γ mit v·ν.

Das koppelt jedes Element an seine drei Kantennachbarn (`CurvedCoupling`, im Transmissionsoperator zu J_G addiert).

**Prüfung** (Goldkern Radius 1, Glasschicht in Vakuum, ωa = 0,5; Wirkung σ(d) − σ(0) gegen Aden-Kerker; Prüfprogramme):

| | ohne Kantenterme | mit Kantentermen |
|---|---:|---:|
| Steigung der Wirkung bei d = 0,002, 320 / 720 / 1 280 Elemente (Mie 8,873) | 8,440 / 8,687 / 8,767 | 8,919 / 8,907 / 8,905 |
| Wirkung bei d = 0,01, f = 1 (Schicht verdrängt Gold), 1 280 Elemente | +95 % | −0,36 % |

Ohne Kantenterme konvergiert die Wirkung nur mit O(h²). Wenn die Schicht Metall verdrängt, versagt sie ganz: Dort muss der
Schichtterm (Kontrast ≈ 13) den großen Effekt der um d verschobenen Goldfläche fast vollständig aufheben. Mit
Kantentermen ist die Diskretisierung vernachlässigbar; der Rest bei d = 0,002 (+0,36 %) ist der Modellfehler.

Modellfehler erster Ordnung (1 280 Elemente):

| Fall | d = 0,05 | d = 0,02 | d = 0,01 |
|---|---:|---:|---:|
| Gold, f = 0 | +10,5 % | +3,8 % | +1,8 % |
| Gold, f = 0,5 | +7,4 % | +2,6 % | +1,3 % |
| Gold, f = 1 | −1,4 % | −1,0 % | −0,36 % |
| ebene Elemente `Jump1`, Gold, f = 0 / f = 1 (5 120 Dreiecke) | +10,4 / −1,1 % | +3,8 / −0,36 % | +1,9 / −0,19 % |
| Kern ε = 4, ω = 1, f = 0 / 0,5 / 1 (d = 0,04, 0,02, 0,01) | +1,2 / +0,64 / +0,22 % | +0,59 / +0,33 / +0,11 % | +0,32 / +0,19 / +0,08 % |

Der Fehler fällt bei jedem f linear mit d und stimmt mit der unabhängigen ebenen Umsetzung überein. Am kleinsten ist er
hier, wenn die Referenzfläche außen liegt (f = 1). Zum Vergleich der exakte Schichtlöser (v0.62/v0.63): Goldkern mit
Glasschale gegen Aden-Kerker 2·10⁻⁶ bis 2,5·10⁻⁵, aber mit zwei Flächen und teurer Nahquadratur über die Schicht. Die
Näherung kostet so viel wie der Körper ohne Schicht.

API: `CurvedLayeredGeometry::add_thin_coating(surface, coatings, inner_fraction)`, `add_thin_coated_body`,
`curved_thin_layer_blocks`. Chirale Medien seit v0.75. Testteil `test_curved_layered` (12) und Python-Prüfung geschrieben, noch
nicht gelaufen.

**Offen:** Zweitor auf gekrümmten Elementen (chirale dünne Schichten seit v0.75; Zweitor seit v0.76).

## Chirale dünne Schichten (v0.75)

Die Sprungbedingungen erster Ordnung gelten für Pasteur-Medien genauso: Stetig über die Schicht sind E_t, H_t, D_n und B_n,
und der Sprung ist d mal die Differenz ihrer Normalableitungen in der Schicht und im verdrängten Medium. Mit den chiralen
Materialbeziehungen E_n = (μD_n − iχB_n)/Δ, H_n = (εB_n + iχD_n)/Δ (Δ = εμ − χ²), B_t = μH_t − iχE_t, D_t = εE_t + iχH_t:

  [E_t] = ∇_Γ(A_ED D_n + A_EB B_n) − iω n×(Bt_H H_t + Bt_E E_t),
  [H_t] = ∇_Γ(A_HD D_n + A_HB B_n) + iω n×(Dt_E E_t + Dt_H H_t),
  [D_n] = −div_Γ(Dt_E E_t + Dt_H H_t),   [B_n] = −div_Γ(Bt_H H_t + Bt_E E_t),

mit den d-gewichteten Differenzen der Koeffizienten (z. B. A_ED = Σ d(μ_c/Δ_c − μ_X/Δ_X), Bt_E = −iΣ d(χ_c − χ_X)). Die
Innenseite folgt aus den Beziehungen des Kernmediums. Für χ = 0 ist das v0.73; die achirale Steigung (8,91894 bei
d = 0,002, 320 Elemente) ist nach dem Umbau bitgleich. Kern, Schichten und Außenraum dürfen chiral sein; die Kantenterme
bleiben wie in v0.73.

**Prüfung** (Prüfprogramme; Goldkern mit chiraler Glasschicht ε = 2,25, χ = 0,1 in Vakuum, ωa = 0,5, 720 Elemente;
CD = σ₊ − σ₋ gegen `tools/mie_chiral_layered.py`):

| f | d = 0,02 | d = 0,01 | d = 0,005 | d = 0,002 |
|---:|---:|---:|---:|---:|
| 0 | −9,4 % | −4,8 % | −2,4 % | −0,88 % |
| 1 | +2,8 % | +1,4 % | +0,73 % | +0,35 % |

Der Fehler fällt linear mit d; bei d = 0,002 ist CD/d = 0,1001 (f = 0) bzw. 0,1014 (f = 1) gegen 0,1010 nach Mie. In
chiralem Wasser (χ = 0,05) als Außenraum hat eine achirale Glasschicht von 0,01 eine Wirkung mit +1,8 % Fehler, wie in
Vakuum; eine Schicht aus dem Außenmedium selbst wirkt nicht (2·10⁻¹⁵). Testteil `test_curved_layered` (13) und
Python-Prüfung geschrieben, noch nicht gelaufen.

## Zweitor auf gekrümmten Elementen (v0.76)

Die exakte Formulierung geschichteter Körper (v0.62) braucht bei dünnen Schichten die teure Nahquadratur zwischen dicht
übereinanderliegenden Flächen (v0.63: d = 0,01 noch 80–160 s Aufbau); die Näherung erster Ordnung (v0.73) gilt nur für
d ≪ h. Das Zweitor der ebenen Elemente (v0.19, `docs/results_coated.md`) löst beides: E₂ wirkt nur auf der Außenfläche, E₁
nur auf der Kernfläche, jede Schicht ist eine lokale Beziehung zwischen den Spuren an ihren Rändern. `CurvedTwoPortProblem`
überträgt es auf quadratische Elemente mit unstetig linearen Dichten.

**Formulierung.** Flächen Γ₀ (Kern) … Γ_L (außen) gleicher Topologie; gleiche Parameter (u, v) entsprechen sich. Unbekannt
sind die Außenspur X_L, für 0 ≤ l < L die Spur X_l im Medium oberhalb von Γ_l (X₀ auf der Schichtseite der Kernfläche).

  Zeile I (Basis von Γ_L):  ½(1 + E₂)X_L + ½T_{0→L}(1 − E₁)J_G X₀ = b,
  Zeile l (Basis von Γ_{l−1}):  u_oben − u_unten = tanh(dB_G/2)(u_oben + u_unten),  u_oben = T_{l→l−1} J_G X_l,  u_unten = X_{l−1}.

T_{a→b} = S_b^{−T}S_a^T bildet die Koeffizienten einer Funktion von der ψ-Basis einer Fläche in die der anderen ab (gleiche
Funktionswerte über gleichen Parametern, Galerkin-Projektion). Die Schichtbeziehung ist u_oben = e^{dB}u_unten mit dem Erzeuger
∂_νF = BF, B = n(iK − D^{(ν)}), in der beschränkten Form mit tanh; tanh(dB/2) = g(B²)B,
g(s) = Σ_m (4/d)/(s + σ_m), σ_m = ((2m+1)π/d)², einige Pole mit dünnbesetzten Resolventen (B_G² + σ_m)⁻¹ (GMRES, Jacobi je
Element), der Rest linear in s.

- **B_G** ist die Galerkin-Projektion von B auf der unteren Fläche jeder Schicht, ausgewertet auf der Parallelfläche in der
  Schichtmitte: D^{(ν)} = Σ t^j(ν)∂_j mit der dualen Basis zu X_i + νn_i, also (1 + νS)⁻¹D, exakt aus der quadratischen
  Geometrie. Kantenterme der zentralen Flussform wie bei den dünnen Schichten (v0.73): ∫ψ_a nD z = gebrochen + ½Σ∮ψ_a n W ν_K
  (z_Nachbar − z_eigen) ds, W = (1 + νS)⁻¹. Die 24 × 24-Blöcke sind Linksmultiplikationen mit Multivektoren und werden als
  3 × 3 Multivektoren gespeichert (eigener Block und je Kante einer zum Nachbarn).
- **s = B_G²** statt eines eigenen Laplace-Operators (ebene Elemente: s = −K² − Δ_Γ): Auf gekrümmten Flächen gilt
  B² = −K² − Δ nicht exakt, und tanh(dB_G/2) bleibt eine Funktion eines einzigen Operators. Für d → 0 ist tanh(dB_G/2) →
  (d/2)B_G, die Näherung erster Ordnung in Trapezform.
- **Kernspur über J_G vor E₁** (wie bei T₁), nicht über die Inverse der Projektion. Der erste Entwurf nahm die Kernspur v als
  Unbekannte und u_unten = J_G v; an Gold (hoher Kontrast, die Normale dreht sich im Element) wich die neutrale Schicht
  d = 0,001 dann um 8·10⁻⁴ vom homogenen Körper ab, mit X₀ auf der Schichtseite um 2,6·10⁻⁵.
- **Unterteilung** dicker Schichten wie bei den ebenen Elementen (`TwoPortOptions.split`, Voreinstellung 0,1/κ_max),
  Zwischenflächen durch lineare Interpolation aller Knoten.
- **Vorkonditionierung:** lokaler Teil je Element (E = 0, g = 0) exakt invertiert, durch Einsetzen entlang der Schichtkette und
  eine 24 × 24-Inverse für Zeile I.

**Erzeuger gegen die Normalableitung einer ebenen Welle** (k = 1,5, Einheitskugel): stark (Koeffizienten) 12,5 % / 6,4 % bei
320 / 1 280 Elementen, Ordnung 1 – die Ableitung stückweise linearer Funktionen verliert eine Ordnung; in der Galerkin-Form
⟨G, B_G F⟩ mit einer zweiten ebenen Welle 5,6·10⁻⁵ / 3,8·10⁻⁶, Ordnung 3,9.

**Genauigkeit** (Goldkern ε = −11 + 1,2i, Radius 1, ωa = 0,5, 320 Elemente je Fläche, konzentrische Kugeln, Toleranz 10⁻¹⁰,
Apple M, `test_curved_twoport` und Prüfprogramme; exakte Werte wie `test_twoport`):

| Fall | Ergebnis | Iterationen |
|---|---|---:|
| neutrale Schicht d = 0,001 gegen homogen | 2,6·10⁻⁵ | 46 (homogen 46) |
| Glas d = 0,05 | +0,095 % (720 Elemente: +0,036 %) | 61 |
| Glas d = 0,2, zwei Teilschichten | +0,060 % | 134 (Toleranz 10⁻⁶: 82) |
| Glas d = 0,3, ungeteilt / drei Teilschichten | +0,91 % / −0,009 % | 101 / 197 |
| Glas d = 0,01 gegen Näherung erster Ordnung (v0.73) | 2,1·10⁻⁴ | – |
| Oxid 0,03 + Glas 0,03 | +0,17 % | 62 |
| chirale Schale χ = 0,1, d = 0,05: CD | −0,46 %, Spiegelsymmetrie 3,6·10⁻⁸ | – |
| chirale Schicht auf Abstandshalter: CD | −0,31 % | – |
| Glas 0,1 als eine bzw. zwei Schichten | 2,1·10⁻⁴ | – |
| zwei Körper im Abstand 80 (180 Elemente) | additiv auf 1,3·10⁻³ | – |

Die ebenen Zweitor-Elemente liegen bei 1–2 % (n = 6). Bei d = 0,05 fällt der Fehler mit dem Netz (+0,095 → +0,036 %), feinere
Unterteilung ändert ihn kaum (+0,095 %), vier statt einem Pol gar nicht: Er ist Diskretisierung. Bei d = 0,2 ist er
Modellfehler der Mittelpunktsregel je Teilschicht (O(d³)): ungeteilt +0,29 %, zwei Teilschichten +0,060 %, vier +0,031 %. Die
Entwicklung D − νD_S erster Ordnung statt (1 + νS)⁻¹D ergab bei zwei Teilschichten +0,16 % (720 Elemente +0,19 %, keine
Konvergenz) – die exakte Parallelfläche kostet nichts.

**Iterationen.** Jede Teilschicht kostet Iterationen (d = 0,2 mit 1 / 2 / 4 Teilschichten: 95 / 134 / 165 bei 10⁻¹⁰). Ohne Pole
(g nur linear in s, keine inneren Lösungen) sind es 119 statt 134: Die inneren GMRES-Läufe sind nicht die Ursache. Ein lokaler
Block von tanh(dB/2) je Element im Vorkonditionierer (aus dem Diagonalblock von B_G) half nicht (143 statt 134). Bei der
üblichen Toleranz 10⁻⁶ sind es 82. Offen: ein Vorkonditionierer, der die Kopplung über die Schichten kennt.

**Kosten.** Zwei H-Matrizen wie beim homogenen Körper mit zwei getrennten Flächen, keine Nahquadratur zwischen den Flächen; B_G
und die Resolventen sind dünnbesetzt (Spektralradius von B_G etwa 28 bei 320 Elementen, ein Pol bis d = 0,2). Laufzeiten und
der Zeitvergleich mit der exakten Formulierung (v0.62/v0.63) bei d = 0,01–0,05 sind offen: Sie brauchen einen Rechner ohne
fremde Last (der Linux-Rechner ist ein Mehrbenutzer-Rechner).

Python: `CurvedTwoPortProblem`, `CurvedTwoPortBody` (`docs/python.md`). Die Außenspur (`exterior_trace`) arbeitet mit
`exterior_near_field_curved` und den Kraftfunktionen; Felder in Kern und Schicht seit v0.77, Dipole außen und im Kern seit
v0.78; Dipole in der Schicht lehnt das Zweitor ab (Abschnitt v0.78).

## Felder in Kern und Schichten des Zweitors (v0.77)

Das Zweitor kennt die Spuren auf allen Grenzflächen; damit ist das Feld jedes inneren Gebiets seine Cauchy-Darstellung im
Medium des Gebiets, wie bei der exakten Formulierung (v0.66): im Kern −n mit der Kernspur J_G X₀ auf Γ₀, in einer Schicht +n mit
der Spur X auf ihrer unteren und −n mit J_G X auf ihrer oberen Grenzfläche (J_G vom Medium darüber in die Schicht); chirale
Gebiete je Helizität mit k_±. Teilschichten der Unterteilung gehören zu ihrer Eingabeschicht, die Darstellung nimmt die
Grenzflächen der Eingabeschicht. Gebiete: 0 außen, je Körper der Kern (`region_base(b)`) und die Eingabeschichten von innen nach
außen. `too_close` gilt nur an Grenzflächen; zunächst markierte es auch die Zwischenflächen der Unterteilung (Glasschale 0,2:
Punkte bei r = 1,1 lagen genau auf der Zwischenfläche).

Anders als in der exakten Formulierung erzwingt das Zweitor die Calderón-Bedingung einer Schicht nicht als eigene Gleichung,
sondern über die Zweitor-Beziehung; das Nullfeld der Darstellung außerhalb ihres Gebiets misst daher auch den Modellfehler.

**Referenz:** `tools/mie_nearfield.py` rechnet jetzt auch innerhalb geschichteter Kugeln (`fields_layered_inside`): je Schicht
und Mode die Radialfunktion γ F_l(k_l r)/(kr) mit F_l = C_l ψ + D_l χ aus derselben Rekursion wie `mie_coated.coeffs_layered`,
γ aus dem Anschluss an das Außenfeld. Eine Schicht ergibt `fields_inside` (3·10⁻¹⁶); E_t und H_t sind an beiden Grenzflächen
eines Goldkerns mit Glasschale stetig (≤ 3·10⁻⁹).

**Prüfung** (`test_curved_twoport` (9); ωa = 0,5, zirkular polarisiert, Wasser außen; |E|² und Chiralität gegen Mie):

| Fall | 320 Elemente je Fläche | 720 Elemente je Fläche | exakte Formulierung (720) |
|---|---:|---:|---:|
| Goldkern, Schicht aus Wasser d = 0,05: Kern | 0,26 % | 0,057 % | (v0.66 homogen: < 1 % / < 0,3 %) |
| Goldkern, Glasschale 1–1,2: Kern | 0,19 % | 0,12 % | 0,03 % |
| Schale (r = 1,1, 0,1 von beiden Flächen) | 3,8 % | 0,97 % | 0,23 % |
| außen (r = 1,6) | 0,09 % | 0,11 % | 0,01 % |
| Nullfeld Kern / Schale | 2,7·10⁻³ / 2,2·10⁻⁴ | 5,9·10⁻⁴ / 1,5·10⁻⁴ | – |

In der Schale konvergiert das Feld mit dem Netz (Faktor 3,9 von 320 auf 720 Elemente); bei 720 Elementen liegt das Zweitor um
etwa 0,1 % neben der exakten Formulierung, wie sein Fehler in σ_ext (d = 0,2: +0,06 %). In dünnen Schichten (d ≪ h) ist
fast jeder Punkt `too_close`: Die Darstellung braucht Abstand der Größenordnung h von beiden Flächen.

## Dipole im Zweitor (v0.78)

Wie in der exakten Formulierung (v0.67) ist das Feld im Quellgebiet das freie Dipolfeld im Medium des Gebiets plus ein
quellfreies Feld. Liegt der Dipol außen, ist die rechte Seite seine Spur auf den Außenflächen (Zeile I, wie bei der ebenen
Welle); liegt er im Kern, lässt ½(1 − E₁) den Dipolanteil unverändert, und Zeile I erhält T_{0→L} f mit der Dipolspur f auf Γ₀.
In beiden Fällen gehen die Dipolspuren nur über die Integraloperatoren E₁, E₂ ein. Die Raten berechnet die aus
`CurvedLayeredScatteringProblem::dipole_rates` herausgelöste Funktion `curved_dipole_rates` (gesamt aus dem Streufeld am
Dipolort, strahlend aus dem Fernfeld, je Helizität und g_lum); die exakte Formulierung rechnet damit bitgleich wie vorher
(Dipol außen und in der Schale, achiraler und chiraler Außenraum).

**Dipol in einer Schicht – abgelehnt.** Der naheliegende Weg ist die Zweitor-Zeile für den quellfreien Anteil: rechte Seite
(f_oben − f_unten) − tanh(dB_G/2)(f_oben + f_unten). Gemessen (Goldkern mit Wasserschale 1–1,4, Dipol bei 1,3, also 0,1 unter der
Außenfläche; die Schale aus Außenmedium erlaubt den Vergleich mit Mie der Goldkugel; 2 × 720 Elemente):

| | Zweitor | exakte Formulierung (v0.67) |
|---|---:|---:|
| radial gesamt / strahlend | −5,2 % / +3,0 % | +0,45 % / +0,10 % |
| tangential gesamt / strahlend | +55 % / −15 % | +4,3 % / −0,70 % |

Liegt der Dipol auf oder nahe einer Zwischenfläche der Unterteilung (80 Elemente), sind die Raten unbrauchbar (gesamt −1 292).
Ursache: Die Spuren an beiden Schichtflächen – die Dipolspuren wie die gesuchten Gesamtspuren – sind am Dipol auf der Skala
seines Abstands spitz, und die Zweitor-Zeile wendet den Differentialoperator B_G (in Koeffizienten O(h)) darauf an. Die exakte
Formulierung braucht dort nur Integraloperatoren, die glätten. `dipole_rhs`, `dipole_rates` und `dipole_near_field` werfen für
Dipole in einer Schicht `std::invalid_argument` mit Verweis auf `CurvedLayeredScatteringProblem`.

Aus demselben Grund muss ein Dipol außen bzw. im Kern etwa eine Elementgröße von der Außen- bzw. Kernfläche entfernt sein,
deren Gesamtspur ebenfalls durch B_G geht; `dipole_rates` setzt `too_close` im Zweitor deshalb schon unter der mittleren
Elementgröße (sonst unter 2 % davon).

**Prüfung** (`test_curved_twoport` (10), Wasser außen, ωa = 0,5, 2 × 720 Elemente):

| Fall | Zweitor | exakte Formulierung |
|---|---:|---:|
| Dipol außen bei 1,3 vor Gold mit Wasserschicht bis 1,05, radial gesamt / strahlend | +0,69 % / −0,035 % | +0,38 % / −0,031 % |
| dasselbe tangential | +3,4 % / +0,005 % | +3,9 % / +0,009 % |
| Dipol bei 1,15 (0,1 vor der Außenfläche), radial / tangential gesamt | +79 % / −78 % | +10 % / +47 % |
| verlustfreier Kern (ε = 4) mit Glasschale, Dipol im Kern: nicht strahlend / gesamt | ≤ 8·10⁻⁵ | 5·10⁻⁵ |
| Reziprozität Kern – außen | 5,7·10⁻⁵ | (Schale – Kern 2,1·10⁻³) |

Bei 320 Elementen liegt der Dipol außen radial bei +2,4 %, tangential bei +8,0 % (exakte Formulierung tangential +21 %).
Mie-Werte bei r₀ = 1,15 mit `tools/mie_dipole.py: rates_mp` (die Reihe in doppelter Genauigkeit läuft dort über; braucht mpmath).

## Kräfte im Zweitor (v0.79)

Wie bei der exakten Formulierung (v0.71/v0.72) liefern Feldauswerter das Gesamtfeld überall (`plane_wave_evaluator`,
`dipole_field_evaluator`, `field_evaluator` für ein Feld des Kerns im Außenraum); damit arbeiten `force_on_sphere`,
`force_on_offset` und `fields_with_gradients`. `emitter_force` (Kraft auf einen Dipol außen oder im Kern aus dem Streufeld,
zentrale Differenzen, minus Rückstoß des freien Dipols, auch chiral) und `radiated_momentum` (je Helizitätskanal) nutzen die
aus `CurvedLayeredScatteringProblem` herausgelösten Funktionen `emitter_force_from_gradient` und `curved_radiated_momentum`;
die exakte Formulierung rechnet damit bitgleich wie vorher (Dipol außen und in der Schale, magnetischer Anteil, achiraler und
chiraler Außenraum).

**Impulsbilanz** F_Körper + F_em + Π = 0 (relativ zum größten Term; 2 × 720 Elemente, Wasser außen, Dipol p = (1, i/2, 0,3);
F_Körper über die Parallelfläche im Abstand 0,1 zur Außenfläche):

| Fall | Dipol bei 1,3 | Dipol bei 1,5 |
|---|---:|---:|
| Goldkern mit Wasserschicht bis 1,05: Zweitor / exakt (Goldkugel) | 0,16 / 8,2·10⁻³ | 3,2·10⁻⁴ / 7,6·10⁻⁵ |
| chirales Wasser (χ = 0,05), Glaskern mit Glasschicht: Zweitor / exakt | 0,93 / 0,96 | 3,0·10⁻³ / 3,0·10⁻³ |
| Dipol im verlustfreien Kern (ε = 4, Glasschale bis 1,2): Kraft auf die Kugel r = 1,5 gegen −Π | – | 1,1·10⁻³ (Dipol bei (0,3, 0, 0,4)) |

Die Bilanz ist für jedes Feld eine Identität, das außen die Maxwell-Gleichungen erfüllt; was fehlt, ist Quadratur. Bei 1,3 liegt
die Parallelfläche der Zweitor-Geometrie nur 0,15 vom Dipol (der exakten Goldkugel 0,2), ihre Quadratur löst das Dipolfeld nicht
auf – im chiralen Fall verfehlen beide Formulierungen die Bilanz gleich. Dass das Zweitor bei Gold und 1,3 stärker abweicht,
passt zu v0.78: Seine Außenspur hat nahe am Dipol mehr feinskalige Anteile, deren Nahfeld die Quadratur der Fläche nicht
auflöst. Mit 80 Elementen (Python-Test, Kugel R = 1,6 um eine Schale bis 1,2): Dipol bei 2,5 3,9·10⁻⁴ (exakt 1,8·10⁻⁴), bei
1,9 8·10⁻³ (exakt 5·10⁻⁴; mit 32 statt 64 Winkelpunkten auf der Kugel R = 1,55 beide 8 %).

## Vorkonditionierer des Zweitors (v0.80)

Das Zweitor braucht mehr Iterationen als der homogene Körper, mit der Dicke wachsend (Goldkern, Glasschale, 320 Elemente,
Toleranz 10⁻⁶: d = 0,05 35, d = 0,2 82; homogen 46 bei 10⁻¹⁰), und jede Iteration enthält tanh(dB_G/2) mit seinen Resolventen.
Messungen auf dem Mac sind hier Operationszählungen (B-Anwendungen, Anwendungen von E₁ + E₂) mit einmal gemessenen Kosten je
Operation, keine Gesamtlaufzeiten.

**Wo die Iterationen herkommen.** Ersetzt man den lokalen Vorkonditionierer (E = 0, g = 0 je Element) durch die exakte Inverse
des Systems ohne E₁, E₂ (innere GMRES-Lösung, außen flexibles GMRES), fallen die Iterationen bei d = 0,2 von 82 auf 26, bei
d = 0,05 von 35 auf 27 – unter den homogenen Wert. Die Mehriterationen kommen also ganz aus der tanh-Kopplung, die der lokale
Teil nicht kennt (für hochfrequente Anteile ist tanh ≈ ±1, der lokale Teil setzt u_oben = u_unten). Schon wenige innere Schritte
genügen: 2 / 5 / 10 / 20 Schritte ergeben 60 / 36 / 27 / 26 Iterationen (d = 0,2).

**Kosten von tanh.** Im System ohne E kostet ein Schritt eine tanh-Anwendung, und die ist teuer: Bei d = 0,2 machen die
Resolventen 60 % einer Operatoranwendung aus (720 Elemente), bei d = 0,05 23 %. Ihre 10–12 GMRES-Schritte sind durch das breite
Spektrum von B_G² + σ begrenzt: Block-Jacobi mit dem exakten 24 × 24-Diagonalblock spart kaum (12,2 → 11,5). Gemessene Wege
für ein billiges tanh im Vorkonditionierer:

| Variante (5 innere Schritte), Kosten relativ zu ohne | 320 El., d = 0,2 | 720 El., d = 0,05 | 720 El., d = 0,2 |
|---|---:|---:|---:|
| tanh über Resolventen auf 10⁻² | −14 % | ±0 | ±0 |
| Taylor (d/2)B − (d³/24)B³ | −51 % | −33 % | +240 % (187 statt 96 It.) |
| **Chebyshev-Polynom in B_G auf [−ρ, ρ], Fehler < 10⁻²** | **−26 %** | **−8 %** | **−34 %** |

Die Taylor-Form wächst für d·ρ(B_G)/2 > 1,4 falsch (720 Elemente, Teilschicht 0,1: ρ ≈ 44) und koppelt die hohen Anteile
schlechter als gar nicht. Das Chebyshev-Polynom ist auf dem Spektralintervall beschränkt wie tanh; sein Grad (ungerade, aus
der Interpolation in den Chebyshev-Punkten) passt sich an d·ρ an, ρ mit 10 % Reserve über der Potenziteration. Voreinstellung:
5 innere Schritte, sobald d·ρ/2 > 0,5 in einer Teilschicht (`TwoPortOptions.precond_steps`, 0 schaltet ab).

| Fall (Toleranz 10⁻⁶ / 10⁻¹⁰) | Iterationen ohne → mit | Kosten |
|---|---|---:|
| 320 Elemente, d = 0,2 | 82 → 36 / 134 → 58 | −26 % / −29 % |
| 720 Elemente, d = 0,2 | 96 → 40 / 160 → 65 | −34 % / −38 % |
| 720 Elemente, d = 0,05 | 40 → 27 / 70 → 47 | −8 % / −10 % |

Die Lösung ändert sich nicht (σ gleich auf 1,5·10⁻⁸ bei Toleranz 10⁻⁸). Die Resolventen werden jetzt etwa zwei Stellen genauer
als die Lösung gerechnet (höchstens `inner_tol`): innere Toleranz 10⁻⁶ statt 10⁻¹⁰ ändert σ um 2·10⁻⁸ bei 38 % weniger inneren
Schritten. Ein statt zwei Pole ändert σ um 4·10⁻⁸; die Polzahl bleibt wie bisher.

**Gemittelter Erzeuger.** B_G wird über die Schicht gemittelt (D^{(ν)} an drei Gauß-Punkten in 0 ≤ ν ≤ d, erster Magnus-Term)
statt in der Mitte ausgewertet. Ungeteilte Schicht: d = 0,2 +0,17 % statt +0,29 %, d = 0,3 +0,49 % statt +0,91 %; mit der
Voreinstellung der Unterteilung d = 0,2 +0,029 % statt +0,060 %, Felder der Glasschale (720) im Kern 0,04 %, in der Schale
0,82 %, außen 0,06 % statt 0,12 / 0,97 / 0,11 %. Schlechter: d = 0,3 mit drei Teilschichten −0,057 % statt −0,009 % (vorher
offenbar Fehlerauslöschung) und die Energiebilanz des Dipols im verlustfreien Kern, nicht strahlend/gesamt 2,7·10⁻⁴ statt
4,8·10⁻⁵ (Reziprozität Kern–außen 2,3·10⁻⁴ statt 5,7·10⁻⁵; unabhängig vom Vorkonditionierer geprüft).

## Messung: Calderón-Vorkonditionierung (nach v0.80)

Die Iterationszahl gekrümmter Elemente ist durch das Hauptsymbol festgelegt (Abschnitt „Vorkonditionierung gekrümmter
Elemente“): Bei Gold liegen die Eigenwerte von 2(1 + J)⁻¹T₁ auf vier Ästen um 0,19 − 0,54i, 0,47 + 0,81i, 1,54 − 0,81i,
1,81 + 0,54i. Offen war, ob ein Vorkonditionierer mit dem Operator selbst (Calderón-Typ) sie zusammenzieht.

**Ansatz.** Im Hauptsymbol ist E₁ = E₂ = E mit E² = 1. Vertauschte J mit E, wäre
M = ½(1 + E) + ½(1 − E)J⁻¹ = ½[(1 + J⁻¹) − E(J⁻¹ − 1)] die exakte Inverse von T₁ – eine E-Anwendung mehr je Iteration (etwa
1,5-fache Kosten), keine neue H-Matrix (E = E₂ oder E₁).

**Symbol** (`prototype/curved/calderon_symbol.py`; ebene Fläche, Ê = −iξ̂n als Linksmultiplikation):

- J vertauscht nicht mit Ê (relativer Kommutator 0,84): Ê wirkt durch Linksmultiplikation, J ist nur unter Drehungen um n
  (beidseitige Multiplikation) invariant.
- Eine exakte Inverse der Form X + ÊY oder X + ÊY + ÊZÊ mit drehinvarianten lokalen X, Y, Z (Kommutante der Drehungen um n,
  Dimension 24) gibt es nicht: Rest bei Gold 0,78 bzw. 0,35, bei Glas 0,08 bzw. 0,04.
- Spektrum von T̂M̂: M aus dem Ansatz bringt sieben von acht Eigenwerten genau auf 1, der achte liegt bei Gold bei −2,27, nahe
  der Resonanz (ε = −2,3 + 0,2i) bei −0,18, bei ε = −30 + i bei −7,0; bei Glas bei 1,17. Auch die anderen Anordnungen
  (½(1 + E) + ½J⁻¹(1 − E), mit lokalem Faktor) behalten bei Re ε < 0 einen Eigenwert mit negativem Realteil. Der lokale
  Vorkonditionierer hat dagegen vier Werte rechts der Null.

**Am Operator** (`prototype/curved/calderon_precond.cpp`; Kugel, ebene Welle, Iterationen bei tol 10⁻⁶ / 10⁻¹⁰):

| Fall | lokal 2(1 + J_G)⁻¹ | Calderón mit E₂ | Calderón mit E₁ |
|---|---:|---:|---:|
| Gold, ωa = 0,5, 320 Elemente | 26 / 46 | 50 / 89 | 47 / 87 |
| Gold in Wasser, 720 Elemente | 26 / 47 | 45 / 85 | 44 / 82 |
| nahe Dipolresonanz (ε = −2,3 + 0,2i), 320 | 33 / 64 | 47 / 88 | 47 / 86 |
| Glas (ε = 2,25), ωa = 1, 320 | 10 / 15 | 8 / 13 | 8 / 13 |

Bei Metallen braucht der Calderón-Vorkonditionierer fast doppelt so viele Iterationen, bei Glas 20 % weniger – bei 1,5-fachen
Kosten je Iteration in keinem Fall ein Gewinn. Die Lösungen stimmen überein (σ auf 3·10⁻¹¹). Der negative Eigenwert folgt aus
Re ε < 0 selbst (bei ε = −1 entartete das Symbol, die quasistatische Flächenplasmonresonanz); keine Umordnung der Faktoren
beseitigt ihn. Für T₁ bleibt der lokale Vorkonditionierer; der Punkt ist aus den offenen Aufgaben gestrichen.

## Statische Nahanteile (v0.81)

Bei Spektren wird je Wellenlänge alles neu aufgebaut, und bei gekrümmten Elementen kostet die Nahquadratur (Sauter-Schwab,
adaptive Teilung, Singularitätssubtraktion) den größten Teil: bei 320 Elementen 79 % des Aufbaus (Mac, Gold in Wasser), bei
720 Elementen 56 %. Ihr Aufwand steckt in der Geometrie (Teilung, Fußpunkte, Punkte), nicht im Kern – trotzdem wurde sie je
Wellenzahl und je Operator (innen und außen) neu gerechnet.

**Zerlegung.** Mit den Reihen s = −(1/4π) Σ_{n≥0} (ik)^{n+1} r^{n−1}/n! und v = −(1/4π) Σ_{n≥2} (n−1)(ik)^n r^{n−3}/n! des Kerns
Φ_k n = s n + v z·n + v z∧n gilt exakt

  Φ_k n = A₀ − ik A₁ + k² A₂ − (ik)³/2 · A₃ + R_k,

mit den reellen, von k unabhängigen Anteilen A₀ (v = 1/(4πr³)), A₁ (s = 1/(4πr)), A₂ (v = 1/(8πr)), A₃ (s = r/(4π)) und dem Rest
R_k aus den übrigen Reihengliedern (Konstanten und r², r³, …; für |k|r < 0,5 als Reihe ohne Auslöschung). Die Anteile tragen alle
Singularitäten und den Knick |x − y|; R_k ist glatt bis auf Terme der Ordnung k⁴ r z. A₀ … A₃ werden je Netz mit der vollen
Nahquadratur gerechnet, je Wellenzahl kommt nur R_k mit der Fernregel 7 × 7 dazu.

- **Ein Durchlauf:** Alle Rechenschritte der Nahquadratur sind reell-linear (reelle Gewichte, Geometrie, Basis). Der komplexe
  Kern s = 1/(4πr) + i r/(4π), v = 1/(4πr³) + i/(8πr) liefert daher in einem Durchlauf A₀ und A₁ im Realteil, A₂ und A₃ im
  Imaginärteil; Skalar- (A₁, A₃) und Vektoranteile (A₀, A₂) landen in getrennten Komponenten. Die Singularitätssubtraktion nimmt
  die Realteile (z/r³ analytisch und am Tangentialdreieck, 1/r analytisch), der Selbstterm zerlegt wie bisher nur z/r³.
  Fünf getrennte Durchläufe kosteten 1,25 s, der gepackte 0,26 s – weniger als eine direkte Nahrechnung (0,31–0,39 s).
- **Speicher:** gepackt in einfacher Genauigkeit, 504 B je Nahpaar (die Nahblöcke eines Operators: 1 008 B).
- **A₄** (v = r/(4π), Glied k⁴ r) bleibt im Rest: gespeichert kaum genauer (k = 3, 320 Elemente: 2,8·10⁻⁶ statt 4,4·10⁻⁶) bei
  doppeltem Aufwand. Ohne A₃ (nur A₀ … A₂) lag der Fehler benachbarter Paare bei 1·10⁻⁴ (Gold) bis 6·10⁻⁴ (k = 3), wie k³: Den
  Knick k³|x − y| des Rests löst die Fernregel an zusammenstoßenden Elementen nicht auf.

**Genauigkeit** (Nahblöcke gegen die direkte Rechnung, größte relative Abweichung je Block):

| k | 320 Elemente | 720 Elemente |
|---|---:|---:|
| 0,5 | 4,8·10⁻⁸ | 4,6·10⁻⁸ |
| 0,5·√(−11 + 1,2i) (im Gold) | 1,1·10⁻⁶ | 1,6·10⁻⁷ |
| 1,5 | 4,5·10⁻⁷ | 1,0·10⁻⁷ |
| 3 | 6,5·10⁻⁶ | 1,3·10⁻⁶ |

Das liegt bei der Genauigkeit der Nahquadratur selbst (0,6–2,6·10⁻⁶) und fällt mit dem Netz. σ_ext der Goldkugel in Wasser
ändert sich um 1,6·10⁻⁷ (320) bzw. 2·10⁻⁸ (720), zwei Goldkugeln um 5·10⁻⁷, die Kugel gegen Mie unverändert (−0,0068 %).

**Aufbau** (Goldkugel in Wasser, sechs Wellenlängen, ε zwischen −13 und −9; Mac, 4 Threads, ein Lauf, grob):

| | 320 Elemente | 720 Elemente |
|---|---:|---:|
| direkt (bis v0.80) | 6,5 s (Nahpaare 5,1 s) | 18,9 s (10,6 s) |
| statisch, je Wellenlänge neu (Voreinstellung) | 3,3 s (−49 %) | 13,1 s (−31 %) |
| Spektrum: Anteile einmal gerechnet, weitergegeben | 2,0 s (−70 %) | 10,3 s (−46 %) |

Je Operator und Wellenzahl kostet die Kombination 0,01–0,06 s statt 0,3–0,75 s. Der Rest des Aufbaus sind die H-Matrizen. Die
Voreinstellung lohnt schon für eine einzelne Wellenlänge (ein reeller Durchlauf statt zweier komplexer, Innen- und
Außenoperator teilen ihn); `CurvedNearParams.static_split = False` rechnet wie bis v0.80.

**Benutzung für Spektren:** `st = curved_near_static(mesh)` (gleiche `EntryParams`/`CurvedNearParams` wie die Probleme) oder
`P.near_static()` einer früheren Wellenlänge an `CurvedScatteringProblem(..., near_static=st)` übergeben; mehrere Körper
nehmen ihre Teile daraus (`curved_near_static_part`). Ein fremdes Netz (Elementzahl, Prüfsumme der Knoten) oder andere
Quadraturparameter werden abgelehnt. Geschichtete Körper und das Zweitor nutzen die Zerlegung je Operator (Voreinstellung),
geben die Anteile aber noch nicht über Wellenlängen weiter (seit v0.82: `CurvedNearCache`, nächster Abschnitt).

### Zwischenspeicher für alle Klassen (v0.82)

`CurvedNearCache` hält die statischen Anteile je Netz (Elementzahl, Prüfsumme der Knoten) und Quadraturparametern und rechnet
nur, was fehlt (thread-sicher). `CurvedScatteringProblem`, `CurvedLayeredScatteringProblem` und `CurvedTwoPortProblem` nehmen
ihn als `near_cache`; ohne legen die beiden letzten einen eigenen an, damit gleiche Netze innerhalb eines Problems (beide
Helizitäten chiraler Gebiete) die Anteile teilen. Für ein Spektrum denselben Speicher an jede Wellenlänge übergeben. Geschichtete
Körper rechnen mit `curved_layered_near_params()`, die anderen Klassen mit der Voreinstellung – andere Quadratur, also eigene
Einträge im Speicher.

Aufbau, vier Wellenlängen, Goldkern mit Glasschale in Wasser, 2 × 320 Elemente (Mac, grob; „ohne“ schon mit den statischen
Anteilen je Operator aus v0.81):

| | ohne Speicher | mit Speicher |
|---|---:|---:|
| geschichtet, d = 0,2 | 11,9 s | 6,0 s (−50 %) |
| geschichtet, d = 0,05 | 54,8 s | 16,5 s (−70 %) |
| Zweitor, d = 0,2 / 0,05 | 4,2 s / 4,4 s | 2,1 s / 2,1 s (−51 / −52 %) |

Dünne Schichten gewinnen am meisten: Dort ist die Nahquadratur zwischen den dicht liegenden Flächen der teuerste Teil (v0.63).
Die Ergebnisse sind gleich (σ auf 4·10⁻¹⁵; dieselben Anteile, nur einmal gerechnet).
