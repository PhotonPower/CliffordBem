# Architektur und Ausbauplan (Stand 0.82)

## Leitlinien

1. **Eintragsauswertung als zentrale Schnittstelle.** Alle Operatoren werden über
   `KernelEntries` ausgewertet: Fernfeld (Gauß), benachbarte Paare (Sauter-Schwab bzw. halbanalytisch),
   nahe Paare (analytisches Innenintegral, adaptive Außenregel), einmal vorberechnet im Nahfeld-Cache.
   H-Matrix, dichte Blöcke, Systemeinträge und Vorkonditionierer rufen nur diese Schnittstelle auf. Neue Kerne (Helmholtz, Elastodynamik) kommen als weitere Implementierungen hinzu.
2. **Kernkomponenten statt 8×8-Blöcke.** Für den Cauchy-Operator werden je Dreieckspaar die vier
   Komponenten K_c = ∬ Φ_k (Skalar + Vektor) komprimiert. Die Multivektorstruktur
   E_ij = −2/√(|τ_i||τ_j|) L((s + v) n_j) steckt im Operator (`CauchyOperator`). Das spart Faktor 16
   und trennt Geometrie/Kern von der Algebra.
3. **Algebra ohne Abhängigkeiten.** `Multivector` mit Bitmasken-Blades; Linksmultiplikation als
   8×8-Matrix. Für Leistung später spezialisierte Grad-Darstellungen (Grad 1+2 für
   Maxwell-Anteile, 0+3 für Hilfsgrade) entsprechend der Blockstruktur aus AP 1.
4. **Keine externen Bibliotheken im Kern.** QR und SVD für die Nachkompression sind eigene
   Implementierungen (kleine Matrizen). LAPACK/BLAS kann später optional angebunden werden. Die Python-Anbindung (pybind11) ist optional
   (`CBEM_BUILD_PYTHON`) und berührt den Kern nicht.
5. **Reproduzierbarkeit.** Jede Funktionalität hat einen Test gegen eine unabhängige Referenz
   (feine Quadratur, dichte Matrix, Python-Prototyp, Mie).

## Module und nächste Schritte

| Modul | Stand 0.12 | Nächste Schritte |
|---|---|---|
| core | Grundtypen, Materialmodelle (konstant, n/k-Tabellen) | Drude-Lorentz-Fits, Größenkorrektur der Dämpfung |
| clifford | Multivektoren, geometrisches Produkt, Inverse (Nullteiler-Erkennung), Linksmultiplikation | spezialisierte Grad-Darstellungen |
| geometry | Kugel, Würfel (gleichmäßig/gradiert), Mehrkörpernetze, Parallelflächen (`offset_surface`, auf Gehrung, Prüfung auf Faltung/Durchdringung), Abstand Punkt–Fläche mit Gittersuche, Windungszahl, konform verdichtete Ikosaederkugel, Prüfung auf sich berührende oder durchdringende Körper, Gmsh-Import (2.2/4.1), Dunavant, konische Gauß-Regeln (v0.52), Sauter-Schwab (seit v0.53 auch anisotrop) | gekrümmte Elemente – nach Messung (`results_curved.md`) nur zusammen mit unstetig linearen Dichten lohnend (Kugel: Fehler bei 320 Elementen 5,7 % → ≤ 0,02 % Glas, 7,3 % → ≤ 0,12 % Gold; allein gekrümmt: halbiert bzw. verdoppelt); lineare Dichten auf ebenen Elementen umgesetzt (Stufe 2a, v0.45); Stufe 1b (v0.46): quadratische Elemente erhalten die Konvergenz (Kugel, 320 Elemente: −0,02 % Glas, −0,12 % Gold); Stufe 2b (v0.47): quadratische Elemente mit linearen Dichten im Kern (`QuadraticMesh`, `CurvedScatteringProblem`; Kugel, 320 Elemente: −0,012 % Glas, −0,007 % Gold); Gmsh zweiter Ordnung (v0.48), Nahquadratur mit Singularitätssubtraktion (v0.49, Aufbau halbiert); offen: Nahfeld/Kräfte, H-Matrix mit sieben Komponenten beschleunigen –, nichtkonforme Kantennetze, Selbstdurchdringung einzelner Gmsh-Netze |
| kernel | Dirac-Kern (für gekrümmte Elemente auch in reeller Arithmetik, `dirac_kernel_fast`, v0.50), Wilton-Integrale (asinh-Form) | analytisch fortgesetzter Kern für komplexe Punkte (Streckung um Spitzen) |
| assembly | Fernfeld (Gauß 7×7); benachbarte Paare: Sauter-Schwab (gleichseitig) bzw. halbanalytisch gradiert (gestreckt); nahe Paare: adaptive Außenregel, optional mit Randabstand (parallele Flächen); Nahfeld-Cache; unstetig lineare Dichten (`LinearKernelEntries`, v0.45): 3×3 Formfunktionen je Elementpaar, analytische Innenintegrale für λ_b, antisymmetrisierter Selbstterm; `CurvedNearStatic` (v0.81): statische Nahanteile A₀ … A₃ je Netz, je Wellenzahl nur der glatte Rest; `CurvedNearCache` (v0.82) für Spektren aller gekrümmten Klassen | nichtkonforme Nachbarschaften, schnellere Nahpaare auf gestreckten Elementen |
| hmatrix | Clusterbaum (Netze und beliebige Punkte), ACA (gemeinsam, komponentenweise, Multivektor-Pivots), ACA+ (Voreinstellung), Nachkompression, ACA mit exakten Einträgen, Speicher in einfacher Genauigkeit (v0.56), ACA auf Quadraturpunkten für gekrümmte Elemente (v0.64, zunächst aus) | |
| operators | Cauchy-Operator, chiraler Innenoperator, blockdiagonaler Mehrkörper-Innenoperator, T₁ mit Medium je Dreieck, geschichtete Transmission (Gebietsoperatoren je Gebiet), dichte Blöcke; `LinearCauchyOperator` (v0.45), chiraler Innenoperator für beliebige Randoperatoren, T₁ mit Normale je Basisfunktion | Substrate (geschichtete Außenmedien, Green-Funktion der Schichtung) |
| solvers | GMRES, punktweise 2(1+J)⁻¹, Blockvorkonditionierung (Kanten/Ecken, Cluster; mehrere Körper, chiral), HODLR-Faktorisierung, Krylov-Recycling (rohe Krylov-Vektoren und GCRO-DR mit harmonischen Ritz-Vektoren), Eigenlöser für kleine komplexe Matrizen | H-LU mit starker Zulässigkeit, Deflation resonanter Moden, parallele GMRES-Vektoroperationen |
| sources | ebene Welle (linear/zirkular), Nahfeld und Kräfte auch auf gekrümmten Elementen (v0.58; Karten mit H-Matrix v0.61), Fernfeld, Extinktion, Vorwärtsamplitude S(0) (Betrag, Phase), Lebedev-Richtungen; chirales Außenmedium: Helizitätswelle, Extinktion je Kanal (`chiral_incidence`); Nahfeld im Außenraum mit halbanalytischer Nahquadratur, Feldverstärkung, optische Chiralität, rechteckige H-Matrix `NearFieldOperator` (`near_field`); elektrischer und magnetischer Dipol als Quelle, Zerfallsraten, Fluoreszenzverstärkung, zirkular polarisierte Lumineszenz (`dipole`); optische Kräfte über den Spannungstensor (auch im chiralen Medium), die Impulsbilanz im Fernfeld und in Dipolnäherung, auch enantioselektiv, Kraftkarten (`optical_force`); allgemeine einfallende Felder: Dipol, Gaußstrahl, fokussierter Strahl, auch im chiralen Medium (`incident_field`) | Dipole in Schichten (gekrümmt seit v0.67) und in chiralen Medien (Feld und gekrümmte Schichten seit v0.69, Raten im chiralen Außenraum gekrümmt seit v0.70), Streumatrix, Dipolquellen im chiralen Medium, Pinzette für Mikrometer-Teilchen |
| problems | ScatteringProblem (ein/mehrere Körper, chirale Medien, Hintergrundmedium, Systemeinträge); LayeredScatteringProblem (Grenzflächengraph: Kern-Schale, Mehrfachschichten, Einschlüsse, chirale Schichten); ThinLayerScatteringProblem (eine Fläche je Körper, mehrere Körper; Dirac-Form 2. Ordnung mit Formoperator, glatten Normalen und quadratischer Anpassung der zweiten Ableitungen über die Knotennachbarschaft; Sprungform 1. Ordnung mit Kleinste-Quadrate-Gradient und Divergenz in Flussform; chirale Schichten und Kerne über den zentralen Multivektor K = k₊P₊ + k₋P₋); TwoPortLayerProblem (Schichten als Zweitore nach dem Vorbild der S-Matrix, E₂ auf der Außenfläche, E₁ auf dem Kern, g(s) über Partialbrüche mit dünnbesetzten Resolventen; Mehrfachschichten blockbidiagonal, jede Schicht auf ihrer eigenen Fläche, automatische Unterteilung dicker Schichten; mehrere Körper mit E₂ auf der Vereinigung und E₁ blockdiagonal); LinearScatteringProblem (v0.45: lineare Dichten auf ebenen Dreiecken, achirales Außenmedium); CurvedScatteringProblem (v0.47) und CurvedLayeredScatteringProblem (v0.62: Grenzflächengraph auf quadratischen Elementen, Nahquadratur mit Randabstand für dünne Schichten); CurvedTwoPortProblem (v0.76: Zweitor auf quadratischen Elementen, Galerkin-Matrix B_G des Erzeugers mit Kantentermen, tanh(dB_G/2) über Partialbrüche in B_G²; v0.77 Felder in Kern und Schichten, v0.78 Dipole außen und im Kern, v0.79 Kräfte, v0.80 Vorkonditionierer mit innerem GMRES und flexiblem GMRES außen) | mehrere rechte Seiten gleichzeitig, Wiederverwendung über Wellenlängen; Block-/HODLR-Vorkonditionierung für geschichtete Körper; neutrale Referenz mit gemeinsamem Aufbau; Dünnschicht: Krümmungssprünge an Rundungsübergängen, Nahfelder und Kräfte in chiralen Medien; Zweitor: Vorkonditionierer mit Kopplung benachbarter Schichten (Iterationen wachsen mit der Zahl der Teilschichten), Schichten nach innen |
| apps | Kugel, chirale Kugel, Würfel, Würfel-Dimer, Kugel-Dimer, Gmsh-Geometrien, Spektren (auch beschichtet), beschichtete Körper, Kompressionsbenchmark | Parameterstudien für AP 4 |
| prototype/resonance | 2D-Galerkin mit Streckung in log r, Absorber, angereicherte Eckelemente, 3D-Nullstellenanalyse | transparenter Kantenabschluss (diskrete DtN, Hardy-Raum-Ansatz) |
| bindings | pybind11-Modul `cliffordbem._cbem` mit Paket `cliffordbem` (v0.42): öffentliche API des Kerns, NumPy-Arrays, Rechnung ohne GIL, Lebensdauer über `keep_alive`/Kopien, `pip install .`; eigene einfallende Felder als Python-Klassen, vektorisiert und bitgleich zum C++-Pfad (v0.43) (`docs/python.md`) | Typ-Stubs (.pyi), Wheels für weitere Plattformen |

## Bekannte Grenzen

- **Resonanzfenster an scharfen 3D-Kanten:** Für Kontraste im kritischen Intervall (rechter Winkel: [−3, −1/3])
  laufen Eckwellen in die Kante, die am innersten Element reflektiert werden. In 2D löst Galerkin mit komplexer
  Streckung in log r das Problem; an 3D-Kanten erzeugt dieselbe Streckung Kernsingularitäten (z·z = 0 auf dem
  komplexen Rand), an Spitzen ist sie zulässig, ist im C++-Kern aber noch nicht umgesetzt
  (`results_resonance_window.md`). Praktischer Weg: abgerundete Kanten mit aufgelöstem Radius (`results_roundcube.md`).
- **Nahfeld auf gestreckten Elementen:** Die Zahl der Nahpaare ist groß (D < 2,5 h_max ist für die Fernfeldregel
  nötig); die Vorberechnung dominiert dort die Aufbauzeit. Sauter-Schwab wird nur bis Seitenverhältnis 1,6 verwendet.
- **Sauter-Schwab** setzt konforme Netze voraus (Nachbarschaft über gemeinsame Knoten).
- **Vorkonditionierung an Plasmonresonanzen:** lokale Blöcke und HODLR senken die Iterationen nur begrenzt; nahe
  Resonanzen ist T₁ schlecht konditioniert.
- **Dünne Schichten (d ≪ h):** Die Absolutwerte tragen einen systematischen Fehler von der Größe des
  Diskretisierungsfehlers (diskret E² ≠ 1); die Schichtwirkung ist als Differenz zu einer neutralen Rechnung auf
  denselben Netzen zu bestimmen (`results_coated.md`). Eindeutigkeit für verschachtelte Gebiete ist nicht bewiesen.
- **Dünnschicht-Näherung:** zweite Ordnung mit Restfehler ≈ 4 (d/a)² bei dielektrischen Schichten, grob um |ε_Metall| verstärkt,
  wenn die Kette durch Metall propagiert (Referenzfläche daher auf die Metallseite). Die Terme wachsen wie (d/h)², für d ≳ h
  steigen die Iterationen stark (d/h = 1,5: 476). Die Krümmung muss aufgelöst sein: am Silberwürfel mit 3 Elementen je
  Viertelrundung 5–13 % Unterschied zur exakten Rechnung (Diskretisierung, fällt mit dem Netz). Chirale Schichten und
  Kerne nur in der Dirac-Form; das Außenmedium muss achiral sein.
- **Zweitor:** Krümmung je (Teil-)Schicht bis O(d²); durch die automatische Unterteilung konvergent bis d/a = 0,5, dafür
  wachsen die Iterationen (d/a = 0,5: 156 bei n = 12). Schichten nach außen; mehrere Körper; Kugel, Kugel-Dimer und Gmsh.
- **CD dünner chiraler Schalen:** Die exakte Zwei-Flächen-Rechnung verfehlt ihn bei d/h ≲ 0,4 um 30–50 %; die
  Dünnschicht-Näherung ist dort vorzuziehen.
- **Rechenumgebung der Studien:** ein Kern, 3 GB Speicher; die Netzgrößen der Berichte sind dadurch begrenzt.
