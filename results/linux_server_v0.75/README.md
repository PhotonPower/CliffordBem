# Linux-Prüfung nach v0.75: Rohdaten der Messungen

Rechner: 2 × AMD EPYC 9015 (2 × 8 Kerne, SMT: 32 Threads), 1 TB RAM, g++ 14.3.1, `-O3`. Der Server wurde mit anderen Nutzern
geteilt (Last 13 bis 25), die Zeiten schwanken daher; Auswertung und Entscheidungen in `docs/results_curved.md`.

| Datei | Programm | Inhalt |
|---|---|---|
| `point_aca_{1,12,32}threads.log` | `prototype/curved/point_aca_build.cpp` | H-Matrix mit ACA auf Elementpaaren und auf Quadraturpunkten (v0.64), je zweimal; 1 Thread: n = 8 (mit `--error`), 16; 12 Threads: ebenso; 32 Threads: n = 16, 24 |
| `point_aca_32threads_n24_error.log` | dasselbe, n = 24 mit `--error` | Produktfehler bei 11 520 Elementen |
| `solve_profile.log` | `prototype/curved/solve_profile.cpp` | Aufbau, Lösen, Produkt, Anteile, Skalierung (n = 8, 16, 24) |
| `solve_profile_march_native.log` | dasselbe mit `CBEM_NATIVE=ON`, `-march=native` | Gegenprobe (n = 8, 16; 1 und 16 Threads) |
| `impulsbilanz_konvergenz.log` | `prototype/curved/impulsbilanz_konvergenz.cpp` | Impulsbilanzen aus `test_curved_layered` (11b–d) für n = 4, 6, 8 |
