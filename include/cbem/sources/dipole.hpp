#pragma once
// Elektrischer Dipol als Anregung, Zerfallsraten eines Emitters vor Nanostrukturen (v0.26).
//
// Konventionen wie im Kern: e^{-i omega t}, omega = k0 (eps0 = mu0 = 1), F = sqrt(eps) E + I sqrt(mu) H, H so normiert, dass fuer
// die ebene Welle H = sqrt(eps/mu) d x E gilt (d. h. H ist das physikalische H in Einheiten mit eps0 = mu0 = 1). Dipol p am
// Ort r0 im (achiralen) Aussenmedium, Strom J = -i omega p delta(x - r0), G = e^{ikr}/(4 pi r), n = (x - r0)/r:
//   H = omega k (n x p) G (1 - 1/(ikr)),
//   E = (1/eps) [ k^2 (n x p) x n + (3 n (n.p) - p)(1/r^2 - ik/r) ] G.
// Zerfallsraten relativ zum freien Dipol im selben Medium:
//   gesamt:     gamma/gamma0 = 1 + 6 pi eps Im(conj(p).E_s(r0)) / (k^3 |p|^2)   (Streufeld am Ort des Dipols),
//   strahlend:  Leistung des Fernfeldes (Dipol + Streufeld) / Leistung des freien Dipols (Gauss-Legendre x gleichmaessig in phi),
//   nicht strahlend (Absorption im Koerper): gesamt - strahlend.
// Die induzierte Ladung ist auf einen Fleck der Groesse etwa d (Abstand zur Oberflaeche) konzentriert; das Netz muss dort
// Elemente deutlich kleiner als d haben. Die Projektion des Dipolfeldes auf die Dreiecke unterteilt nahe Dreiecke adaptiv
// (Feld ~ 1/r^3), das behebt den Fehler der rechten Seite, nicht den der Diskretisierung.
#include <vector>
#include "cbem/sources/near_field.hpp"

namespace cbem {

// E und H des Dipols p am Ort r0 im Medium m (achiral) am Punkt x; optional zusaetzlich ein magnetischer Dipol md (v0.32),
// aus dem elektrischen ueber die Dualitaet (E -> H, H -> -E, eps <-> mu, p -> m):
//   H_m = (1/mu) [k^2 (n x m) x n + (3 n (n.m) - m)(1/r^2 - ik/r)] G,   E_m = -omega k (n x m) G (1 - 1/(ikr)).
// Mit dieser Normierung strahlt m im Vakuum wie p gleichen Betrags; m = +-i sqrt(mu/eps) p strahlt rein in einer Helizitaet.
void dipole_field(const Medium& m, real omega, const Vec3& r0, const CVec3& p, const Vec3& x, CVec3& E, CVec3& H, const CVec3& md = CVec3{});

// Elektrischer und magnetischer Dipol im Pasteur-Medium (v0.69; D = eps E + i chi H, B = mu H - i chi E). Mit eta = sqrt(mu/eps),
// n = sqrt(eps mu) erfuellt Q_s = E + i s eta H (s = +-1) die Gleichung curl Q_s = lambda_s Q_s + i s eta J - M,
// lambda_s = s k_s, k_s = omega (n + s chi) (= Medium::k(omega, -s); s wie circular_polarization: p = x + i s y laeuft mit k_s).
// Fuer J = -i omega p delta, M = -i omega m delta (wie dipole_field) und a_s = s eta omega p + i omega m:
//   Q_s = (lambda_s^2 + grad div)(a_s g_s)/lambda_s + grad g_s x a_s,   g_s = e^{i k_s r}/(4 pi r),
//   E = (Q_+ + Q_-)/2,   H = (Q_+ - Q_-)/(2 i eta).
// Fuer chi = 0 ist das dipole_field. Nahfeld: E ~ E_stat/(eps - chi^2/mu) und H ~ (i chi/mu) E (statische Kopplung).
void chiral_dipole_field(const Medium& m, real omega, const Vec3& r0, const CVec3& p, const Vec3& x, CVec3& E, CVec3& H,
                         const CVec3& md = CVec3{});
// Im[conj(p).E_0(r0) + conj(m).H_0(r0)] des freien Dipols am eigenen Ort (richtungsgemittelt; die abgestrahlte Leistung ist
// omega/2 mal diesem Wert), fuer achirale und chirale Medien (Realteile von n, eta, chi):
//   (omega/(12 pi)) [eta S2 |p|^2 + S2 |m|^2/eta + 2 S1 Im(conj(m).p)],   S2 = k_+^2 + k_-^2,   S1 = k_+^2 - k_-^2;
// achiral: k^3 |p|^2/(6 pi eps) + k^3 |m|^2/(6 pi mu) wie in dipole_rates. Pp, Pm: Anteile der Helizitaeten s = +-1
real free_dipole_im(const Medium& m, real omega, const CVec3& p, const CVec3& md = CVec3{}, real* Pp = nullptr, real* Pm = nullptr);
// Abgestrahlter Impuls je Zeit des freien Dipols (v0.72; Rueckstoss = -Pi): je Helizitaet ist das Fernfeld
// E_inf = k_s [s (x x a_s) x x + i x x a_s]/(8 pi), Impulsstrom (k_s/omega) sqrt(eps/mu)/2 |E_inf|^2; ueber die Kugel
//   Pi = sum_s s k_s^3 sqrt(eps/mu) Im(a_s* x a_s) / (48 pi omega),   a_s = s eta omega p + i omega m.
// Achiral: (omega k^3/(12 pi)) Re(p x m*) (wie emitter_force); chiral strahlt auch ein zirkularer elektrischer Dipol
// unsymmetrisch (Sum_s s k_s^3 != 0). Realteile von n, eta, chi.
Vec3 free_dipole_recoil(const Medium& m, real omega, const CVec3& p, const CVec3& md = CVec3{});
// Projektion der Spur F = sqrt(eps) E + I sqrt(mu) H des Dipolfeldes auf die stueckweise konstanten Dichten (wie
// project_plane_wave), nahe Dreiecke adaptiv unterteilt (sub ~ 4 h / Abstand, hoechstens max_sub)
std::vector<cplx> project_dipole(const TriangleMesh& mesh, const Medium& m, real omega, const Vec3& r0, const CVec3& p, int max_sub = 24,
                                 const CVec3& md = CVec3{});

struct DipoleRates {
    real total = 0, radiative = 0, nonradiative = 0;   // relativ zum freien Dipol
    real distance = 0;                                  // Abstand des Dipols vom Netz
    bool too_close = false;                             // Abstand < 2 % der Elementgroesse (Streufeld am Dipolort unzuverlaessig)
    // zirkular polarisierte Lumineszenz (v0.32): abgestrahlte Leistung je Helizitaet s = +-1 (Beschriftung wie
    // circular_polarization), relativ zur Gesamtleistung des freien Emitters; rad_plus + rad_minus = radiative
    real rad_plus = 0, rad_minus = 0;
    real glum = 0, glum_free = 0;                       // g_lum = 2 (P+ - P-)/(P+ + P-), mit Teilchen bzw. frei
};

// Raten aus der geloesten Gesamtspur h auf der Flaeche zum Aussenraum und der projizierten Dipolspur b (h_s = h - b)
// Mit magnetischem Dipol md: gamma/gamma0 = 1 + [Im(p*.E_s) + Im(m*.H_s)] / [k^3 |p|^2/(6 pi eps) + k^3 |m|^2/(6 pi mu)]
// (gleicher Vorfaktor nach der Dualitaet; keine Kreuzterme in der Gesamtleistung, die Abstrahlmuster haben entgegengesetzte
// Paritaet -- wohl aber in der Aufteilung nach Helizitaeten)
DipoleRates dipole_rates(const TriangleMesh& outer, const std::vector<cplx>& h, const std::vector<cplx>& b, const Medium& m,
                         real omega, const Vec3& r0, const CVec3& p, int ntheta = 40, const CVec3& md = CVec3{});
// Projektor-Vorzeichen (P_+ oder P_-) der Helizitaet s im Sinne von circular_polarization
int helicity_projector_sign(int s);

// Fluoreszenzverstaerkung eines fest, aber zufaellig orientierten Emitters (v0.27): Anregung exc[a] = |E_a|^2/|E0|^2 bei der
// Anregungswellenlaenge, Raten rates[a] bei der Emission, jeweils fuer die Richtungen a = x, y, z; q0 intrinsische Quantenausbeute:
//   F/F0 = sum_a exc[a] q_a / q0,   q_a = gamma_rad,a / (gamma_tot,a + (1 - q0)/q0).
// Anregung und Quantenausbeute werden gemeinsam gemittelt (nicht das Produkt der Mittelwerte).
real fluorescence_enhancement(const real exc[3], const DipoleRates rates[3], real q0);

}  // namespace cbem
