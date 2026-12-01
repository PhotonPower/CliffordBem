#pragma once
// Geschichtete Koerper auf gekruemmten (quadratischen) Elementen (v0.62): Kern-Schale, Mehrfachschichten, mehrere Koerper.
//
// Formulierung wie LayeredScatteringProblem (layered_problem.hpp): Grenzflaechengraph aus geschlossenen, nach aussen
// orientierten Flaechen, je Flaeche die Aussenspur h_s (24 Unbekannte je Element in der psi-Basis), Innenspur J_G h_s mit der
// Galerkin-Projektion der Transmissionsabbildung (Mediumpaar der Flaeche). Je Gebiet R ein CurvedCauchyOperator auf seinem
// Rand (Flaechen mit ihren eigenen Aussennormalen, Vorzeichen sigma in der Dichte); Zeile s:
//   1/2 (h_s - [E_out(sigma u)]_s) + 1/2 (J_G h_s - [E_in(sigma u)]_s) = b_s   (b nur an Flaechen zum Aussenraum).
// Fuer einen homogenen Koerper ist das T_1 von CurvedScatteringProblem. Vorkonditionierung 2 (1 + J_G)^{-1} je Element.
//
// Duenne Schichten (Flaechen im Abstand d << h): Nahquadratur mit Randabstand und Abstaenden zur gekruemmten Flaeche
// (CurvedNearParams::adapt_to_boundary, Voreinstellung curved_layered_near_params()). Goldkern mit Glasschale gegen
// Aden-Kerker, 2 x 1280 Elemente: sigma_ext auf 2e-6 (d = 0,2) bis 2,5e-5 (d = 0,01 ... 0,05), die Wirkung der Schicht direkt
// gegen die Rechnung ohne Schicht auf 2e-4 (konstante Dichten: 0,3-0,9 % bzw. 1-2 % gegen eine neutrale Vergleichsrechnung;
// docs/results_curved.md). Der Aufbau waechst mit abnehmendem d (Band der Breite d um die Kanten uebereinanderliegender
// Elemente): 17 s (d = 0,2) bis 160 s (d = 0,01) mit 12 Threads (v0.63; v0.62: 440 s).
#include <memory>
#include <vector>

#include "cbem/operators/chiral_cauchy_operator.hpp"
#include "cbem/operators/curved_operators.hpp"
#include "cbem/problems/layered_problem.hpp"
#include "cbem/sources/curved_near_field.hpp"
#include "cbem/sources/dipole.hpp"

namespace cbem {

struct CurvedLayeredGeometry {
    std::vector<QuadraticMesh> surfaces;        // geschlossene, nach aussen orientierte Flaechen
    std::vector<int> inside, outside;           // Gebiet innen / aussen je Flaeche
    std::vector<Medium> region_medium;          // Medium je Gebiet; Gebiet 0 = Aussenraum
    // duenne Schichten je Flaeche (v0.73, Naeherung erster Ordnung, curved_thin_layer_blocks): von innen nach aussen, Anteil
    // innerhalb der Flaeche (0: Flaeche = Kernoberflaeche, Schicht waechst nach aussen); leer = keine
    std::vector<std::vector<Coating>> thin;
    std::vector<real> thin_inner_fraction;
    void add_thin_coating(int surface, const std::vector<Coating>& coatings, real inner_fraction = 0.0) {
        thin.resize(surfaces.size()); thin_inner_fraction.resize(surfaces.size(), 0.0);
        thin.at(static_cast<std::size_t>(surface)) = coatings; thin_inner_fraction[static_cast<std::size_t>(surface)] = inner_fraction;
    }
    explicit CurvedLayeredGeometry(Medium exterior = {}) : region_medium{exterior} {}
    int add_region(const Medium& m) { region_medium.push_back(m); return static_cast<int>(region_medium.size()) - 1; }
    int add_surface(const QuadraticMesh& m, int in, int out) {
        surfaces.push_back(m); inside.push_back(in); outside.push_back(out); return static_cast<int>(surfaces.size()) - 1;
    }
    std::size_t elements() const { std::size_t n = 0; for (auto& s : surfaces) n += s.size(); return n; }
};

// wie fuer LayeredGeometry: homogener Koerper, verschachtelte Flaechen (von aussen nach innen), beschichteter Koerper
// (Parallelflaechen ueber offset_surface(QuadraticMesh), fuer glatte Flaechen)
int add_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& inner, int parent = 0);
std::vector<int> add_layered_body(CurvedLayeredGeometry& g, const std::vector<QuadraticMesh>& surfaces_outer_first,
                                  const std::vector<Medium>& media, int parent = 0);
std::vector<int> add_coated_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& core,
                                 const std::vector<Coating>& coatings, bool outward = true, int parent = 0);

// Koerper mit duenner Schicht (v0.73): eine Flaeche, Kern und Schichten in der Naeherung erster Ordnung (add_body +
// add_thin_coating); gibt das Gebiet des Kerns zurueck
int add_thin_coated_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& core, const std::vector<Coating>& coatings,
                         real inner_fraction = 0.0, int parent = 0);

// Duenne Schichten in erster Ordnung auf gekruemmten Elementen (v0.73): Galerkin-Projektion der Sprungbedingungen wie die
// Sprungform der ebenen Elemente (thin_layer_problem.hpp, Jump1),
//   [E_t] = a_E grad_G D_n - i omega b_H n x H_t,   [H_t] = a_H grad_G B_n + i omega b_E n x E_t,
//   [D_n] = -b_E div_G E_t,   [B_n] = -b_H div_G H_t,   a_E = sum d (1/eps_c - 1/eps_X), b_E = sum d (eps_c - eps_X) (ebenso H),
// mit dem verdraengten Medium X (innen: Anteil f, aussen 1 - f). Innenspur = J h - Sprung (in Medium 1 skaliert). Anders als
// bei stueckweise konstanten Dichten haben die linearen Dichten im Element einen Flaechengradienten: grad_G und div_G werden je
// Element exakt aus der quadratischen Geometrie gebildet (Metrik, Ableitung der Normalen), Spruenge der Dichten zwischen
// Elementen bleiben unberuecksichtigt (gebrochene Ableitung, fuer glatte Spuren O(h)). Ergebnis: L_G je Element (24 x 24,
// lokal), J_eff = J_G + L_G. Seit v0.75 auch Pasteur-Medien (Kern, Schichten, aussen): E_n = (mu D_n - i chi B_n)/Delta,
// H_n = (eps B_n + i chi D_n)/Delta, B_t = mu H_t - i chi E_t, D_t = eps E_t + i chi H_t je Medium (Delta = eps mu - chi^2).
// Gueltig fuer d << Kruemmungsradius, d |k| << 1. Addiert L_G zu JG der Elemente elems (globale Indizes in m).
// Kopplung zwischen Elementen: Zeilen von Element row, Spalten von Element col (24 x 24, zeilenweise)
struct CurvedCoupling { std::size_t row = 0, col = 0; std::vector<cplx> B; };
// coup != nullptr: konsistente Flaechenableitungen ueber die Kanten (partielle Integration im Element mit dem Kantenmittel
// der Nachbarspuren, ∫ psi_a grad f = gebrochen + ∮ psi_a (f_mittel - f_eigen) nu, ebenso div); ohne: nur gebrochene
// Ableitung (Fehler O(h^2) der Schichtwirkung, bei verdraengtem Metall stark verstaerkt). Elemente der Liste muessen eine
// geschlossene, konforme Flaeche bilden.
void curved_thin_layer_blocks(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const std::vector<std::size_t>& elems,
                              const Medium& inner, const Medium& outer, const std::vector<Coating>& coatings, real inner_fraction,
                              real omega, std::vector<std::vector<cplx>>& JG, std::vector<CurvedCoupling>* coup = nullptr);

// Nahquadratur fuer geschichtete Koerper: Randabstand und Abstaende zur gekruemmten Flaeche (v0.62); seit v0.63 aeusseres
// Kriterium 3 statt 1,5 (das Innenintegral ist ueber einer Schicht tangential sehr glatt) und die Korrektur in Polarkoordinaten
// (8 x 6) fuer Punkte naeher als 0,3 h. Eintraege gegen eine verschaerfte Referenz weiter auf 1,0-1,3e-6 je Paar; Aufbau bei
// d = 0,01: 2 x 320 Elemente 80 s statt 288 s, 2 x 1280 Elemente 161 s statt 427 s (docs/results_curved.md)
inline CurvedNearParams curved_layered_near_params() {
    CurvedNearParams np;
    np.adapt_to_boundary = true; np.subtract_outer_ratio = 3.0;
    np.polar_radial = 8; np.polar_angular = 6; np.polar_below = 0.3;
    return np;
}

// Dipolraten aus dem Streufeld Fs am Dipolort (Multivektor im Quellmedium m) und der Spur he auf dem Rand me des Aussenraums
// (bei Quelle im Aussenraum, src_outside, nur der Streuanteil: Spur minus Dipolspur); gesamt, strahlend (Fernfeld, je
// Helizitaet), nicht strahlend, g_lum wie CurvedLayeredScatteringProblem::dipole_rates (v0.78 herausgeloest, rechnet
// unveraendert; gemeinsam mit CurvedTwoPortProblem). distance und too_close setzt der Aufrufer.
DipoleRates curved_dipole_rates(const Multivector& Fs, const Medium& m, bool src_outside, const QuadraticMesh& me, const std::vector<cplx>& he,
                                const Medium& ext, real omega, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta);

// Kraft auf den Emitter aus dem Gradienten des Streufeldes am Dipolort (Quellmedium m): 1/2 Re[sum p_j grad E_s,j* + m_j grad H_s,j*]
// minus Rueckstoss des freien Dipols (achiral (omega k^3/(12 pi)) Re(p x m*), chiral free_dipole_recoil), und abgestrahlter Impuls
// aus der Spur he auf dem Rand me des Aussenraums (Quelle aussen: Streuanteil, src_outside; der freie Dipol wird je Kanal
// addiert). Wie CurvedLayeredScatteringProblem::emitter_force / radiated_momentum (v0.79 herausgeloest, rechnen unveraendert;
// gemeinsam mit CurvedTwoPortProblem).
Vec3 emitter_force_from_gradient(const FieldGradient& g, const Medium& m, real omega, const CVec3& p, const CVec3& md);
Vec3 curved_radiated_momentum(const QuadraticMesh& me, const std::vector<cplx>& he, const Medium& ext, real omega, bool src_outside, const Vec3& r0,
                              const CVec3& p, const CVec3& md, int ntheta);

class CurvedLayeredTransmissionOperator {
public:
    struct Region {
        const BoundaryOperator* E;               // Cauchy-Operator auf dem Gebietsrand (lokale Nummerierung)
        std::vector<std::size_t> el;             // globaler Elementindex je lokalem Element
        std::vector<char> is_inner;              // 1: Gebiet liegt innen an dieser Flaeche (Spur J_G h, sigma = +1)
    };
    // JG, P: je Element 24 x 24 (curved_transmission_blocks)
    CurvedLayeredTransmissionOperator(std::vector<Region> regions, std::vector<std::vector<cplx>> JG, std::vector<std::vector<cplx>> P,
                                      std::vector<CurvedCoupling> coupling = {});
    void apply(const std::vector<cplx>& x, std::vector<cplx>& y) const;
    void precondition(const std::vector<cplx>& x, std::vector<cplx>& y) const;   // 2 (1 + J_G)^{-1} je Element
    void apply_J(const std::vector<cplx>& x, std::vector<cplx>& y) const;
    std::size_t size() const { return 24 * JG_.size(); }
private:
    std::vector<Region> R_;
    std::vector<std::vector<cplx>> JG_, P_;
    std::vector<CurvedCoupling> C_;                // Kopplung benachbarter Elemente in J_eff (duenne Schichten, v0.73)
};

class CurvedLayeredScatteringProblem {
public:
    // near_cache (v0.82): statische Nahanteile je Gebietsrand aus dem Zwischenspeicher (Spektren: denselben an jede Wellenlaenge);
    // ohne einen eigenen, der beide Helizitaeten chiraler Gebiete teilt
    CurvedLayeredScatteringProblem(const CurvedLayeredGeometry& g, real omega, HMatrixParams hp = curved_hmatrix_params(), EntryParams ep = {},
                                   CurvedNearParams np = curved_layered_near_params(), std::shared_ptr<CurvedNearCache> near_cache = nullptr);
    LayeredResult solve_plane_wave(const Vec3& d, const CVec3& p, const SolveOptions& o = {}) const;
    // beliebige Anregung (v0.65): be = Spur des einfallenden Feldes auf exterior_mesh() (z. B. project_incident_curved);
    // r.h = Aussenspuren aller Flaechen wie bei solve_plane_wave, sigma_ext und forward bleiben 0
    LayeredResult solve_rhs(const std::vector<cplx>& be, const SolveOptions& o = {}) const;
    // Aussenraum (v0.65): Rand des Aussenraums (die aeusseren Flaechen aller Koerper, nach aussen orientiert, in eigener
    // Nummerierung) und die Gesamtspur darauf. Damit arbeiten exterior_near_field_curved, make_near_field_eval_curved,
    // make_plane_wave_eval_curved und die Kraftfunktionen wie beim homogenen Koerper; das Feld im Aussenraum haengt nur von
    // dieser Spur ab. Punkte innerhalb der aeusseren Flaechen (auch in den Schichten) werden als innen markiert.
    const QuadraticMesh& exterior_mesh() const { return *region_mesh_[0]; }
    std::vector<cplx> exterior_trace(const std::vector<cplx>& h) const;
    const Medium& exterior_medium() const { return g_.region_medium[0]; }
    // Gesamtfeld an beliebigen Punkten, auch in Kernen und Schichten (v0.66). Jeder Punkt wird dem Gebiet zugeordnet, in dem er
    // liegt (innerste umschliessende Flaeche, Windungszahl am Sehnennetz); das Feld eines inneren Gebiets R ist die
    // Cauchy-Darstellung aus den Spuren auf seinem Rand mit dem Medium von R (chiral je Helizitaet mit k_pm):
    //   F(x) = sum_s int_s Phi_kR(x - y) nu(y) u_s(y) dS,   nu = n an Flaechen in R (u = h), nu = -n an Flaechen um R (u = J_G h);
    // im Aussenraum wie exterior_near_field_curved mit dem einfallenden Feld (be = dessen Spur auf exterior_mesh()). inside ist
    // immer false; too_close markiert Punkte naeher als 2 % der Elementgroesse oder als die Woelbung an irgendeiner Flaeche
    // (dort ist auch die Zuordnung zum Gebiet unsicher). enhancement und chirality beziehen sich auf das einfallende Feld.
    // region: Gebiet je Punkt (0 = Aussenraum). H-Matrix je Gebiet ab opt.hmatrix_min_points Punkten.
    std::vector<NearFieldPoint> near_field(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                           const std::vector<Vec3>& pts, const NearFieldOptions& opt = curved_near_field_options(),
                                           std::vector<int>* region = nullptr) const;
    // ebene Welle (d, p) wie solve_plane_wave
    std::vector<NearFieldPoint> near_field(const std::vector<cplx>& h, const Vec3& d, const CVec3& p, const std::vector<Vec3>& pts,
                                           const NearFieldOptions& opt = curved_near_field_options(), std::vector<int>* region = nullptr) const;
    // Cauchy-Darstellung des inneren Gebiets r >= 1 an beliebigen Punkten (Multivektor F = sqrt(eps) E + I sqrt(mu) H): in r das
    // Feld, ausserhalb von r null bis auf den Diskretisierungsfehler (Nullfeld; Pruefung von Spuren und Vorzeichen)
    std::vector<Multivector> region_representation(int r, const std::vector<cplx>& h, const std::vector<Vec3>& pts,
                                                   const NearFieldOptions& opt = curved_near_field_options()) const;
    // Gebiet je Punkt (innerste umschliessende Flaeche am Sehnennetz; 0 = Aussenraum)
    std::vector<int> locate(const std::vector<Vec3>& pts) const;

    // Dipol als Quelle in einem beliebigen Gebiet (v0.67; chirale Gebiete seit v0.69 mit chiral_dipole_field): in einer Schicht,
    // im Kern oder im Aussenraum (elektrisch p, optional magnetisch md wie dipole_field). Das Feld im Quellgebiet R0 ist Dipolfeld (Medium von R0) plus ein in R0
    // quellfreies Feld; die Projektion von R0 laesst den Anteil des Dipols unveraendert, die rechte Seite ist daher die Spur des
    // Dipolfeldes auf dem Rand von R0 (adaptiv projiziert, project_point_source_curved), an jeder Flaeche die Spur auf der Seite
    // von R0. Andere Gebiete sind quellfrei. Fuer den Aussenraum ist das die bisherige Anregung.
    // dipole_rhs: rechte Seite aller Flaechen (24 N); region: Quellgebiet
    std::vector<cplx> dipole_rhs(const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int* region = nullptr) const;
    LayeredResult solve_dipole(const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, const SolveOptions& o = {}) const;
    // Zerfallsraten relativ zum freien Dipol im Medium des Quellgebiets: gesamt aus dem Streufeld am Dipolort (Darstellung von R0
    // aus der Spur minus Dipolspur), strahlend aus dem Fernfeld im Aussenraum, P_rad = sqrt(eps_a)/2 int |E_inf|^2 dOmega (Dipol
    // im Aussenraum: Dipol + Streufeld), bezogen auf P_0 = omega/2 free_dipole_im in R0 (achiral omega k^3 (|p|^2/eps +
    // |m|^2/mu)/(12 pi)); nicht strahlend = Absorption = gesamt - strahlend. distance/too_close bezogen auf den Rand von R0.
    // g_lum frei im chiralen Quellgebiet aus den Leistungen je Helizitaet (free_dipole_im). Chiraler Aussenraum (v0.70): je
    // Helizitaetskanal mit k_pm, Streufeld und freier Dipol im selben Kanal, Leistungen addiert (orthogonale Helizitaeten).
    DipoleRates dipole_rates(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int ntheta = 40) const;
    // Gesamtfeld bei Dipolanregung an beliebigen Punkten (wie near_field; enhancement = |E|^2)
    std::vector<NearFieldPoint> dipole_near_field(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md,
                                                  const std::vector<Vec3>& pts, const NearFieldOptions& opt = curved_near_field_options(),
                                                  std::vector<int>* region = nullptr) const;
    // Kraefte bei beliebiger Anregung (v0.71). Feldauswerter fuer force_on_sphere, force_on_offset (Koerper: exterior_mesh().flat)
    // und fields_with_gradients; sie halten Kopien von h und b und einen Verweis auf das Problem (muss leben). Im chiralen
    // Aussenraum rechnen die Kraftfunktionen mit dem Minkowski-Tensor (v0.36).
    NearFieldEval field_evaluator(const std::vector<cplx>& h, const std::vector<cplx>& b, std::shared_ptr<const IncidentField> inc, int src,
                                  const NearFieldOptions& opt = curved_near_field_options()) const;
    NearFieldEval plane_wave_evaluator(const std::vector<cplx>& h, const Vec3& d, const CVec3& p,
                                       const NearFieldOptions& opt = curved_near_field_options()) const;
    NearFieldEval dipole_field_evaluator(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{},
                                         const NearFieldOptions& opt = curved_near_field_options()) const;
    // Kraft auf den Emitter (nur Streufeld, wie emitter_force der ebenen Elemente):
    //   F_em = 1/2 Re[sum p_j grad E_s,j* + sum m_j grad H_s,j*] - Pi_frei,
    // Gradienten aus zentralen Differenzen mit Schritt delta. Der Wechselwirkungsteil gilt auch im chiralen Medium (v0.72): die
    // Kraft auf die Quellen ist 1/2 Re[rho E* + J x B*] bzw. 1/2 Re[rho_m H* - M x D*], und mit curl E = i omega B, curl H =
    // -i omega D (gueltig fuer jedes Medium) folgt 1/2 Re grad(p.E_s*) + 1/2 Re grad(m.H_s*). Pi_frei: achiral
    // (omega k^3/(12 pi)) Re(p x m*), chiral free_dipole_recoil (geprueft gegen den Minkowski-Tensor, test_dipole).
    Vec3 emitter_force(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, real delta = 1e-3) const;
    // abgestrahlter Impuls im Aussenraum: je Helizitaetskanal (k_s/omega) sqrt(eps/mu)/2 int |E_inf|^2 x dOmega (achiral ein Kanal),
    // Dipol im Aussenraum mit seinem freien Feld. Impulserhaltung: F_Koerper + F_em + Pi = 0 (Emitter im Aussenraum).
    Vec3 radiated_momentum(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int ntheta = 32) const;
    // allgemein (v0.67): Quelle inc im Gebiet src mit der rechten Seite b aller Flaechen (24 N); im Quellgebiet kommt inc dazu und
    // b wird von der Spur auf dessen Seite abgezogen. near_field(h, be, inc, ...) ist der Fall src = 0.
    LayeredResult solve_full(const std::vector<cplx>& b, const SolveOptions& o = {}) const;
    std::vector<NearFieldPoint> near_field_source(const std::vector<cplx>& h, const std::vector<cplx>& b, const IncidentField& inc, int src,
                                                  const std::vector<Vec3>& pts, const NearFieldOptions& opt = curved_near_field_options(),
                                                  std::vector<int>* region = nullptr) const;
    const QuadraticMesh& mesh() const { return all_; }                 // alle Flaechen (globale Nummerierung)
    std::size_t surface_begin(std::size_t s) const { return begin_[s]; }
    const CurvedLayeredTransmissionOperator& T() const { return *T_; }
    std::size_t unknowns() const { return T_->size(); }
    double hmatrix_bytes() const;
    double near_seconds() const;
private:
    CurvedLayeredGeometry g_;
    real omega_;
    QuadraticMesh all_;
    std::vector<std::size_t> begin_;
    std::vector<std::unique_ptr<QuadraticMesh>> region_mesh_;
    std::vector<std::unique_ptr<CurvedKernelEntries>> ents_;
    std::vector<std::unique_ptr<CurvedHMatrix>> hms_;
    std::vector<std::unique_ptr<CurvedCauchyOperator>> cops_;
    std::vector<std::unique_ptr<ChiralCauchyOperator>> chops_;
    std::unique_ptr<CurvedLayeredTransmissionOperator> T_;
    std::vector<std::size_t> ext_el_;           // globale Elemente am Aussenraum (in der Reihenfolge von region_mesh_[0])
    std::vector<int> region_pos_;               // Gebiet -> Index in region_mesh_ (-1: unbenutzt)
    std::vector<std::vector<std::size_t>> region_el_;   // je region_mesh_: globaler Elementindex je lokalem Element
    std::vector<std::vector<char>> region_inner_;       // je region_mesh_: 1, wenn das Gebiet innen an der Flaeche liegt
    // Darstellung des Gebiets r (auch 0) mit den Spuren auf seiner Seite, optional minus sub (24 N)
    std::vector<Multivector> region_rep(int r, const std::vector<cplx>& h, const std::vector<cplx>* sub, const std::vector<Vec3>& pts,
                                        const NearFieldOptions& opt) const;
};

}  // namespace cbem
