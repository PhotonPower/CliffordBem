#pragma once
// Beschichtete Koerper als Zweitor auf gekruemmten (quadratischen) Elementen (v0.76), Gegenstueck zu TwoPortLayerProblem.
//
// Flaechen Gamma_0 (Kern) ... Gamma_L (aussen) gleicher Topologie (Element t von Gamma_l liegt ueber Element t von Gamma_0;
// gleiche Parameter (u, v) entsprechen sich). Unbekannt: Aussenspur X_L auf Gamma_L (Medium aussen), fuer 0 <= l < L die
// Spur X_l im Medium m_{l+1} auf Gamma_l (X_0: Spur auf der Schichtseite der Kernflaeche, Kernspur v = J_G X_0); je 24
// Koeffizienten pro Element in der jeweils eigenen psi-Basis. Wie bei T_1 steht die Galerkin-Projektion J_G vor E_1 (nicht
// ihre Inverse): Fuer d -> 0 und eine Schicht aus dem Aussenmedium wird Zeile I genau T_1 auf zwei Flaechen (mit der
// Inversen wich die neutrale Schicht an Gold um 8e-4 statt 3e-5 ab). E_2 wirkt nur auf Gamma_L, E_1 nur auf Gamma_0: zwei
// H-Matrizen, keine Nahquadratur zwischen dicht liegenden Flaechen (der teure Teil der exakten Formulierung bei duennen
// Schichten).
//
//   Zeile I (Basis von Gamma_L):  1/2 (1 + E_2) X_L + 1/2 T_{0->L} (1 - E_1) J_G X_0 = b   (J_G auf Gamma_0, m_1 -> m_0)
//   Zeile l (Basis von Gamma_{l-1}):  u_top - u_bot - g_l(B_l^2) B_l (u_top + u_bot) = 0,
//     u_top = T_{l->l-1} J_G X_l (J_G auf Gamma_l, m_{l+1} -> m_l),  u_bot = X_{l-1}.
// T_{a->b} = S_b^{-T} S_a^T bildet Koeffizienten einer Funktion von der Basis auf Gamma_a in die auf Gamma_b ab (gleiche
// Parameter, Galerkin-Projektion; fuer gleiche Flaechen die Identitaet).
//
// Zweitor-Beziehung wie im ebenen Fall: u_top = exp(d B) u_bot mit dem Erzeuger d_nu F = B F, in der stabilen Form
//   u_top - u_bot = tanh(d B / 2)(u_top + u_bot),  tanh(d B / 2) = g(B^2) B,  g(s) = sum_m (4/d) / (s + sigma_m),
// sigma_m = ((2m+1) pi / d)^2. Anders als bei den ebenen Elementen (s = -K^2 - Delta_G mit eigenem Laplace-Operator) wird
// s = B_G^2 aus derselben Galerkin-Matrix gebildet, die auch B darstellt: auf gekruemmten Flaechen gilt B^2 = -K^2 - Delta
// nicht exakt, und tanh(d B_G / 2) bleibt die konsistente Funktion eines einzigen Operators. Einige Pole mit duennbesetzten
// Resolventen (B_G^2 + sigma_m)^{-1} (GMRES, Jacobi je Element), Rest linear in s.
//
// B_G: Galerkin-Projektion von B = n (iK - D^(nu)) auf der unteren Flaeche der Schicht, gemittelt ueber die Schicht 0 <= nu <= d
// (3 Gauss-Punkte; erster Magnus-Term, seit v0.80; v0.76 nahm die Mitte nu = d/2): D^(nu) = sum t^j(nu) d_j mit der dualen Basis der
// Tangenten X_i + nu n_i, also (1 + nu S)^{-1} D, exakt in nu aus der quadratischen Geometrie (die Entwicklung D - nu D_S der ebenen
// Elemente liess bei d = 0,2 einen Fehler von 0,16 % statt 0,06 %; das Mittel statt der Mitte halbiert den Fehler der ungeteilten
// Schicht: d = 0,2 +0,17 % statt +0,29 %, d = 0,3 +0,49 % statt +0,91 %). Kantenterme der zentralen Flussform (Kantenmittel der Nachbarspuren, wie
// curved_thin_layer_blocks v0.73):  int psi_a n D z = gebrochen + 1/2 sum_Kanten oint psi_a n W nu_K (z_Nachbar - z_eigen) ds,
// W = (1 + nu S)^{-1}. Genauigkeit: stark (Koeffizienten) O(h), in der Galerkin-Form <G, B_G F> O(h^4) (test_curved_twoport).
// Fuer d -> 0 ist g B -> d/2 B: die Duennschicht-Naeherung erster Ordnung in Trapezform. Chirale Schichten, Kerne und
// Aussenmedien ueber K = k+ P+ + k- P- (zentral). Unterteilung dicker Schichten wie TwoPortOptions::split (groesste
// Hauptkruemmung der Kernflaeche), Zwischenflaechen durch lineare Interpolation aller Knoten; der verbleibende Fehler der
// Mittelpunktsregel waechst mit d^3 je Teilschicht (Glas d = 0,2 ungeteilt +0,29 %, zwei Teilschichten +0,06 %).
//
// Vorkonditionierung (v0.80): lokaler Teil je Element (E = 0, g = 0) exakt invertiert, durch Einsetzen entlang der Schichtkette
// (X_l = (T J_G)^{-1} (r_l + X_{l-1})) und eine 24 x 24-Inverse fuer Zeile I; darum (TwoPortOptions::precond_steps, automatisch bei
// d rho(B_G) / 2 > 0,5) einige innere GMRES-Schritte auf dem System ohne E_1, E_2, in dem tanh(d B / 2) als Chebyshev-Polynom in
// B_G auf [-rho, rho] steht (Fehler < 1e-2, keine Resolventen), aussen flexibles GMRES. Die Mehriterationen des Zweitors kommen
// ganz aus der tanh-Kopplung, die der lokale Teil nicht kennt: mit der exakten Inversen des Systems ohne E fallen sie bei d = 0,2
// von 82 auf 26 (Toleranz 1e-6, 320 Elemente). Gemessen (Operationen gezaehlt, Kosten je Operation gemessen; 720 Elemente):
// d = 0,2 96 -> 40 Iterationen, Kosten -34 % (Toleranz 1e-10: -38 %); d = 0,05 -8 %. Die Taylor-Form d/2 B - d^3/24 B^3 statt
// des Polynoms versagt, sobald d rho / 2 > 1,4 (720 Elemente, d = 0,2: 187 statt 96 Iterationen); ein lokaler tanh-Block je
// Element half nicht; Block-Jacobi der Resolventen spart kaum Schritte (12,2 -> 11,5).
#include <atomic>
#include <memory>
#include <vector>

#include "cbem/operators/chiral_cauchy_operator.hpp"
#include "cbem/operators/curved_operators.hpp"
#include "cbem/operators/multibody_operator.hpp"
#include "cbem/problems/curved_problem.hpp"
#include "cbem/problems/layered_problem.hpp"
#include "cbem/problems/twoport_layer_problem.hpp"
#include "cbem/sources/curved_near_field.hpp"
#include "cbem/sources/dipole.hpp"
#include "cbem/sources/incident_field.hpp"
#include "cbem/sources/optical_force.hpp"

namespace cbem {

// Ein Koerper: Flaechen Gamma_0 (Kern) ... Gamma_L (aussen) gleicher Topologie, Kernmedium, Schichten von innen nach aussen
struct CurvedTwoPortBody { std::vector<QuadraticMesh> surfaces; Medium core; std::vector<Coating> layers; };

// Galerkin-Matrix des Erzeugers B = n (iK - D + nu D_S) auf einer geschlossenen, konformen gekruemmten Flaeche (24 x 24
// Bloecke als 3 x 3 Multivektoren, Wirkung durch Linksmultiplikation): eigener Block und je Kante der Block zum Nachbarn
struct CurvedDiracOperator {
    std::size_t N = 0;
    std::vector<std::array<Multivector, 9>> self;                   // [3 a + b]
    std::vector<std::array<std::size_t, 3>> nb;                     // Nachbar je Kante
    std::vector<std::array<std::array<Multivector, 9>, 3>> cpl;     // Kopplung zum Nachbarn je Kante
    std::vector<cplx> diag2;                                        // Skalaranteil von (B^2)_tt, gemittelt (Jacobi)
    void apply(const std::vector<cplx>& x, std::vector<cplx>& y) const;    // y = B x (24 N)
};
// Zahl der Anwendungen aller CurvedDiracOperator (Kostenzaehler fuer Messungen; rechnerunabhaengig)
std::atomic<long>& curved_dirac_apply_count();
// iK: zentraler Multivektor i (k+ P+ + k- P-); nu: Abstand der Auswertung von der Flaeche (Kruemmungsterm), S: psi-Matrizen
CurvedDiracOperator curved_dirac_operator(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const Multivector& iK, real nu);
// gemittelt ueber [nu_lo, nu_hi] (3 Gauss-Punkte): das Mittel des Erzeugers ueber die Schicht (erster Magnus-Term)
CurvedDiracOperator curved_dirac_operator(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const Multivector& iK, real nu_lo,
                                          real nu_hi);

class CurvedTwoPortProblem {
public:
    // ein Koerper, Schichtflaechen als Parallelflaechen der Kernflaeche (offset_surface, kumulative Dicken)
    // near_cache (v0.82): statische Nahanteile der Aussen- und Kernflaechen aus dem Zwischenspeicher (Spektren)
    CurvedTwoPortProblem(const QuadraticMesh& core_surface, const Medium& core, const std::vector<Coating>& layers, real omega,
                         Medium outer = {}, HMatrixParams hp = curved_hmatrix_params(), EntryParams ep = {}, CurvedNearParams np = {},
                         TwoPortOptions opt = {}, std::shared_ptr<CurvedNearCache> near_cache = nullptr);
    // mehrere Koerper mit eigenen Flaechen (z. B. konzentrische quadratic_icosphere): E_2 auf der Vereinigung der
    // Aussenflaechen, E_1 blockdiagonal; Unbekannte [X_L aller Koerper | v aller Koerper | Zwischenspuren je Koerper]
    CurvedTwoPortProblem(const std::vector<CurvedTwoPortBody>& bodies, real omega, Medium outer = {},
                         HMatrixParams hp = curved_hmatrix_params(), EntryParams ep = {}, CurvedNearParams np = {}, TwoPortOptions opt = {},
                         std::shared_ptr<CurvedNearCache> near_cache = nullptr);
    static std::vector<QuadraticMesh> layer_surfaces(const QuadraticMesh& core_surface, const std::vector<Coating>& layers);
    LayeredResult solve_plane_wave(const Vec3& d, const CVec3& p, const SolveOptions& o = {}) const;
    // beliebige einfallende Spur auf exterior_mesh() (24 N_aussen, z. B. project_incident_curved); r.h: Gesamtvektor
    LayeredResult solve_rhs(const std::vector<cplx>& b_outer, const SolveOptions& o = {}) const;
    // Aussenraum: Vereinigung der Aussenflaechen und Gesamtspur darauf (erste 24 N_aussen Koeffizienten von h); damit
    // arbeiten exterior_near_field_curved, die Feldauswerter und Kraftfunktionen wie beim homogenen Koerper
    const QuadraticMesh& exterior_mesh() const { return outer_all_; }
    std::vector<cplx> exterior_trace(const std::vector<cplx>& h) const { return std::vector<cplx>(h.begin(), h.begin() + 24 * Ntot_); }
    const Medium& exterior_medium() const { return outer_m_; }
    // Felder in Kernen und Schichten (v0.77). Gebiete: 0 Aussenraum, je Koerper b der Kern und die Eingabeschichten von innen
    // nach aussen (Teilschichten der Unterteilung gehoeren zu ihrer Eingabeschicht): Kern = region_base(b), Schicht i =
    // region_base(b) + 1 + i. Das Feld eines inneren Gebiets ist die Cauchy-Darstellung aus den Spuren auf seinem Rand im Medium
    // des Gebiets (chiral je Helizitaet): Kern -n mit J_G X_0 auf Gamma_0; Schicht +n mit der Spur X auf ihrer unteren Flaeche und
    // -n mit J_G X auf ihrer oberen (Medium darueber -> Schicht). Das Zweitor erzwingt die Calderon-Bedingung der Schicht nicht
    // direkt; das Nullfeld der Darstellung ausserhalb der Schicht misst daher auch den Modellfehler. Im Aussenraum wie
    // exterior_near_field_curved. too_close: naeher als 2 % der Elementgroesse oder als die Woelbung an irgendeiner Flaeche
    // (in duennen Schichten fast ueberall: die Darstellung braucht Abstand der Groessenordnung h von beiden Flaechen).
    int regions() const { return static_cast<int>(region_medium_.size()); }
    int region_base(std::size_t b = 0) const { return B_[b]->rbase; }
    const Medium& region_medium(int r) const { return region_medium_.at(static_cast<std::size_t>(r)); }
    std::vector<int> locate(const std::vector<Vec3>& pts) const;
    std::vector<Multivector> region_representation(int r, const std::vector<cplx>& h, const std::vector<Vec3>& pts,
                                                   const NearFieldOptions& opt = curved_near_field_options()) const;
    // be: Spur des einfallenden Feldes auf exterior_mesh(); region: Gebiet je Punkt
    std::vector<NearFieldPoint> near_field(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                           const std::vector<Vec3>& pts, const NearFieldOptions& opt = curved_near_field_options(),
                                           std::vector<int>* region = nullptr) const;
    std::vector<NearFieldPoint> near_field(const std::vector<cplx>& h, const Vec3& d, const CVec3& p, const std::vector<Vec3>& pts,
                                           const NearFieldOptions& opt = curved_near_field_options(), std::vector<int>* region = nullptr) const;
    // Dipole (v0.78): elektrisch p, optional magnetisch md (dipole_field, chiral chiral_dipole_field) im Aussenraum oder im Kern.
    // Gesamtfeld im Quellgebiet = freies Dipolfeld (Medium des Gebiets) + quellfreies Feld. Aussen: Dipolspur auf den
    // Aussenflaechen (Zeile I); Kern: 1/2 (1 - E_1) f = f, Zeile I erhaelt T_{0->L} f. Die Dipolspuren gehen nur ueber die
    // Integraloperatoren E_1, E_2 ein. Raten wie CurvedLayeredScatteringProblem (curved_dipole_rates): gesamt aus dem Streufeld am
    // Dipolort (Darstellung des Quellgebiets aus Spuren minus Dipolspuren), strahlend aus dem Fernfeld.
    // Dipole in einer Schicht werden abgelehnt (std::invalid_argument): Die Zweitor-Zeile wendet tanh(d B_G / 2) auf die Spuren an
    // beiden Schichtflaechen an, und die sind am Dipol spitz; der Differentialoperator B_G (in Koeffizienten O(h)) gibt Anteile feiner
    // als das Netz falsch wieder. Gemessen (neutrale Wasserschale 1 ... 1,4 um Gold, Dipol bei 1,3, 2 x 720): radial gesamt -5,2 %,
    // strahlend +3,0 %, tangential +55 % / -15 % gegen Mie (exakte Formulierung +0,45 % / +0,1 %, +4,3 % / -0,7 %). Aus demselben Grund
    // muss ein Dipol aussen bzw. im Kern mindestens etwa eine Elementgroesse von der Aussen- bzw. Kernflaeche entfernt sein (deren
    // Gesamtspur geht ebenfalls durch B_G): Goldkern mit Wasserschicht bis 1,05, 720 Elemente (h etwa 0,2), Dipol bei 1,3 radial
    // +0,69 % (exakt +0,38 %), bei 1,15 +79 % (exakt +10 %). dipole_rates setzt too_close deshalb schon unter der mittleren
    // Elementgroesse (bei den anderen Klassen unter 2 % davon).
    std::vector<cplx> dipole_rhs(const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int* region = nullptr) const;
    LayeredResult solve_dipole(const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, const SolveOptions& o = {}) const;
    LayeredResult solve_full(const std::vector<cplx>& b, const SolveOptions& o = {}) const;    // beliebige rechte Seite (unknowns())
    DipoleRates dipole_rates(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int ntheta = 40) const;
    std::vector<NearFieldPoint> dipole_near_field(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md,
                                                  const std::vector<Vec3>& pts, const NearFieldOptions& opt = curved_near_field_options(),
                                                  std::vector<int>* region = nullptr) const;
    // Kraefte (v0.79), wie CurvedLayeredScatteringProblem (v0.71/v0.72): Feldauswerter fuer force_on_sphere, force_on_offset und
    // fields_with_gradients (Gesamtfeld ueberall; Kopien von h und den Quellspuren, Verweis auf das Problem, das leben muss);
    // field_evaluator fuer ein einfallendes Feld im Aussenraum (be: dessen Spur auf exterior_mesh()). emitter_force: Kraft auf
    // einen Dipol aussen oder im Kern aus dem Streufeld (zentrale Differenzen mit Schritt delta) minus Rueckstoss;
    // radiated_momentum: abgestrahlter Impuls je Helizitaetskanal. Impulsbilanz F_Koerper + F_em + Pi = 0 (Dipol aussen).
    NearFieldEval field_evaluator(const std::vector<cplx>& h, const std::vector<cplx>& be, std::shared_ptr<const IncidentField> inc,
                                  const NearFieldOptions& opt = curved_near_field_options()) const;
    NearFieldEval plane_wave_evaluator(const std::vector<cplx>& h, const Vec3& d, const CVec3& p,
                                       const NearFieldOptions& opt = curved_near_field_options()) const;
    NearFieldEval dipole_field_evaluator(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{},
                                         const NearFieldOptions& opt = curved_near_field_options()) const;
    Vec3 emitter_force(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, real delta = 1e-3) const;
    Vec3 radiated_momentum(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md = CVec3{}, int ntheta = 32) const;
    void apply(const std::vector<cplx>& x, std::vector<cplx>& y) const;
    void precondition(const std::vector<cplx>& x, std::vector<cplx>& y) const;
    void apply_local(const std::vector<cplx>& x, std::vector<cplx>& y) const;   // wie apply mit E_1 = E_2 = 0 (Untersuchung)
    std::size_t size() const { return size_; }
    std::size_t bodies() const { return B_.size(); }
    std::size_t layers(std::size_t b = 0) const { return B_[b]->L; }            // nach der Unterteilung
    std::size_t input_layers(std::size_t b = 0) const { return B_[b]->L_in; }
    int poles(std::size_t l = 0, std::size_t b = 0) const { return B_[b]->lay[l].M; }
    real spectral_radius(std::size_t l = 0, std::size_t b = 0) const { return std::sqrt(B_[b]->lay[l].smax); }   // von B_G (Schaetzung)
    double mean_inner_iterations() const { return inner_calls_ ? double(inner_its_) / inner_calls_ : 0.0; }
    int precond_steps() const { return precond_steps_; }              // innere Schritte des Vorkonditionierers (0: nur lokal)
    double hmatrix_bytes() const;
private:
    struct Layer {
        Medium m; real d = 0; real smax = 0;
        int M = 0; std::vector<real> sigma; real tail0 = 0, tail1 = 0;
        CurvedDiracOperator B;                       // auf der unteren Flaeche Gamma_{l-1}
        std::vector<real> cheb; real rho_c = 1;      // Chebyshev-Naeherung von tanh(d B / 2) auf [-rho_c, rho_c] (Vorkonditionierer)
        std::vector<std::vector<cplx>> TJtop;        // T_{l->l-1} J_G(Gamma_l: m_{l+1} -> m_l), 24 x 24 je Element
        std::vector<std::vector<cplx>> invTJ;        // Inverse (Vorkonditionierer)
    };
    struct Body {
        std::vector<QuadraticMesh> S; Medium core; std::vector<Layer> lay;
        std::vector<std::vector<std::array<real, 9>>> psi;          // psi-Matrizen je Flaeche
        std::vector<std::array<real, 9>> T0L;                       // T_{0->L} je Element
        std::vector<std::vector<cplx>> Jc;                          // J_G auf Gamma_0 (m_1 -> m_0): Kernspur v = J_c X_0
        std::vector<std::vector<cplx>> Sinv;                        // Vorkonditionierer Zeile I (24 x 24)
        std::size_t N = 0, L = 0, L_in = 0, pre = 0;
        std::vector<std::size_t> in_lo, in_hi;                     // je Eingabeschicht untere / obere Flaeche (nach Unterteilung)
        std::vector<std::size_t> sub2in;                            // Teilschicht j (1..L) -> Eingabeschicht (Index j)
        int rbase = 1;                                              // Gebiet des Kerns
        std::size_t offXL = 0, offV = 0; std::vector<std::size_t> offInt;
        std::size_t pos(std::size_t j) const { return j == L ? offXL : j == 0 ? offV : offInt[j - 1]; }
        std::size_t row(std::size_t l) const { return l == 0 ? offXL : l == 1 ? offV : offInt[l - 2]; }
    };
    struct Where { int region = 0; std::size_t body = 0, sub = 0; };   // sub: 0 Kern, j Teilschicht j
    Where where(const Vec3& x) const;
    Where dipole_where(const Vec3& r0) const;                           // wirft bei Dipol in einer Schicht
    void region_data(int r, const std::vector<cplx>& h, QuadraticMesh& rm, std::vector<cplx>& w, std::vector<real>& sg) const;
    std::vector<Multivector> rep_field(const QuadraticMesh& rm, const std::vector<cplx>& w, const Medium& md, const std::vector<Vec3>& pts,
                                       const NearFieldOptions& opt) const;
    std::vector<NearFieldPoint> near_field_impl(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc, int src,
                                                const std::vector<cplx>* fsrc, const std::vector<Vec3>& pts, const NearFieldOptions& opt,
                                                std::vector<int>* region) const;
    NearFieldEval make_eval(const std::vector<cplx>& h, std::vector<cplx> be, std::shared_ptr<const IncidentField> inc, int src,
                            std::vector<cplx> fsrc, const NearFieldOptions& opt) const;
    void dipole_traces(const Vec3& r0, const IncidentField& F, const Medium& m, int src, std::vector<cplx>& be, std::vector<cplx>& fsrc) const;
    void build(std::vector<CurvedTwoPortBody> bodies, HMatrixParams hp, EntryParams ep, CurvedNearParams np, std::shared_ptr<CurvedNearCache> cache);
    void setup_body(Body& Bd);
    void apply_g(const Layer& Ly, const std::vector<cplx>& w, std::vector<cplx>& gw) const;
    void apply_g(const Layer& Ly, const std::vector<cplx>& w, std::vector<cplx>& gw, real tol) const;
    void apply_impl(const std::vector<cplx>& x, std::vector<cplx>& y, bool withE, bool approx_tanh) const;
    void apply_tanh_cheb(const Layer& Ly, const std::vector<cplx>& z, std::vector<cplx>& y) const;
    void resolvent(const CurvedDiracOperator& B, const std::vector<cplx>& b, real sigma, std::vector<cplx>& x, real tol) const;
    std::vector<std::unique_ptr<Body>> B_;
    std::size_t Ntot_ = 0, size_ = 0;
    Medium outer_m_;
    std::vector<Medium> region_medium_;
    real omega_;
    TwoPortOptions opt_;
    QuadraticMesh outer_all_;
    std::vector<std::unique_ptr<CurvedKernelEntries>> ents_;
    std::vector<std::unique_ptr<CurvedHMatrix>> hms_;
    std::vector<std::unique_ptr<CurvedCauchyOperator>> cops_;
    std::vector<std::unique_ptr<ChiralCauchyOperator>> chops_;
    std::unique_ptr<BlockDiagonalOperator> E1bd_;
    const BoundaryOperator* E1_ = nullptr;
    const BoundaryOperator* E2_ = nullptr;
    mutable long inner_its_ = 0, inner_calls_ = 0;
    mutable real cur_inner_tol_ = 1e-10;                // Toleranz der Resolventen in der laufenden Loesung
    int precond_steps_ = 0;
};

}  // namespace cbem
