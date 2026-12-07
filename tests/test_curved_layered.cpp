// Geschichtete Koerper auf gekruemmten Elementen (v0.62): Parallelflaeche quadratischer Netze, Rueckfuehrung auf
// CurvedScatteringProblem ohne Schicht (ein und zwei Koerper), Goldkern mit Glasschale (dick, duenn, Doppelschale) gegen
// Aden-Kerker (tools/mie_coated.py), optisches Theorem, chirale Schale gegen tools/mie_chiral_layered.py und
// Spiegelsymmetrie, Nahquadratur ueber eine duenne Schicht und im Nahfeld gegen eine verschaerfte Referenz (v0.63), Nahfeld
// und Kraefte im Aussenraum gegen Mie fuer geschichtete Kugeln (tools/mie_nearfield.py, tools/mie_force.py; v0.65), Felder in
// Kernen und Schichten: homogene Kugel innen gegen Mie, Stetigkeit an den Grenzflaechen, Nullfeld (v0.66), Dipole in Schichten,
// im Kern und aussen: gegen tools/mie_dipole.py, neutrale Schale, verlustfreie Kugel, Reziprozitaet (v0.67), Dipol in einer
// chiralen Schale: Energiebilanz, Grenzfall chi -> 0, Symmetrie in chi, Helizitaetsbezeichnung, Reziprozitaet (v0.69), Raten
// im chiralen Aussenraum: unsichtbare Kugel, verlustfreie Kugel, Symmetrie, Grenzfall, Reziprozitaet (v0.70), Kraefte bei
// beliebiger Anregung: Feldauswerter, Impulsbilanz mit Emitterkraft und abgestrahltem Impuls (v0.71), auch im chiralen
// Medium (v0.72); duenne Schichten erster Ordnung gegen Aden-Kerker (v0.73), auch chiral (v0.75).
#include <cmath>
#include <cstdio>

#include "check.hpp"
#include "cbem/problems/curved_layered_problem.hpp"
#include "cbem/problems/curved_problem.hpp"
#include "cbem/sources/curved_near_field.hpp"
#include "cbem/sources/fields.hpp"

using namespace cbem;

int main() {
    const real om = 0.5;
    const Medium gold{cplx(-11, 1.2)}, glass{2.25}, vac{};
    const Vec3 d(0, 0, 1); const CVec3 px{1.0, 0.0, 0.0};
    SolveOptions so; so.tol = 1e-10;
    const QuadraticMesh q4 = quadratic_icosphere(4);
    // 1. Parallelflaeche: Kugel -> Radius 1 + d (Knoten), zu grosser Versatz nach innen wirft
    {
        const real off = 0.1;
        const QuadraticMesh o = offset_surface(q4, off);
        real e = 0;
        for (const Vec3& p : o.flat.P) e = std::max(e, std::abs(norm(p) - 1 - off));
        for (const auto& M : o.mid) for (const Vec3& p : M) e = std::max(e, std::abs(norm(p) - 1 - off));
        std::printf("  Parallelflaeche (d = 0,1): groesster Radiusfehler der Knoten %.1e\n", e);
        CHECK(e < 1e-4 * off, "Parallelflaeche der Kugel: Radiusfehler %.1e", e);
        bool thrown = false;
        try { offset_surface(q4, -1.2); } catch (const std::exception&) { thrown = true; }
        CHECK(thrown, "zu grosser Versatz nach innen nicht erkannt");
    }
    // 2. ohne Schicht wie CurvedScatteringProblem (ein und zwei Koerper; gleiche Nahquadratur)
    {
        CurvedLayeredGeometry g; add_body(g, q4, gold);
        CurvedLayeredScatteringProblem L(g, om, curved_hmatrix_params(), EntryParams{}, CurvedNearParams{});
        CurvedScatteringProblem C({q4}, {gold}, om);
        const auto a = L.solve_plane_wave(d, px, so); const auto b = C.solve_plane_wave(d, px, so);
        std::printf("  ein Koerper: sigma %.12f / %.12f\n", a.sigma_ext, b.sigma_ext);
        CHECK(std::abs(a.sigma_ext - b.sigma_ext) < 1e-10 * b.sigma_ext && std::abs(a.forward - b.forward) < 1e-10 * std::abs(b.forward),
              "CurvedScatteringProblem nicht reproduziert");
        const QuadraticMesh qa = translated(quadratic_icosphere(3), Vec3(-1.3, 0, 0)), qb = translated(quadratic_icosphere(3), Vec3(1.3, 0, 0));
        CurvedLayeredGeometry g2; add_body(g2, qa, gold); add_body(g2, qb, glass);
        CurvedLayeredScatteringProblem L2(g2, om, curved_hmatrix_params(), EntryParams{}, CurvedNearParams{});
        CurvedScatteringProblem C2({qa, qb}, {gold, glass}, om);
        const auto c = L2.solve_plane_wave(Vec3(1, 0, 1), CVec3{0.0, 1.0, 0.0}, so);
        const auto e = C2.solve_plane_wave(Vec3(1, 0, 1), CVec3{0.0, 1.0, 0.0}, so);
        std::printf("  zwei Koerper: sigma %.12f / %.12f\n", c.sigma_ext, e.sigma_ext);
        CHECK(std::abs(c.sigma_ext - e.sigma_ext) < 1e-10 * e.sigma_ext, "Mehrkoerper: %.12f statt %.12f", c.sigma_ext, e.sigma_ext);
    }
    // 3. Goldkern mit Glasschale gegen Aden-Kerker: dick (bis 1,2), duenn (bis 1,1), Doppelschale (Glas bis 1,1, eps = 4 bis
    //    1,2); Q_ext bezogen auf pi R^2, S(0). Der Imaginaerteil von S(0) ist ungenauer als Q_ext (ohne die Fehlerausloeschung
    //    des optischen Theorems): homogene Goldkugel 1,1e-3 (320 Elemente), 7e-5 (1280)
    {
        struct Case { const char* name; std::vector<real> r; std::vector<Medium> m; real Q; cplx S; real tolQ; };
        for (const Case& c : {Case{"Schale 0,2", {1.2, 1.0}, {glass, gold}, 0.95996079, cplx(0.08639647, -0.30162585), 5e-5},
                              Case{"Schale 0,1", {1.1, 1.0}, {glass, gold}, 0.76475892, cplx(0.05783489, -0.24524718), 5e-4},
                              Case{"Doppelschale", {1.2, 1.1, 1.0}, {Medium{4.0}, glass, gold}, 1.15794913, cplx(0.10421542, -0.32960075), 1e-3}}) {
            std::vector<QuadraticMesh> s; for (real r : c.r) s.push_back(quadratic_icosphere(4, r));
            CurvedLayeredGeometry g; add_layered_body(g, s, c.m);
            CurvedLayeredScatteringProblem P(g, om);
            const auto r = P.solve_plane_wave(d, px, so);
            const real R = c.r[0], Q = r.sigma_ext / (pi * R * R);
            const real eQ = Q / c.Q - 1, eS = std::abs(r.forward - c.S) / std::abs(c.S);
            std::printf("  %-12s: Q_ext %+.2e, S(0) %.2e gegen Aden-Kerker (%d It.)\n", c.name, eQ, eS, r.iterations);
            CHECK(std::abs(eQ) < c.tolQ && eS < 1.5e-3, "%s: Q_ext %.2e, S(0) %.2e", c.name, eQ, eS);
            CHECK(std::abs(4 * pi * r.forward.real() / (om * om) - r.sigma_ext) < 1e-8 * r.sigma_ext, "optisches Theorem: Re S(0) passt nicht zu sigma_ext");
        }
        // beschichteter Koerper ueber die Parallelflaeche (Schale 0,1)
        CurvedLayeredGeometry g; add_coated_body(g, q4, gold, {Coating{0.1, glass}});
        const auto r = CurvedLayeredScatteringProblem(g, om).solve_plane_wave(d, px, so);
        const real eQ = r.sigma_ext / (pi * 1.21) / 0.76475892 - 1;
        std::printf("  add_coated_body (Schale 0,1): Q_ext %+.2e\n", eQ);
        CHECK(std::abs(eQ) < 5e-4, "beschichteter Koerper: Q_ext %.2e", eQ);
    }
    // 4. chirale Glasschale (chi = 0,1) bis 1,2 gegen tools/mie_chiral_layered.py; sigma_s(chi) = sigma_{-s}(-chi)
    {
        const Medium sp{2.25, 1.0, 0.1}, sm{2.25, 1.0, -0.1};
        const real ref[2] = {4.364642220, 4.295021321};
        CurvedLayeredGeometry g; add_layered_body(g, {quadratic_icosphere(4, 1.2), q4}, {sp, gold});
        CurvedLayeredGeometry gm; add_layered_body(gm, {quadratic_icosphere(4, 1.2), q4}, {sm, gold});
        CurvedLayeredScatteringProblem P(g, om), Pm(gm, om);
        const real a = P.solve_plane_wave(d, circular_polarization(d, +1), so).sigma_ext, b = P.solve_plane_wave(d, circular_polarization(d, -1), so).sigma_ext;
        const real c = Pm.solve_plane_wave(d, circular_polarization(d, -1), so).sigma_ext;
        std::printf("  chirale Schale: sigma_+ %+.2e, sigma_- %+.2e gegen Mie, Spiegelsymmetrie %.1e\n", a / ref[0] - 1, b / ref[1] - 1, std::abs(a - c) / a);
        CHECK(std::abs(a / ref[0] - 1) < 1e-4 && std::abs(b / ref[1] - 1) < 1e-4, "chirale Schale weicht von Mie ab");
        // getrennt iterativ geloest: gleich bis auf Loeser- und Rundungsrauschen (Apple clang/arm64 1,4e-8)
        CHECK(std::abs(a - c) < 3e-8 * a, "Spiegelsymmetrie verletzt");
        CHECK(std::abs((a - b) / (ref[0] - ref[1]) - 1) < 0.01, "Zirkulardichroismus der Schale: %.4f statt %.4f", a - b, ref[0] - ref[1]);
    }
    // 5. Nahquadratur gegen eine verschaerfte Referenz (adaptiv, Kriterien 0,6/0,6, Gauss 6 x 6), Fehler je Paar bzw. Punkt
    //    bezogen auf dessen groessten Eintrag: (a) ueber eine Schicht d = 0,02 (d/h = 0,07) mit curved_layered_near_params
    //    (Randabstand, aeusseres Kriterium 3, polare Korrektur), Element 0 der Schale gegen alle nahen Elemente des Kerns;
    //    (b) Nahfeld: point_integrals 0,001 ... 0,3 ueber Mitte, Kanten und Ecke von Element 0, polare Korrektur 10 x 8 (der
    //        groesste adaptive Fehler liegt in Hoehe 0,3, etwa eine Elementgroesse, wo adaptiv ein Blatt genuegt)
    {
        EntryParams ep; ep.cache_near = false;
        CurvedNearParams ref; ref.subtract_outer_ratio = 0.6; ref.correction_ratio = 0.6; ref.outer_rule = 6; ref.correction_rule = 6;
        auto rel = [](const auto& A, const auto& B) {
            real e = 0, s = 0;
            for (std::size_t q = 0; q < A.size(); ++q) for (int c = 0; c < kCurvedComps; ++c) { e = std::max(e, std::abs(A[q][c] - B[q][c])); s = std::max(s, std::abs(B[q][c])); }
            return e / s;
        };
        const QuadraticMesh m = merge_quadratic({quadratic_icosphere(4, 1.02), q4});
        const std::size_t N = q4.size();
        CurvedNearParams rl = ref; rl.adapt_to_boundary = true;
        const CurvedKernelEntries E(m, cplx(0.75), ep, curved_layered_near_params()), R(m, cplx(0.75), ep, rl);
        real ea = 0; int np = 0;
        for (std::size_t j = N; j < 2 * N; ++j) {
            if (!E.is_near(0, j)) continue;
            ++np; ea = std::max(ea, rel(E.lambda_near(0, j), R.lambda_near(0, j)));
        }
        std::printf("  Nahquadratur ueber die Schicht (%d Paare): Fehler je Paar %.1e\n", np, ea);
        CHECK(np > 20 && ea < 3e-6, "Nahquadratur ueber die Schicht: Fehler %.2e", ea);
        CurvedNearParams pol; pol.polar_radial = 10; pol.polar_angular = 8;
        const CurvedKernelEntries Ed(q4, cplx(0.75), ep), Ep(q4, cplx(0.75), ep, pol), Er(q4, cplx(0.75), ep, ref);
        real ed = 0, ep_ = 0, hw = 0; int lw = 0, li = 0;
        for (const std::array<real, 3>& l : {std::array<real, 3>{1.0 / 3, 1.0 / 3, 1.0 / 3}, {0.48, 0.48, 0.04}, {0.495, 0.495, 0.01}, {0.9, 0.05, 0.05}}) {
            for (real h : {0.001, 0.003, 0.01, 0.03, 0.1, 0.3}) {
                const Vec3 x = q4.X(0, l) * (1 + h);
                const auto r = Er.point_integrals(x, 0);
                const real a = rel(Ed.point_integrals(x, 0), r);
                if (a > ed) { ed = a; hw = h; lw = li; }
                ep_ = std::max(ep_, rel(Ep.point_integrals(x, 0), r));
            }
            ++li;
        }
        std::printf("  Nahfeld 0,001 ... 0,3 ueber dem Element: adaptiv %.1e (Punkt %d, Hoehe %.3f), polar 10 x 8 %.1e\n", ed, lw, hw, ep_);
        CHECK(ep_ < 1e-6 && ep_ < ed, "polare Korrektur im Nahfeld: Fehler %.2e (adaptiv %.2e)", ep_, ed);
    }
    // 6. Nahfeld und Kraefte im Aussenraum (v0.65): Goldkern mit Glasschale bis 1,2 in Wasser gegen Mie (320 und 720 Elemente je
    //    Flaeche), Markierung eines Punktes in der Schale, solve_rhs = solve_plane_wave, ohne Schicht und mit zwei Koerpern wie
    //    CurvedScatteringProblem
    {
        const Medium water{1.7689, 1.0, 0.0};
        const CVec3 pc = circular_polarization(d, +1);
        const std::vector<Vec3> pts{Vec3(1.25, 0, 0), Vec3(0, 0, 1.4), Vec3(0.8, 0.64, 0.85), Vec3(2.0, 0, 0), Vec3(1.1, 0, 0)};
        const real e2x[4] = {10.708890581, 0.225969759, 6.190481281, 1.810100861}, cx[4] = {-1.539608781, -0.724236686, -1.310072060, -0.945031970};
        const real Fref = 14.970076233;                                   // tools/mie_force.py, x-Polarisation, |E_0| = 1
        double wn[2] = {0, 0}, wf[2] = {0, 0}, wo[2] = {0, 0};
        int idx = 0;
        for (int n : {4, 6}) {
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(n, 1.2), quadratic_icosphere(n)}, {glass, gold});
            CurvedLayeredScatteringProblem P(g, om);
            const QuadraticMesh& me = P.exterior_mesh();
            CHECK(me.size() == quadratic_icosphere(n).size(), "Rand des Aussenraums: %zu Elemente", me.size());
            const auto r = P.solve_plane_wave(d, pc, so);
            const auto f = exterior_near_field_curved(me, P.exterior_trace(r.h), water, om, d, pc, pts);
            for (int i = 0; i < 4; ++i) {
                wn[idx] = std::max(wn[idx], std::max(std::abs(f[i].enhancement / e2x[i] - 1), std::abs(f[i].chirality / cx[i] - 1)));
                CHECK(!f[i].inside && !f[i].too_close, "Aussenpunkt %d falsch markiert", i);
            }
            CHECK(f[4].inside, "Punkt in der Schale nicht als innen markiert");
            const auto rx = P.solve_plane_wave(d, px, so);
            const std::vector<cplx> hx = P.exterior_trace(rx.h);
            const NearFieldEval nf = make_plane_wave_eval_curved(me, hx, water, om, d, px);
            const Vec3 Fs = force_on_sphere(nf, water, Vec3(0, 0, 0), 1.5), Fo = force_on_offset(nf, water, me.flat, 0.2);
            wf[idx] = std::abs(Fs.z / Fref - 1); wo[idx] = std::abs(Fo.z / Fs.z - 1);
            CHECK(std::abs(Fs.x) + std::abs(Fs.y) < 1e-6 * Fs.z, "Querkraft auf die beschichtete Kugel");
            std::printf("  Nahfeld/Kraft Kern-Schale in Wasser, 2 x %zu Elemente: |E|^2, C %.3f %%, Strahlungsdruck Kugel %+.4f %%, "
                        "Parallelflaeche gegen Kugel %.1e\n", me.size(), 100 * wn[idx], 100 * (Fs.z / Fref - 1), wo[idx]);
            if (n == 4) {                                                // beliebige Anregung: solve_rhs mit der Projektion der ebenen Welle
                const auto be = project_incident_curved(me, PlaneWaveField(water, om, d, px), water);
                const auto rr = P.solve_rhs(be, so);
                double e = 0, nn = 0; for (std::size_t i = 0; i < rr.h.size(); ++i) { e = std::max(e, std::abs(rr.h[i] - rx.h[i])); nn = std::max(nn, std::abs(rx.h[i])); }
                std::printf("  solve_rhs gegen solve_plane_wave: %.1e\n", e / nn);
                CHECK(e < 1e-12 * nn, "solve_rhs weicht von solve_plane_wave ab: %.1e", e / nn);
                bool thrown = false;
                try { P.solve_rhs(std::vector<cplx>(r.h.size()), so); } catch (const std::invalid_argument&) { thrown = true; }
                CHECK(thrown, "solve_rhs: rechte Seite aller Flaechen angenommen");
            }
            ++idx;
        }
        CHECK(wn[0] < 0.01 && wn[1] < 0.003, "Nahfeld der beschichteten Kugel weicht von Mie ab: %.2e / %.2e", wn[0], wn[1]);
        CHECK(wn[0] / wn[1] > 3.0, "Nahfeld konvergiert nicht schneller als O(h^2): Faktor %.2f", wn[0] / wn[1]);
        CHECK(wf[0] < 3e-3 && wf[1] < 6e-4, "Strahlungsdruck der beschichteten Kugel weicht von Mie ab: %.2e / %.2e", wf[0], wf[1]);
        CHECK(wo[0] < 1e-3 && wo[1] < 1e-3, "Kugel und Parallelflaeche stimmen nicht ueberein: %.1e / %.1e", wo[0], wo[1]);
        // ohne Schicht und mit zwei Koerpern: Nahfeld wie CurvedScatteringProblem (gleiche Nahquadratur)
        const QuadraticMesh qa = translated(quadratic_icosphere(3), Vec3(-1.3, 0, 0)), qb = translated(quadratic_icosphere(3), Vec3(1.3, 0, 0));
        CurvedLayeredGeometry g2(water); add_body(g2, qa, gold); add_body(g2, qb, glass);
        CurvedLayeredScatteringProblem L2(g2, om, curved_hmatrix_params(), EntryParams{}, CurvedNearParams{});
        CurvedScatteringProblem C2({qa, qb}, {gold, glass}, om, water);
        const std::vector<Vec3> x2{Vec3(0, 0, 0), Vec3(0, 0.4, 1.3), Vec3(-1.3, 0, 1.1)};
        const auto f2 = exterior_near_field_curved(L2.exterior_mesh(), L2.exterior_trace(L2.solve_plane_wave(d, pc, so).h), water, om, d, pc, x2);
        const auto f3 = exterior_near_field_curved(C2.mesh(), C2.solve_plane_wave(d, pc, so).h, water, om, d, pc, x2);
        double e2 = 0;
        for (int i = 0; i < 3; ++i) e2 = std::max(e2, std::abs(f2[i].enhancement / f3[i].enhancement - 1));
        std::printf("  zwei Koerper ohne Schicht: Nahfeld gegen CurvedScatteringProblem %.1e\n", e2);
        CHECK(e2 < 1e-9, "Nahfeld zweier Koerper weicht von CurvedScatteringProblem ab: %.1e", e2);
    }
    // 7. Felder in Kernen und Schichten (v0.66)
    {
        const Medium water{1.7689, 1.0, 0.0};
        const CVec3 pc = circular_polarization(d, +1);
        // (a) homogene Goldkugel in Wasser innen gegen Mie (tools/mie_nearfield.py, fields_inside), 320 und 720 Elemente
        const std::vector<Vec3> xin{Vec3(0.5, 0, 0), Vec3(0, 0, -0.7), Vec3(0.3, 0.4, 0.6), Vec3(0.85, 0, 0), Vec3(1.4, 0, 0)};
        const real e2i[4] = {0.816140202, 1.184662189, 1.118201859, 1.210835071}, ci[4] = {0.407762819, 0.238200942, 0.710829529, 0.501992467};
        double wi[2] = {0, 0}; int idx = 0;
        for (int n : {4, 6}) {
            CurvedLayeredGeometry g(water); add_body(g, quadratic_icosphere(n), gold);
            CurvedLayeredScatteringProblem P(g, om);
            const auto r = P.solve_plane_wave(d, pc, so);
            std::vector<int> reg;
            const auto f = P.near_field(r.h, d, pc, xin, curved_near_field_options(), &reg);
            for (int i = 0; i < 4; ++i) {
                wi[idx] = std::max(wi[idx], std::max(std::abs(f[i].enhancement / e2i[i] - 1), std::abs(f[i].chirality / ci[i] - 1)));
                CHECK(reg[i] == 1 && !f[i].inside && !f[i].too_close, "Innenpunkt %d: Gebiet %d", i, reg[i]);
            }
            const auto fe = exterior_near_field_curved(P.exterior_mesh(), P.exterior_trace(r.h), water, om, d, pc, {xin[4]});
            CHECK(reg[4] == 0 && f[4].E[0] == fe[0].E[0] && f[4].H[2] == fe[0].H[2], "Aussenpunkt nicht wie exterior_near_field_curved");
            std::printf("  Goldkugel innen gegen Mie, %zu Elemente: |E|^2, C %.3f %%\n", P.exterior_mesh().size(), 100 * wi[idx]);
            ++idx;
        }
        CHECK(wi[0] < 0.01 && wi[1] < 0.003, "Feld in der Goldkugel weicht von Mie ab: %.2e / %.2e", wi[0], wi[1]);
        CHECK(wi[0] / wi[1] > 3.0, "Feld in der Goldkugel konvergiert nicht schneller als O(h^2): Faktor %.2f", wi[0] / wi[1]);
        // (b) Stetigkeit von E_t und H_t an beiden Grenzflaechen (Kern 1, Schale bis 1,2; Glas und chirales Glas, 2 x 720), Werte
        //     aus den Abstaenden delta = 0,02 und 2 delta auf die Flaeche extrapoliert (ohne Extrapolation 2-4e-2). Direkt an der
        //     Flaeche konvergiert das Feld nur wie der lokale Dichtefehler O(h^2) (Goldflaeche 320 -> 720: 8,4e-3 -> 4,3e-3), weiter
        //     weg wie O(h^4); unabhaengig von delta zwischen 0,04 und 0,01. (c) Nullfeld der inneren Gebiete
        const Medium chiral_glass{2.25, 1.0, 0.1};
        const Vec3 dirs[3] = {Vec3(0.48, 0.6, 0.64), Vec3(-0.8, 0.0, 0.6), Vec3(0.0, -1.0, 0.0)};
        for (const Medium& shell : {glass, chiral_glass}) {
            const int n = 6;
            CurvedLayeredGeometry g(water); const auto ids = add_layered_body(g, {quadratic_icosphere(n, 1.2), quadratic_icosphere(n)}, {shell, gold});
            CurvedLayeredScatteringProblem P(g, om);
            const auto r = P.solve_plane_wave(d, pc, so);
            const real del = 0.02;
            double wE = 0, wH = 0;
            for (real R : {1.2, 1.0}) {
                std::vector<Vec3> x;
                for (const Vec3& e : dirs) { const Vec3 u = e / norm(e); for (real s : {-2.0, -1.0, 1.0, 2.0}) x.push_back(u * (R + s * del)); }
                std::vector<int> reg;
                const auto f = P.near_field(r.h, d, pc, x, curved_near_field_options(), &reg);
                for (int j = 0; j < 3; ++j) {
                    const Vec3 u = dirs[j] / norm(dirs[j]);
                    for (const NearFieldPoint* q = &f[4 * j]; q < &f[4 * j] + 4; ++q) CHECK(!q->too_close, "Stetigkeitspunkt zu nah markiert");
                    CHECK(reg[4 * j] != reg[4 * j + 3], "Punkte beiderseits der Flaeche im selben Gebiet");
                    auto tang = [&](const CVec3& v) { const cplx vn = v[0] * u.x + v[1] * u.y + v[2] * u.z; return CVec3{v[0] - vn * u.x, v[1] - vn * u.y, v[2] - vn * u.z}; };
                    auto extra = [&](const CVec3& a1, const CVec3& a2) { CVec3 o; for (int c = 0; c < 3; ++c) o[c] = 2.0 * a1[c] - a2[c]; return o; };
                    const CVec3 Ein = tang(extra(f[4 * j + 1].E, f[4 * j].E)), Eout = tang(extra(f[4 * j + 2].E, f[4 * j + 3].E));
                    const CVec3 Hin = tang(extra(f[4 * j + 1].H, f[4 * j].H)), Hout = tang(extra(f[4 * j + 2].H, f[4 * j + 3].H));
                    real dE = 0, nE = 0, dH = 0, nH = 0;
                    for (int c = 0; c < 3; ++c) {
                        dE += std::norm(Ein[c] - Eout[c]); nE += std::norm(f[4 * j + 2].E[c]);
                        dH += std::norm(Hin[c] - Hout[c]); nH += std::norm(f[4 * j + 2].H[c]);
                    }
                    wE = std::max(wE, std::sqrt(dE / nE)); wH = std::max(wH, std::sqrt(dH / nH));
                }
            }
            // Nullfeld: Schale (ids[0]) an Punkten im Kern und aussen, Kern (ids[1]) in der Schale und aussen, gegen die Feldgroesse
            const std::vector<Vec3> xs{Vec3(0.5, 0, 0), Vec3(0, 0.3, -0.6), Vec3(0, 0, 1.6), Vec3(1.7, 0.2, 0)}, xc{Vec3(0, 0, 1.1), Vec3(-1.1, 0, 0), Vec3(0, 0, 1.6)};
            auto mag = [](const std::vector<Multivector>& F) { real m = 0; for (const auto& v : F) for (int c = 0; c < 8; ++c) m = std::max(m, std::abs(v.c[c])); return m; };
            const real ref = std::max(mag(P.region_representation(ids[0], r.h, {Vec3(0, 0, 1.1), Vec3(1.1, 0, 0)})),
                                      mag(P.region_representation(ids[1], r.h, {Vec3(0.5, 0, 0), Vec3(0, 0, 0.6)})));
            const real nul = std::max(mag(P.region_representation(ids[0], r.h, xs)), mag(P.region_representation(ids[1], r.h, xc))) / ref;
            std::printf("  Kern-Schale (%s, 2 x %zu): Stetigkeit E_t %.1e, H_t %.1e; Nullfeld %.1e\n", shell.chi == 0.0 ? "Glas" : "chiral",
                        P.exterior_mesh().size(), wE, wH, nul);
            CHECK(wE < 1e-2 && wH < 1e-2, "Felder an den Grenzflaechen unstetig: E_t %.1e, H_t %.1e", wE, wH);
            CHECK(nul < 1e-3, "Darstellung eines Gebiets verschwindet ausserhalb nicht: %.1e", nul);
        }
        bool thrown = false;
        try { CurvedLayeredGeometry g(water); add_body(g, quadratic_icosphere(2), gold);
              CurvedLayeredScatteringProblem(g, om).region_representation(0, std::vector<cplx>(24 * 80), {Vec3(0, 0, 0)}); }
        catch (const std::invalid_argument&) { thrown = true; }
        CHECK(thrown, "region_representation des Aussenraums angenommen");
    }
    // 8. Dipole in beliebigen Gebieten (v0.67), Wasser, omega a = 0,5, Dipol bei r = 1,3 vor einer Goldkugel (Radius 1); Mie:
    //    tools/mie_dipole.py rates(0.5, [1.0], [-11+1.2j], 1.7689, 1.3, ...). Konvergenz bis 1280 Elemente (docs/results_curved.md):
    //    tangential gesamt +21 / +3,9 / +1,1 % bei 320 / 720 / 1280, etwa O(h^4) (Abstand 0,3 ~ h bei 320 Elementen)
    {
        const Medium water{1.7689, 1.0, 0.0}, eps4{4.0};
        const CVec3 pz{0.0, 0.0, 1.0};
        const Vec3 r0(0, 0, 1.3);
        const real ref[2][2] = {{18.211229459304686, 13.739638297909925}, {1.3759576049583395, 0.22199680651904463}};
        double wt[2] = {0, 0}, out6[2] = {0, 0};
        int idx = 0;
        for (int n : {4, 6}) {                                           // (a) Dipol aussen
            CurvedLayeredGeometry g(water); add_body(g, quadratic_icosphere(n), gold);
            CurvedLayeredScatteringProblem P(g, om);
            for (int o = 0; o < 2; ++o) {
                const CVec3& p = o ? px : pz;
                const auto r = P.solve_dipole(r0, p, CVec3{}, so); const DipoleRates R = P.dipole_rates(r.h, r0, p);
                const double et = R.total / ref[o][0] - 1, er = R.radiative / ref[o][1] - 1;
                if (o == 1) wt[idx] = std::abs(et);
                if (n == 6) {
                    out6[o] = R.total;
                    std::printf("  Dipol aussen (%s), 720 Elemente: gesamt %+.3f %%, strahlend %+.4f %% gegen Mie\n", o ? "tangential" : "radial", 100 * et, 100 * er);
                    CHECK(std::abs(et) < (o ? 0.06 : 0.01) && std::abs(er) < 1e-3, "Dipol aussen weicht von Mie ab: %.2e / %.2e", et, er);
                    CHECK(!R.too_close && std::abs(R.distance - 0.3) < 0.01, "Abstand des Dipols %.3f", R.distance);
                }
            }
            ++idx;
        }
        CHECK(wt[0] / wt[1] > 3.0, "Dipol aussen konvergiert nicht: %.2e -> %.2e", wt[0], wt[1]);
        {                                                                // (b) neutrale Schale: Dipol in einer Wasserschicht bis 1,4
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(6, 1.4), quadratic_icosphere(6)}, {water, gold});
            CurvedLayeredScatteringProblem P(g, om);
            for (int o = 0; o < 2; ++o) {
                const CVec3& p = o ? px : pz;
                int reg = -1; P.dipole_rhs(r0, p, CVec3{}, &reg);
                const auto r = P.solve_dipole(r0, p, CVec3{}, so); const DipoleRates R = P.dipole_rates(r.h, r0, p);
                const double et = R.total / ref[o][0] - 1, er = R.radiative / ref[o][1] - 1, eo = R.total / out6[o] - 1;
                std::printf("  Dipol in neutraler Schale (%s), 2 x 720: gesamt %+.3f %%, strahlend %+.3f %% gegen Mie, gegen aussen %+.2f %%\n",
                            o ? "tangential" : "radial", 100 * et, 100 * er, 100 * eo);
                CHECK(reg == 1, "Dipol nicht in der Schale: Gebiet %d", reg);
                CHECK(std::abs(et) < (o ? 0.06 : 0.01) && std::abs(er) < 0.015, "Dipol in neutraler Schale weicht von Mie ab: %.2e / %.2e", et, er);
                CHECK(std::abs(eo) < 0.01, "Dipol in neutraler Schale weicht vom Dipol aussen ab: %.2e", eo);
            }
        }
        {                                                                // (c) verlustfrei: Kern eps 4, Glasschale bis 1,2; (d) Reziprozitaet
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(6, 1.2), quadratic_icosphere(6)}, {glass, eps4});
            CurvedLayeredScatteringProblem P(g, om);
            double ws = 0, wc = 0;
            for (const Vec3& x : {Vec3(0, 0, 1.1), Vec3(0.3, 0, 0.4)})
                for (int o = 0; o < 2; ++o) {
                    const CVec3& p = o ? px : pz;
                    const auto r = P.solve_dipole(x, p, CVec3{}, so); const DipoleRates R = P.dipole_rates(r.h, x, p);
                    (norm(x) > 1 ? ws : wc) = std::max(norm(x) > 1 ? ws : wc, std::abs(R.nonradiative / R.total));
                }
            std::printf("  verlustfreie Kugel, 2 x 720: nicht strahlend / gesamt, Dipol in der Schale %.1e, im Kern %.1e\n", ws, wc);
            CHECK(ws < 2e-2 && wc < 5e-4, "verlustfreie Kugel absorbiert: Schale %.1e, Kern %.1e", ws, wc);
            const Vec3 x1(0.1, 0.2, 1.1), x2(0.5, -0.9, 1.4), x3(0.2, 0.1, -0.5);
            const CVec3 p1{0.3, cplx(0, 1), 0.5}, p2{1.0, 0.2, cplx(-0.4, 0.3)}, p3{0.0, 1.0, 0.7};
            auto E_at = [&](const Vec3& xs, const CVec3& ps, const Vec3& xe) {
                const auto r = P.solve_dipole(xs, ps, CVec3{}, so); return P.dipole_near_field(r.h, xs, ps, CVec3{}, {xe})[0].E; };
            auto dotp = [](const CVec3& a, const CVec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
            const cplx a12 = dotp(p2, E_at(x1, p1, x2)), a21 = dotp(p1, E_at(x2, p2, x1));
            const cplx a13 = dotp(p3, E_at(x1, p1, x3)), a31 = dotp(p1, E_at(x3, p3, x1));
            const double e12 = std::abs(a12 - a21) / std::abs(a12), e13 = std::abs(a13 - a31) / std::abs(a13);
            std::printf("  Reziprozitaet p2.E1(x2) = p1.E2(x1): Schale-aussen %.1e, Schale-Kern %.1e\n", e12, e13);
            CHECK(e12 < 3e-2 && e13 < 5e-3, "Reziprozitaet verletzt: %.1e / %.1e", e12, e13);
        }
    }
    // 9. Dipol in einer chiralen Schale (v0.69): Kern eps 4 (verlustfrei), Glasschale bis 1,2 mit chi = +-0,1 in Wasser, 2 x 720.
    //    Energiebilanz (nicht strahlend = 0 bis auf die Diskretisierung, wie achiral), chi = 1e-7 wie achiral, Raten gerade und g_lum
    //    ungerade in chi (Kugel inversionssymmetrisch, lineares p), Helizitaetsdipol m = i eta p: g_lum frei aus free_dipole_im
    //    (chiral) gleich dem Fernfeldmuster (achiral), Reziprozitaet (Pasteur-Medien sind reziprok)
    {
        const Medium water{1.7689, 1.0, 0.0}, eps4{4.0};
        const CVec3 pz{0.0, 0.0, 1.0};
        auto make = [&](real chi) {
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(6, 1.2), quadratic_icosphere(6)}, {Medium{2.25, 1.0, chi}, eps4});
            return g; };
        const CurvedLayeredGeometry gp = make(0.1), gm = make(-0.1), g0 = make(0.0), ge = make(1e-7);
        CurvedLayeredScatteringProblem P(gp, om), M(gm, om), Z(g0, om), Ze(ge, om);
        const Vec3 x0(0, 0, 1.1);
        double wn = 0, wsym = 0, wglum = 0, wlim = 0;
        for (int o = 0; o < 2; ++o) {
            const CVec3& p = o ? px : pz;
            auto rates = [&](const CurvedLayeredScatteringProblem& Q, const CVec3& md) {
                const auto r = Q.solve_dipole(x0, p, md, so); return Q.dipole_rates(r.h, x0, p, md); };
            const DipoleRates a = rates(P, CVec3{}), b = rates(M, CVec3{}), c = rates(Z, CVec3{}), e = rates(Ze, CVec3{});
            wn = std::max(wn, std::abs(a.nonradiative / a.total));
            wsym = std::max(wsym, std::abs(a.total / b.total - 1));
            wglum = std::max(wglum, std::abs(a.glum + b.glum));
            wlim = std::max(wlim, std::abs(e.total / c.total - 1));
            if (o == 0) std::printf("  Dipol in chiraler Schale (radial), 2 x 720: gesamt %.5f, nicht strahlend / gesamt %.1e, g_lum %+.4f / %+.4f (chi +/-), frei %+.4f\n",
                                    a.total, a.nonradiative / a.total, a.glum, b.glum, a.glum_free);
        }
        // Helizitaetsdipol m = i eta p in der Schale (eta = 1/1,5): frei rein eine Helizitaet; chi = 1e-7 (free_dipole_im) wie chi = 0
        const CVec3 mh{0.0, 0.0, cplx(0, 1.0 / 1.5)};
        const auto rc = Z.solve_dipole(x0, pz, mh, so), re = Ze.solve_dipole(x0, pz, mh, so);
        const DipoleRates hc = Z.dipole_rates(rc.h, x0, pz, mh), he = Ze.dipole_rates(re.h, x0, pz, mh);
        std::printf("  Helizitaetsdipol frei: g_lum achiral (Fernfeldmuster) %+.6f, chi 1e-7 (free_dipole_im) %+.6f\n", hc.glum_free, he.glum_free);
        std::printf("  chirale Schale: Raten in chi gerade %.1e, g_lum ungerade %.1e, chi 1e-7 gegen achiral %.1e\n", wsym, wglum, wlim);
        CHECK(std::abs(std::abs(hc.glum_free) - 2) < 1e-6 && std::abs(he.glum_free - hc.glum_free) < 1e-5, "Helizitaetsbezeichnung: %.6f / %.6f", hc.glum_free, he.glum_free);
        CHECK(wn < 2e-2, "Dipol in chiraler Schale: nicht strahlend / gesamt %.1e (verlustfrei)", wn);
        // die ACA erhaelt Symmetrien nicht exakt (CLAUDE.md: einige 1e-8 bei eps = 1e-6); ein Vorzeichenfehler in chi gaebe Prozent
        CHECK(wsym < 1e-6 && wglum < 1e-6, "Symmetrie in chi verletzt: %.1e / %.1e", wsym, wglum);
        CHECK(wlim < 1e-6, "Grenzfall chi -> 0 verfehlt: %.1e", wlim);
        const Vec3 x1(0.1, 0.2, 1.1), x2(0.5, -0.9, 1.4), x3(-0.3, 0.0, -1.1);
        const CVec3 p1{0.3, cplx(0, 1), 0.5}, p2{1.0, 0.2, cplx(-0.4, 0.3)}, p3{0.0, 1.0, 0.7};
        auto E_at = [&](const Vec3& xs, const CVec3& ps, const Vec3& xe) {
            const auto r = P.solve_dipole(xs, ps, CVec3{}, so); return P.dipole_near_field(r.h, xs, ps, CVec3{}, {xe})[0].E; };
        auto dotp = [](const CVec3& a, const CVec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
        const cplx a12 = dotp(p2, E_at(x1, p1, x2)), a21 = dotp(p1, E_at(x2, p2, x1));
        const cplx a13 = dotp(p3, E_at(x1, p1, x3)), a31 = dotp(p1, E_at(x3, p3, x1));
        const double e12 = std::abs(a12 - a21) / std::abs(a12), e13 = std::abs(a13 - a31) / std::abs(a13);
        std::printf("  Reziprozitaet in der chiralen Schale: Schale-aussen %.1e, Schale-Schale %.1e\n", e12, e13);
        CHECK(e12 < 3e-2 && e13 < 1e-2, "Reziprozitaet in der chiralen Schale verletzt: %.1e / %.1e", e12, e13);
    }
    // 10. Dipolraten im chiralen Aussenraum (v0.70), chirales Wasser chi = 0,05, 320 Elemente: (a) Kugel aus dem Aussenmedium
    //     (unsichtbar): Raten 1 und g_lum = g_lum frei (Fernfeld des freien chiralen Dipols, Zuordnung der Kanaele), Dipol aussen
    //     und innen; (b) verlustfreie Glaskugel: nicht strahlend = 0, Raten gerade und g_lum ungerade in chi, chi = 1e-7 wie
    //     achiral; (c) Reziprozitaet im chiralen Wirtsmedium
    {
        const Medium host{1.7689, 1.0, 0.05}, hostm{1.7689, 1.0, -0.05}, water{1.7689, 1.0, 0.0}, hoste{1.7689, 1.0, 1e-7};
        const CVec3 pz{0.0, 0.0, 1.0};
        const QuadraticMesh q4 = quadratic_icosphere(4);
        auto problem = [&](const Medium& h, const Medium& body) {
            CurvedLayeredGeometry g(h); add_body(g, q4, body); return CurvedLayeredScatteringProblem(g, om); };
        auto rates = [&](const CurvedLayeredScatteringProblem& Q, const Vec3& x, const CVec3& p) {
            const auto r = Q.solve_dipole(x, p, CVec3{}, so); return Q.dipole_rates(r.h, x, p); };
        double wt = 0, wro = 0, wri = 0, wg = 0;
        {
            const CurvedLayeredScatteringProblem U = problem(host, host);
            for (const Vec3& x : {Vec3(0, 0, 1.3), Vec3(0.2, 0.1, 0.4)})
                for (int o = 0; o < 2; ++o) {
                    const DipoleRates R = rates(U, x, o ? px : pz);
                    wt = std::max(wt, std::abs(R.total - 1));
                    (norm(x) > 1 ? wro : wri) = std::max(norm(x) > 1 ? wro : wri, std::abs(R.radiative - 1));
                    wg = std::max(wg, std::abs(R.glum - R.glum_free));
                }
        }
        std::printf("  chiraler Aussenraum, unsichtbare Kugel: gesamt - 1 %.1e, strahlend - 1 aussen %.1e / innen %.1e, g_lum - frei %.1e\n", wt, wro, wri, wg);
        CHECK(wt < 1e-8 && wro < 1e-8 && wri < 1e-3 && wg < 1e-4, "unsichtbare Kugel im chiralen Aussenraum: %.1e %.1e %.1e %.1e", wt, wro, wri, wg);
        const CurvedLayeredScatteringProblem A = problem(host, glass), B = problem(hostm, glass), C = problem(water, glass), E = problem(hoste, glass);
        double wn = 0, ws = 0, wgl = 0, wl = 0;
        for (int o = 0; o < 2; ++o) {
            const CVec3& p = o ? px : pz; const Vec3 x(0, 0, 1.3);
            const DipoleRates a = rates(A, x, p), b = rates(B, x, p), c = rates(C, x, p), e = rates(E, x, p);
            wn = std::max(wn, std::abs(a.nonradiative / a.total)); ws = std::max(ws, std::abs(a.total / b.total - 1));
            wgl = std::max(wgl, std::abs(a.glum + b.glum)); wl = std::max(wl, std::abs(e.total / c.total - 1));
        }
        std::printf("  Glaskugel im chiralen Wasser: nicht strahlend / gesamt %.1e, Raten gerade %.1e, g_lum ungerade %.1e, chi 1e-7 gegen achiral %.1e\n", wn, ws, wgl, wl);
        CHECK(wn < 1e-4 && ws < 1e-6 && wgl < 1e-6 && wl < 1e-6, "Glaskugel im chiralen Aussenraum: %.1e %.1e %.1e %.1e", wn, ws, wgl, wl);
        const Vec3 x1(0.1, 0.2, 1.3), x2(0.5, -0.9, 1.4);
        const CVec3 p1{0.3, cplx(0, 1), 0.5}, p2{1.0, 0.2, cplx(-0.4, 0.3)};
        auto E_at = [&](const Vec3& xs, const CVec3& ps, const Vec3& xe) {
            const auto r = A.solve_dipole(xs, ps, CVec3{}, so); return A.dipole_near_field(r.h, xs, ps, CVec3{}, {xe})[0].E; };
        const CVec3 E1 = E_at(x1, p1, x2), E2 = E_at(x2, p2, x1);
        const cplx a12 = p2[0] * E1[0] + p2[1] * E1[1] + p2[2] * E1[2], a21 = p1[0] * E2[0] + p1[1] * E2[1] + p1[2] * E2[2];
        const double er = std::abs(a12 - a21) / std::abs(a12);
        std::printf("  Reziprozitaet im chiralen Wasser: %.1e\n", er);
        CHECK(er < 1e-3, "Reziprozitaet im chiralen Aussenraum verletzt: %.1e", er);
    }
    // 11. Kraefte bei beliebiger Anregung (v0.71). Grenzen der Impulsbilanzen nach dem ersten Lauf auf Linux festgelegt (siehe
    //     unten; die ebenen Elemente erreichen 2-5e-4 mit anderer Geometrie). (a) ebene Welle: Auswerter gleich dem Weg ueber exterior_trace (v0.65);
    //     (b) Dipol bei 1,3 vor der Goldkugel in Wasser: F_Koerper (Parallelflaeche 0,1) + F_em + Pi = 0; (c) Dipol in einer
    //     Glasschale bis 1,2 um den Goldkern: Kraft auf alles in der Kugel r = 1,5 (Koerper und Emitter) = -Pi;
    //     (d) chirales Wasser: Rueckstoss und Impulsbilanz (v0.72)
    {
        const Medium water{1.7689, 1.0, 0.0}, host{1.7689, 1.0, 0.05};
        const CVec3 pz{0.0, 0.0, 1.0}, pt{1.0, cplx(0, 0.5), 0.3};
        {
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(4, 1.2), quadratic_icosphere(4)}, {glass, gold});
            CurvedLayeredScatteringProblem P(g, om);
            const auto r = P.solve_plane_wave(d, px, so);
            const Vec3 F1 = force_on_sphere(P.plane_wave_evaluator(r.h, d, px), water, Vec3(0, 0, 0), 1.5);
            const std::vector<cplx> hx = P.exterior_trace(r.h);
            const Vec3 F2 = force_on_sphere(make_plane_wave_eval_curved(P.exterior_mesh(), hx, water, om, d, px), water, Vec3(0, 0, 0), 1.5);
            const double e = norm(F1 - F2) / norm(F2);
            std::printf("  Kraft ebene Welle: Auswerter gegen exterior_trace %.1e\n", e);
            CHECK(e < 1e-12, "plane_wave_evaluator weicht ab: %.1e", e);
        }
        // Fehler der Impulsbilanzen (b), (c), (d) je Netzfeinheit n (Ikosphaere n: 20 n^2 Elemente je Flaeche). Messwerte
        // Linux (n = 4 / 6 / 8, Netzfeinheit gleich fuer alle Flaechen): (b) 4.9e-2 / 8.2e-3 / 6.1e-4, (c) 0.54 / 0.20 / 0.061
        // (relativ zum Groesseren von |F_Kugel| und |Pi|), (d) 0.65 / 0.10 / 8.5e-3. Der Fehler ist Diskretisierungsfehler
        // (etwa h^4, die Quadratur der Kraftflaeche ist konvergiert: force_on_sphere mit ntheta 32 bis 256 aendert die dritte
        // Stelle nicht), kein Fehler der Formeln. Die Bilanz ist eine Differenz grosser Kraefte (|F_K| ~ 0,8 gegen |Pi| ~ 5e-4), daher
        // die grobe Genauigkeit bei 720 Elementen. Geprueft werden deshalb die Grenze bei n = 6 (etwa das Doppelte des Messwerts)
        // und die Konvergenz: Fehler bei n = 4 mindestens doppelt so gross wie bei n = 6.
        auto balance_b = [&](int n) {
            CurvedLayeredGeometry g(water); add_body(g, quadratic_icosphere(n), gold);
            CurvedLayeredScatteringProblem P(g, om);
            const Vec3 x0(0, 0, 1.3);
            const auto r = P.solve_dipole(x0, pt, CVec3{}, so);
            const NearFieldEval nf = P.dipole_field_evaluator(r.h, x0, pt);
            const Vec3 Pi = P.radiated_momentum(r.h, x0, pt), Fb = force_on_offset(nf, water, P.exterior_mesh().flat, 0.1), Fe = P.emitter_force(r.h, x0, pt);
            const real sc = std::max(norm(Fb), std::max(norm(Fe), norm(Pi)));
            const double e = norm(Fb + Fe + Pi) / sc;
            std::printf("  Impulsbilanz Dipol aussen (n = %d): |F_K + F_em + Pi| / max %.1e (|F_K| %.3e, |F_em| %.3e, |Pi| %.3e)\n", n, e, norm(Fb), norm(Fe), norm(Pi));
            return e;
        };
        auto balance_c = [&](int n) {
            CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(n, 1.2), quadratic_icosphere(n)}, {glass, gold});
            CurvedLayeredScatteringProblem P(g, om);
            const Vec3 x0(0, 0, 1.1);
            const auto r = P.solve_dipole(x0, pt, CVec3{}, so);
            const Vec3 Pi = P.radiated_momentum(r.h, x0, pt), Fs = force_on_sphere(P.dipole_field_evaluator(r.h, x0, pt), water, Vec3(0, 0, 0), 1.5);
            const double e = norm(Fs + Pi) / std::max(norm(Fs), norm(Pi));
            std::printf("  Impulsbilanz Dipol in der Schale (2 x %d): |F_Kugel + Pi| / max %.1e (|Pi| %.3e)\n", 20 * n * n, e, norm(Pi));
            return e;
        };
        const double b4 = balance_b(4), b6 = balance_b(6), c4 = balance_c(4), c6 = balance_c(6);
        CHECK(b6 < 2e-2 && b4 > 2 * b6, "Impulsbilanz Dipol aussen: n = 6 %.1e, n = 4 %.1e", b6, b4);
        CHECK(c6 < 0.4 && c4 > 2 * c6, "Impulsbilanz Dipol in der Schale: n = 6 %.1e, n = 4 %.1e", c6, c4);
        {   // (d) chirales Wasser (v0.72): unsichtbare Kugel, zirkularer Dipol (Rueckstoss != 0): Pi numerisch = free_dipole_recoil,
            //     F_em + Pi = 0; Glaskugel: F_Koerper (Minkowski-Tensor) + F_em + Pi = 0 (Konvergenz wie oben)
            const CVec3 pc{1.0, cplx(0, 1), 0.0};
            const Vec3 x0(0, 0, 1.3);
            CurvedLayeredGeometry g(host); add_body(g, quadratic_icosphere(4), host);
            CurvedLayeredScatteringProblem P(g, om);
            const auto r = P.solve_dipole(x0, pc, CVec3{}, so);
            const Vec3 Pi = P.radiated_momentum(r.h, x0, pc), Pa = free_dipole_recoil(host, om, pc), Fe = P.emitter_force(r.h, x0, pc);
            const double e1 = norm(Pi - Pa) / norm(Pa), e2 = norm(Fe + Pi) / norm(Pa);
            std::printf("  chirales Wasser, unsichtbare Kugel, zirkularer Dipol: Pi gegen free_dipole_recoil %.1e, F_em + Pi %.1e\n", e1, e2);
            CHECK(e1 < 1e-6 && e2 < 1e-4, "Rueckstoss im chiralen Medium: %.1e / %.1e", e1, e2);
            auto balance_d = [&](int n) {
                CurvedLayeredGeometry g2(host); add_body(g2, quadratic_icosphere(n), glass);
                CurvedLayeredScatteringProblem Q(g2, om);
                const auto r2 = Q.solve_dipole(x0, pt, CVec3{}, so);
                const Vec3 Fb = force_on_offset(Q.dipole_field_evaluator(r2.h, x0, pt), host, Q.exterior_mesh().flat, 0.1);
                const Vec3 Fe2 = Q.emitter_force(r2.h, x0, pt), Pi2 = Q.radiated_momentum(r2.h, x0, pt);
                const double e3 = norm(Fb + Fe2 + Pi2) / std::max(norm(Fb), std::max(norm(Fe2), norm(Pi2)));
                std::printf("  Impulsbilanz im chiralen Wasser, Glaskugel (n = %d): %.1e\n", n, e3);
                return e3;
            };
            const double d4 = balance_d(4), d6 = balance_d(6);
            CHECK(d6 < 0.2 && d4 > 2 * d6, "Impulsbilanz im chiralen Aussenraum: n = 6 %.1e, n = 4 %.1e", d6, d4);
        }
    }
    // 12. Duenne Schichten erster Ordnung (v0.73), Goldkern Radius 1 mit Glasschicht in Vakuum, omega a = 0,5, Wirkung der
    //     Schicht sigma(d) - sigma(0) gegen Aden-Kerker (tools/mie_coated.py). Pruefprogramm (1280 Elemente): f = 0: +10,5 / +3,8 /
    //     +1,8 % bei d = 0,05 / 0,02 / 0,01 (Modellfehler O(d), ebene Elemente Jump1 gleich); Steigung bei d = 0,002 mit 320 / 720 /
    //     1280 Elementen 8,919 / 8,907 / 8,905 (Mie 8,873); ohne Kantenterme -4,9 / -2,1 / -1,2 % (O(h^2)). Grenzen etwa das Doppelte.
    {
        const real s0m = 1.8535969549257887;
        // (a) ohne Schicht bitgleich zu add_body
        {
            CurvedLayeredGeometry a; add_body(a, q4, gold);
            CurvedLayeredGeometry b; add_thin_coated_body(b, q4, gold, {});
            const real sa = CurvedLayeredScatteringProblem(a, om).solve_plane_wave(d, px, so).sigma_ext;
            const real sb = CurvedLayeredScatteringProblem(b, om).solve_plane_wave(d, px, so).sigma_ext;
            CHECK(sa == sb, "leere duenne Schicht aendert das Ergebnis: %.3e", sb / sa - 1);
        }
        // (b) Steigung bei d = 0,002 (320 Elemente) und Wirkung bei d = 0,01, f = 0 und f = 1 (720 Elemente)
        auto sig = [&](const QuadraticMesh& q, real th, real f) {
            CurvedLayeredGeometry g; add_thin_coated_body(g, q, gold, {Coating{th, glass}}, f);
            return CurvedLayeredScatteringProblem(g, om).solve_plane_wave(d, px, so).sigma_ext; };
        const real sl = (sig(q4, 0.002, 0.0) - CurvedLayeredScatteringProblem([&] { CurvedLayeredGeometry g; add_body(g, q4, gold); return g; }(), om)
                         .solve_plane_wave(d, px, so).sigma_ext) / 0.002;
        const real e0 = (sig(quadratic_icosphere(6), 0.01, 0.0) - s0m) / 0.09000766825362572 - 1;
        const real e1 = (sig(quadratic_icosphere(6, 1.01), 0.01, 1.0) - s0m) / 0.09000766825362572 - 1;
        std::printf("  duenne Schicht (Glas auf Gold): Steigung bei d = 0,002 %.4f (Mie 8,8731), Wirkung d = 0,01: f = 0 %+.2e, f = 1 %+.2e\n", sl, e0, e1);
        CHECK(std::abs(sl / 8.873092850039566 - 1) < 1e-2, "Steigung der Schichtwirkung %.4f", sl);
        CHECK(std::abs(e0) < 4e-2 && std::abs(e1) < 1e-2, "Wirkung der duennen Schicht: %.2e / %.2e", e0, e1);
    }
    // 13. Chirale duenne Schichten (v0.75), Goldkern mit chiraler Glasschicht (eps 2,25, chi 0,1) in Vakuum, omega a = 0,5, 720
    //     Elemente: CD = sigma_+ - sigma_- gegen tools/mie_chiral_layered.py. Pruefprogramm: f = 0: -9,4 / -4,8 / -2,4 / -0,9 %,
    //     f = 1: +2,8 / +1,4 / +0,7 / +0,35 % bei d = 0,02 / 0,01 / 0,005 / 0,002 (Modellfehler O(d)). Chirales Wasser (chi 0,05)
    //     mit Glasschicht 0,01: Wirkung +1,8 % gegen Mie; neutrale Schicht aus dem Aussenmedium 2e-15.
    {
        const Medium cg{2.25, 1.0, 0.1}, host{1.7689, 1.0, 0.05};
        const QuadraticMesh q6 = quadratic_icosphere(6);
        auto cd = [&](real th, real f) {
            CurvedLayeredGeometry g; add_thin_coated_body(g, quadratic_icosphere(6, 1.0 + f * th), gold, {Coating{th, cg}}, f);
            CurvedLayeredScatteringProblem P(g, om);
            return P.solve_plane_wave(d, circular_polarization(d, +1), so).sigma_ext - P.solve_plane_wave(d, circular_polarization(d, -1), so).sigma_ext; };
        const real ref = 0.0010722235637117272;                         // CD bei d = 0,01
        const real e0 = cd(0.01, 0.0) / ref - 1, e1 = cd(0.01, 1.0) / ref - 1;
        std::printf("  chirale duenne Schicht, CD gegen Mie (d = 0,01): f = 0 %+.2e, f = 1 %+.2e\n", e0, e1);
        CHECK(std::abs(e0) < 0.08 && std::abs(e1) < 0.03, "CD der chiralen duennen Schicht: %.2e / %.2e", e0, e1);
        CurvedLayeredGeometry g0(host); add_body(g0, q6, gold);
        CurvedLayeredGeometry gn(host); add_thin_coated_body(gn, q6, gold, {Coating{0.01, host}});
        const CVec3 pc = circular_polarization(d, +1);
        const real a = CurvedLayeredScatteringProblem(g0, om).solve_plane_wave(d, pc, so).sigma_ext;
        const real c = CurvedLayeredScatteringProblem(gn, om).solve_plane_wave(d, pc, so).sigma_ext;
        std::printf("  neutrale duenne Schicht im chiralen Wasser: %.1e\n", std::abs(c / a - 1));
        CHECK(std::abs(c / a - 1) < 1e-12, "neutrale duenne Schicht im chiralen Aussenraum wirkt: %.1e", std::abs(c / a - 1));
    }
    REPORT();
}
