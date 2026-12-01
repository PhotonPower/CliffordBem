// Zweitor auf gekruemmten Elementen (v0.76): Erzeuger B_G gegen die Normalableitung einer ebenen Welle (Ordnung in h),
// neutrale Schicht gegen den homogenen Koerper, Glasschale duenn und dick gegen Aden-Kerker (dieselben exakten Werte wie
// test_twoport), Grenzfall duenner Schicht gegen die Naeherung erster Ordnung (v0.73), chirale Schale (CD gegen
// mie_chiral_layered.py, Spiegelsymmetrie), Mehrfachschichten (Zerlegung, Oxid + Glas), Unterteilung dicker Schichten,
// zwei Koerper (Additivitaet); Felder in Kern und Schicht (v0.77) gegen Mie, Nullfeld; Dipole aussen und im Kern (v0.78); Kraefte und Impulsbilanz (v0.79); Vorkonditionierer (v0.80).
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "cbem/problems/curved_layered_problem.hpp"
#include "cbem/problems/curved_problem.hpp"
#include "cbem/problems/curved_twoport_problem.hpp"
#include "cbem/sources/chiral_incidence.hpp"
#include "cbem/sources/curved_near_field.hpp"
#include "cbem/sources/fields.hpp"
#include "cbem/sources/optical_force.hpp"
#include "check.hpp"
using namespace cbem;

namespace {
// Ebene Welle F = A exp(i k d.x) (d_nu F = i k (d.n) F): stark ||B_G F - P(d_nu F)|| / ||P(d_nu F)|| (Koeffizienten; die
// Ableitung stueckweise linearer Funktionen ist nur O(h) genau) und schwach |<G, B_G F> - <G, P(d_nu F)>| / |<G, P(d_nu F)>|
// mit der Projektion G einer zweiten ebenen Welle (Galerkin-Form, O(h^2) erwartet)
void dirac_error(int n, cplx k, real& strong, real& weak) {
    const QuadraticMesh m = quadratic_icosphere(n);
    const auto S = curved_psi_matrices(m);
    const Vec3 d = Vec3(0.3, -0.4, 1.0) / norm(Vec3(0.3, -0.4, 1.0)); const CVec3 p{1.0, 0.0, -0.3};
    const auto F = project_plane_wave_curved(m, k, 1.0, d, p);
    const auto G = project_plane_wave_curved(m, k, 1.0, Vec3(-0.6, 0.0, 0.8), CVec3{0.0, 1.0, 0.0});
    const CVec3 dp = {d.y * p[2] - d.z * p[1], d.z * p[0] - d.x * p[2], d.x * p[1] - d.y * p[0]};
    const Multivector A = Multivector::vector(p) + Multivector::blade(7) * Multivector::vector(dp);
    CurvedQuadrature Q(m, QuadRule::subdivided(3));
    std::vector<cplx> ref(F.size(), cplx(0));
    for (std::size_t t = 0; t < m.size(); ++t)
        for (int q = 0; q < Q.q; ++q) {
            const cplx f = cplx(0, 1) * k * dot(d, Q.normals(t)[q]) * std::exp(cplx(0, 1) * k * dot(d, Q.points(t)[q])) * Q.weights(t)[q];
            for (int a = 0; a < 3; ++a) {
                real psi = 0; for (int kk = 0; kk < 3; ++kk) psi += S[t][a * 3 + kk] * Q.lam[q][kk];
                for (int c = 0; c < 8; ++c) ref[8 * (3 * t + a) + c] += f * psi * A.c[c];
            }
        }
    const CurvedDiracOperator B = curved_dirac_operator(m, S, Multivector::blade(0, cplx(0, 1) * k), 0.0);
    std::vector<cplx> BF; B.apply(F, BF);
    real e = 0, r = 0; cplx wb = 0, wr = 0;
    for (std::size_t i = 0; i < F.size(); ++i) { e += std::norm(BF[i] - ref[i]); r += std::norm(ref[i]); wb += std::conj(G[i]) * BF[i]; wr += std::conj(G[i]) * ref[i]; }
    strong = std::sqrt(e / r); weak = std::abs(wb - wr) / std::abs(wr);
}
}  // namespace

int main() {
    const real om = 0.5; const Vec3 d(0, 0, 1); const CVec3 px{1.0, 0.0, 0.0};
    SolveOptions so; so.tol = 1e-10;
    HMatrixParams hp = curved_hmatrix_params(); hp.eps = 1e-8;
    const Medium gold{cplx(-11, 1.2), 1.0, 0.0}, glass{2.25, 1.0, 0.0};
    const int n = 4;                                                       // 320 Elemente je Flaeche
    auto shell = [&](real dd, const Medium& lay) { return CurvedTwoPortBody{{quadratic_icosphere(n), quadratic_icosphere(n, 1 + dd)}, gold, {Coating{dd, lay}}}; };
    // 1. Erzeuger B_G: Normalableitung einer ebenen Welle, Ordnung in h
    {
        real s4, w4, s8, w8; dirac_error(4, 1.5, s4, w4); dirac_error(8, 1.5, s8, w8);
        std::printf("  B_G gegen d_nu F (ebene Welle, k = 1,5), n = 4 / 8: stark %.2e / %.2e (Ordnung %.2f), schwach %.2e / %.2e (Ordnung %.2f)\n",
                    s4, s8, std::log2(s4 / s8), w4, w8, std::log2(w4 / w8));
        CHECK(std::log2(s4 / s8) > 0.8 && s8 < 0.1, "B_G konvergiert nicht (stark)");
        CHECK(std::log2(w4 / w8) > 1.7, "B_G: schwache Form nicht zweiter Ordnung");
    }
    // 2. duenne neutrale Schicht (Vakuum, d = 1e-3) gegen den homogenen Koerper
    {
        const auto r = CurvedTwoPortProblem({shell(0.001, Medium{})}, om, {}, hp).solve_plane_wave(d, px, so);
        const auto b = CurvedScatteringProblem({quadratic_icosphere(n)}, {gold}, om, {}, hp).solve_plane_wave(d, px, so);
        std::printf("  neutrale Schicht d = 0,001: sigma %.8f, ohne Schicht %.8f (rel. %.1e), %d It.\n", r.sigma_ext, b.sigma_ext,
                    std::abs(r.sigma_ext / b.sigma_ext - 1), r.iterations);
        CHECK(std::abs(r.sigma_ext / b.sigma_ext - 1) < 1e-4, "neutrale Schicht weicht ab");
    }
    // 3. Glasschale gegen Aden-Kerker: d = 0,05 (d/h = 0,25), d = 0,2 (d/h = 1); ohne Unterteilung und mit (Voreinstellung)
    {
        const real dd[2] = {0.05, 0.2}, ex[2] = {2.336622483, 4.342760316};
        for (int i = 0; i < 2; ++i) {
            const CurvedTwoPortProblem P({shell(dd[i], glass)}, om, {}, hp);
            const auto r = P.solve_plane_wave(d, px, so);
            std::printf("  Glas d = %.2f: sigma %.6f (exakt %.6f, %+.3f %%), %d It., %zu Teilschichten, %d Pole, innen %.1f It.\n", dd[i],
                        r.sigma_ext, ex[i], 100 * (r.sigma_ext / ex[i] - 1), r.iterations, P.layers(), P.poles(), P.mean_inner_iterations());
            CHECK(std::abs(r.sigma_ext / ex[i] - 1) < 3e-3, "Zweitor zu ungenau bei d = %.2f", dd[i]);
            // Toleranz 1e-10: d = 0,2 (zwei Teilschichten) braucht 58 Iterationen (v0.80; nur lokal vorkonditioniert 134)
            CHECK(r.iterations < 160, "Zweitor: zu viele Iterationen bei d = %.2f (%d)", dd[i], r.iterations);
        }
    }
    // 4. duenne Schicht: Zweitor gegen die Naeherung erster Ordnung (v0.73) und gegen Aden-Kerker
    {
        const real dd = 0.01;
        const real tp = CurvedTwoPortProblem({shell(dd, glass)}, om, {}, hp).solve_plane_wave(d, px, so).sigma_ext;
        CurvedLayeredGeometry g; add_thin_coated_body(g, quadratic_icosphere(n), gold, {Coating{dd, glass}});
        const real th = CurvedLayeredScatteringProblem(g, om, hp).solve_plane_wave(d, px, so).sigma_ext;
        std::printf("  Glas d = 0,01: Zweitor %.6f, Duennschicht 1. Ordnung %.6f (rel. %.1e)\n", tp, th, std::abs(tp / th - 1));
        CHECK(std::abs(tp / th - 1) < 2e-3, "Zweitor und Duennschicht-Naeherung weichen bei d = 0,01 ab");
    }
    // 5. chirale Schale (chi = 0,1, d = 0,05): Spiegelsymmetrie sigma+(chi) = sigma-(-chi), CD gegen mie_chiral_layered.py
    {
        auto sig = [&](real chi, int sg) {
            return CurvedTwoPortProblem({shell(0.05, Medium{2.25, 1.0, chi})}, om, {}, hp).solve_plane_wave(d, circular_polarization(d, sg), so).sigma_ext; };
        const real sp = sig(0.1, +1), sm = sig(0.1, -1), sp_m = sig(-0.1, -1), cdx = 7.120608982e-3;
        std::printf("  chirale Schale: CD %.5e (Mie %.5e, %+.2f %%), sigma+(chi) - sigma-(-chi) = %.1e\n", sp - sm, cdx, 100 * ((sp - sm) / cdx - 1), sp - sp_m);
        CHECK(std::abs(sp - sp_m) < 1e-6 * sp, "Spiegelsymmetrie verletzt");
        CHECK(std::abs((sp - sm) / cdx - 1) < 0.02, "CD zu ungenau");
    }
    // 6. Mehrfachschichten: Zerlegung einer Schicht, Oxid + Glas gegen Mie, chirale Schicht auf Abstandshalter (CD gegen Mie)
    {
        auto body = [&](std::vector<real> r, std::vector<Coating> c) {
            std::vector<QuadraticMesh> S; for (real x : r) S.push_back(quadratic_icosphere(n, x));
            return CurvedTwoPortBody{S, gold, c}; };
        const real one = CurvedTwoPortProblem({body({1.0, 1.1}, {Coating{0.1, glass}})}, om, {}, hp).solve_plane_wave(d, px, so).sigma_ext;
        const real two = CurvedTwoPortProblem({body({1.0, 1.03, 1.1}, {Coating{0.03, glass}, Coating{0.07, glass}})}, om, {}, hp).solve_plane_wave(d, px, so).sigma_ext;
        std::printf("  Glas 0,1 als eine bzw. zwei Schichten: %.7f / %.7f (rel. %.1e)\n", one, two, std::abs(two / one - 1));
        CHECK(std::abs(two / one - 1) < 5e-4, "Zerlegung einer Schicht aendert das Ergebnis");
        const Medium oxide{cplx(4, 1), 1.0, 0.0};
        const auto ox = CurvedTwoPortProblem({body({1.0, 1.03, 1.06}, {Coating{0.03, oxide}, Coating{0.03, glass}})}, om, {}, hp).solve_plane_wave(d, px, so);
        const real ex = 2.763882222;
        std::printf("  Oxid 0,03 + Glas 0,03: sigma %.6f (Mie %.6f, %+.3f %%), %d It.\n", ox.sigma_ext, ex, 100 * (ox.sigma_ext / ex - 1), ox.iterations);
        CHECK(std::abs(ox.sigma_ext / ex - 1) < 3e-3, "Oxid + Glas zu ungenau");
        auto sc = [&](int sg) {
            return CurvedTwoPortProblem({body({1.0, 1.05, 1.1}, {Coating{0.05, glass}, Coating{0.05, Medium{2.25, 1.0, 0.1}}})}, om, {}, hp)
                .solve_plane_wave(d, circular_polarization(d, sg), so).sigma_ext; };
        const real cd = sc(+1) - sc(-1), cdx = 1.0323619934576e-2;
        std::printf("  chirale Schicht auf Abstandshalter: CD %.5e (Mie %.5e, %+.2f %%)\n", cd, cdx, 100 * (cd / cdx - 1));
        CHECK(std::abs(cd / cdx - 1) < 0.02, "CD der chiralen Mehrfachschicht zu ungenau");
    }
    // 7. Unterteilung dicker Schichten: Glas d = 0,3 (exakt 6,220602); der Kruemmungsfehler faellt mit feinerer Unterteilung
    {
        const real ex = 6.220601552;
        auto err = [&](real split) {
            TwoPortOptions o; o.split = split;
            const CurvedTwoPortProblem P({shell(0.3, glass)}, om, {}, hp, EntryParams{}, CurvedNearParams{}, o);
            const auto r = P.solve_plane_wave(d, px, so);
            std::printf("  Glas d = 0,3, split %.2f: %zu Teilschichten, %+.3f %%, %d It.\n", split, P.layers(), 100 * (r.sigma_ext / ex - 1), r.iterations);
            return r.sigma_ext / ex - 1; };
        const real e0 = err(0.0), e1 = err(0.1);
        CHECK(std::abs(e1) < std::abs(e0) && std::abs(e1) < 3e-3, "Unterteilung verbessert nichts");
    }
    // 8. zwei Koerper im Abstand 80: additiv
    {
        auto body = [&](const Vec3& c) { return CurvedTwoPortBody{{translated(quadratic_icosphere(3), c), translated(quadratic_icosphere(3, 1.05), c)}, gold, {Coating{0.05, glass}}}; };
        const real one = CurvedTwoPortProblem({body(Vec3(0, 0, 0))}, om, {}, hp).solve_plane_wave(d, px, so).sigma_ext;
        const real far = CurvedTwoPortProblem({body(Vec3(-40, 0, 0)), body(Vec3(40, 0, 0))}, om, {}, hp).solve_plane_wave(d, px, so).sigma_ext;
        std::printf("  zwei Koerper im Abstand 80: sigma %.6f, 2 x einzeln %.6f (rel. %.1e)\n", far, 2 * one, std::abs(far / (2 * one) - 1));
        CHECK(std::abs(far / (2 * one) - 1) < 5e-3, "mehrere Koerper nicht additiv");
    }
    // 9. Felder in Kern und Schicht (v0.77)
    {
        const Medium water{1.7689, 1.0, 0.0};
        const CVec3 pc = circular_polarization(d, +1);
        // (a) Goldkern mit Schicht aus Aussenmedium (Wasser, d = 0,05): innen gegen Mie (Werte wie test_curved_layered (7))
        const std::vector<Vec3> xin{Vec3(0.5, 0, 0), Vec3(0, 0, -0.7), Vec3(0.3, 0.4, 0.6), Vec3(0.85, 0, 0), Vec3(1.4, 0, 0)};
        const real e2i[4] = {0.816140202, 1.184662189, 1.118201859, 1.210835071}, ci[4] = {0.407762819, 0.238200942, 0.710829529, 0.501992467};
        double wi[2] = {0, 0}; int idx = 0;
        for (int nn : {4, 6}) {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(nn), quadratic_icosphere(nn, 1.05)}, gold, {Coating{0.05, water}}}}, om, water, hp);
            const auto r = P.solve_plane_wave(d, pc, so);
            std::vector<int> reg;
            const auto f = P.near_field(r.h, d, pc, xin, curved_near_field_options(), &reg);
            for (int i = 0; i < 4; ++i) {
                wi[idx] = std::max(wi[idx], std::max(std::abs(f[i].enhancement / e2i[i] - 1), std::abs(f[i].chirality / ci[i] - 1)));
                CHECK(reg[i] == P.region_base() && !f[i].too_close, "Innenpunkt %d: Gebiet %d", i, reg[i]);
            }
            const auto fe = exterior_near_field_curved(P.exterior_mesh(), P.exterior_trace(r.h), water, om, d, pc, {xin[4]});
            CHECK(reg[4] == 0 && f[4].E[0] == fe[0].E[0] && f[4].H[2] == fe[0].H[2], "Aussenpunkt nicht wie exterior_near_field_curved");
            std::printf("  Goldkern mit Wasserschicht innen gegen Mie, %zu Elemente: |E|^2, C %.3f %%\n", P.exterior_mesh().size(), 100 * wi[idx]);
            ++idx;
        }
        CHECK(wi[0] < 0.01 && wi[1] < 0.003, "Kernfeld weicht von Mie ab: %.2e / %.2e", wi[0], wi[1]);
        // (b) Glasschale 1 ... 1,2 in Wasser gegen Mie (tools/mie_nearfield.py, fields_layered_inside), 2 x 720: Kern, Schale (zwei
        //     Teilschichten, Punkte auf der Zwischenflaeche r = 1,1), aussen. Gemessen 0,12 / 0,97 / 0,11 %; die exakte Formulierung
        //     (v0.62) auf denselben Netzen 0,03 / 0,23 / 0,01 % (Modellfehler des Zweitors etwa 0,1 %); 2 x 320: 0,19 / 3,8 / 0,09 %.
        //     (c) Nullfeld: Kern an Punkten in der Schale und aussen, Schale im Kern und aussen, gegen die Feldgroesse
        {
            const int nn = 6;
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(nn), quadratic_icosphere(nn, 1.2)}, gold, {Coating{0.2, glass}}}}, om, water, hp);
            const auto rp = P.solve_plane_wave(d, pc, so);
            const std::vector<Vec3> x{Vec3(0.5, 0, 0), Vec3(0, 0, -0.6), Vec3(0, 0, 1.1), Vec3(-1.1, 0, 0), Vec3(0.778, 0.778, 0.0), Vec3(0, 0, 1.6)};
            const real e2m[6] = {1.118888179, 1.372148913, 0.927419329, 12.473381699, 12.458658651, 0.485745198};
            const real cm[6] = {0.413289016, 0.204857651, 0.474667674, -1.449752128, -1.449226382, -1.061849444};
            std::vector<int> rgp;
            const auto fp = P.near_field(rp.h, d, pc, x, curved_near_field_options(), &rgp);
            double wp[3] = {0, 0, 0};
            for (std::size_t i = 0; i < x.size(); ++i) {
                const int k = i < 2 ? 0 : i < 5 ? 1 : 2;
                const real ep = std::max(std::abs(fp[i].enhancement / e2m[i] - 1), std::abs(fp[i].chirality / cm[i] - 1));
                wp[k] = std::max(wp[k], ep);
                const int want = k == 0 ? P.region_base() : k == 1 ? P.region_base() + 1 : 0;
                CHECK(rgp[i] == want && !fp[i].too_close, "Punkt %zu: Gebiet %d statt %d", i, rgp[i], want);
            }
            const double wc = wp[0], ws = wp[1], wo = wp[2];
            std::printf("  Glasschale 0,2 gegen Mie (2 x %zu): |E|^2, C im Kern %.2f %%, Schale %.2f %%, aussen %.2f %%\n",
                        P.exterior_mesh().size(), 100 * wc, 100 * ws, 100 * wo);
            auto mag = [](const std::vector<Multivector>& F) { real m = 0; for (const auto& v : F) for (int c = 0; c < 8; ++c) m = std::max(m, std::abs(v.c[c])); return m; };
            const int rc = P.region_base(), rs = rc + 1;
            const real ref = std::max(mag(P.region_representation(rc, rp.h, {x[0], x[1]})), mag(P.region_representation(rs, rp.h, {x[2], x[3]})));
            const real nc = mag(P.region_representation(rc, rp.h, {x[2], x[3], x[5]})) / ref, ns = mag(P.region_representation(rs, rp.h, {x[0], x[1], x[5]})) / ref;
            std::printf("  Nullfeld: Kern %.1e, Schale %.1e\n", nc, ns);
            CHECK(wc < 4e-3 && ws < 0.02 && wo < 4e-3, "Felder weichen von Mie ab");
            CHECK(nc < 2e-3 && ns < 2e-3, "Darstellung verschwindet ausserhalb des Gebiets nicht");
        }
    }
    // 10. Dipole (v0.78), Wasser aussen. (a) Dipol aussen bei r = 1,3 vor einem Goldkern mit Wasserschicht bis 1,05 (Schicht aus
    //     Aussenmedium: Mie der Goldkugel, Werte wie test_curved_layered (8)), 2 x 720; gemessen radial +0,69 % (exakte Formulierung
    //     +0,38 %), tangential +3,4 % (+3,9 %), strahlend <= 4e-4. (b) verlustfreier Kern eps 4 mit Glasschale bis 1,2, Dipol im Kern:
    //     nicht strahlend = 0 bis auf die Diskretisierung (gemessen 2,7e-4; v0.78 mit dem Erzeuger in der Schichtmitte 4,8e-5);
    //     (c) Reziprozitaet Kern - aussen (2,3e-4; v0.78 5,7e-5); (d) Dipol in
    //     der Schicht abgelehnt (dort tangential +55 %, siehe curved_twoport_problem.hpp)
    {
        const Medium water{1.7689, 1.0, 0.0}, eps4{4.0};
        const CVec3 pz{0.0, 0.0, 1.0};
        const real ref[2][2] = {{18.211229459304686, 13.739638297909925}, {1.3759576049583395, 0.22199680651904463}};
        {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(6), quadratic_icosphere(6, 1.05)}, gold, {Coating{0.05, water}}}}, om, water, hp);
            const Vec3 r0(0, 0, 1.3);
            for (int o = 0; o < 2; ++o) {
                const CVec3& p = o ? px : pz; int reg = -1; P.dipole_rhs(r0, p, CVec3{}, &reg);
                const auto r = P.solve_dipole(r0, p, CVec3{}, so); const DipoleRates R = P.dipole_rates(r.h, r0, p);
                const double et = R.total / ref[o][0] - 1, er = R.radiative / ref[o][1] - 1;
                std::printf("  Dipol aussen (%s), 2 x 720: gesamt %+.3f %%, strahlend %+.4f %% gegen Mie, Abstand %.3f\n", o ? "tangential" : "radial",
                            100 * et, 100 * er, R.distance);
                CHECK(reg == 0 && !R.too_close, "Dipol aussen: Gebiet %d, zu nah %d", reg, int(R.too_close));
                CHECK(std::abs(et) < (o ? 0.06 : 0.015) && std::abs(er) < 2e-3, "Dipol aussen weicht von Mie ab: %.2e / %.2e", et, er);
            }
        }
        const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(6), quadratic_icosphere(6, 1.2)}, eps4, {Coating{0.2, glass}}}}, om, water, hp);
        double wc = 0;
        for (int o = 0; o < 2; ++o) {
            const CVec3& p = o ? px : pz; const Vec3 x(0.3, 0, 0.4);
            const auto r = P.solve_dipole(x, p, CVec3{}, so); const DipoleRates R = P.dipole_rates(r.h, x, p);
            wc = std::max(wc, std::abs(R.nonradiative / R.total));
            CHECK(P.locate({x})[0] == P.region_base() && !R.too_close, "Dipol im Kern falsch zugeordnet oder zu nah");
        }
        const Vec3 x2(0.5, -0.9, 1.4), x3(0.2, 0.1, -0.5);
        const CVec3 p2{1.0, 0.2, cplx(-0.4, 0.3)}, p3{0.0, 1.0, 0.7};
        auto E_at = [&](const Vec3& xs, const CVec3& ps, const Vec3& xe) {
            const auto r = P.solve_dipole(xs, ps, CVec3{}, so); return P.dipole_near_field(r.h, xs, ps, CVec3{}, {xe})[0].E; };
        auto dotp = [](const CVec3& a, const CVec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
        const cplx a23 = dotp(p3, E_at(x2, p2, x3)), a32 = dotp(p2, E_at(x3, p3, x2));
        const double erec = std::abs(a23 - a32) / std::abs(a23);
        bool thrown = false; try { P.dipole_rhs(Vec3(0, 0, 1.1), pz); } catch (const std::invalid_argument&) { thrown = true; }
        std::printf("  verlustfreier Kern, Dipol im Kern: nicht strahlend / gesamt %.1e; Reziprozitaet Kern - aussen %.1e\n", wc, erec);
        CHECK(wc < 5e-4, "verlustfreier Kern absorbiert: %.1e", wc);
        CHECK(erec < 1e-3, "Reziprozitaet verletzt: %.1e", erec);
        CHECK(thrown, "Dipol in der Schicht nicht abgelehnt");
    }
    // 11. Kraefte (v0.79), Wasser aussen: (a) ebene Welle, Auswerter gleich dem Weg ueber exterior_trace; (b) Dipol bei 1,5 vor dem
    //     Goldkern mit Wasserschicht bis 1,05: F_Koerper (Parallelflaeche 0,1) + F_em + Pi = 0, gemessen 3,2e-4 (exakte Formulierung
    //     7,6e-5); (c) Dipol im verlustfreien Kern (eps 4, Glasschale bis 1,2): Kraft auf alles in der Kugel r = 1,5 = -Pi (1,1e-3);
    //     (d) chirales Wasser (chi = 0,05), Glaskern mit Glasschicht, Dipol bei 1,5: Impulsbilanz mit dem Minkowski-Tensor (3,0e-3,
    //     wie die exakte Formulierung). Bei 1,3 liegt die Parallelflaeche nur 0,15 vom Dipol, ihre Quadratur loest das Dipolfeld nicht
    //     auf (beide Formulierungen 0,2-0,9)
    {
        const Medium water{1.7689, 1.0, 0.0}, host{1.7689, 1.0, 0.05}, eps4{4.0};
        const CVec3 pt{1.0, cplx(0, 0.5), 0.3};
        {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(4), quadratic_icosphere(4, 1.2)}, gold, {Coating{0.2, glass}}}}, om, water, hp);
            const auto r = P.solve_plane_wave(d, px, so);
            const Vec3 F1 = force_on_sphere(P.plane_wave_evaluator(r.h, d, px), water, Vec3(0, 0, 0), 1.5);
            const Vec3 F2 = force_on_sphere(make_plane_wave_eval_curved(P.exterior_mesh(), P.exterior_trace(r.h), water, om, d, px), water, Vec3(0, 0, 0), 1.5);
            const double e = norm(F1 - F2) / norm(F2);
            std::printf("  Kraft ebene Welle: Auswerter gegen exterior_trace %.1e\n", e);
            CHECK(e < 1e-12, "plane_wave_evaluator weicht ab: %.1e", e);
        }
        {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(6), quadratic_icosphere(6, 1.05)}, gold, {Coating{0.05, water}}}}, om, water, hp);
            const Vec3 x0(0, 0, 1.5);
            const auto r = P.solve_dipole(x0, pt, CVec3{}, so);
            const Vec3 Fb = force_on_offset(P.dipole_field_evaluator(r.h, x0, pt), water, P.exterior_mesh().flat, 0.1);
            const Vec3 Fe = P.emitter_force(r.h, x0, pt), Pi = P.radiated_momentum(r.h, x0, pt);
            const real sc = std::max(norm(Fb), std::max(norm(Fe), norm(Pi)));
            const double e = norm(Fb + Fe + Pi) / sc;
            std::printf("  Impulsbilanz Dipol aussen (2 x 720): |F_K + F_em + Pi| / max %.1e (|F_K| %.3e, |F_em| %.3e, |Pi| %.3e)\n", e, norm(Fb), norm(Fe), norm(Pi));
            CHECK(e < 3e-3, "Impulsbilanz Dipol aussen: %.1e", e);
        }
        {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(6), quadratic_icosphere(6, 1.2)}, eps4, {Coating{0.2, glass}}}}, om, water, hp);
            const Vec3 x0(0.3, 0, 0.4);
            const auto r = P.solve_dipole(x0, pt, CVec3{}, so);
            const Vec3 Fs = force_on_sphere(P.dipole_field_evaluator(r.h, x0, pt), water, Vec3(0, 0, 0), 1.5), Pi = P.radiated_momentum(r.h, x0, pt);
            const double e = norm(Fs + Pi) / std::max(norm(Fs), norm(Pi));
            std::printf("  Impulsbilanz Dipol im Kern (2 x 720): |F_Kugel + Pi| / max %.1e (|Pi| %.3e)\n", e, norm(Pi));
            CHECK(e < 1e-2, "Impulsbilanz Dipol im Kern: %.1e", e);
        }
        {
            const CurvedTwoPortProblem P({CurvedTwoPortBody{{quadratic_icosphere(6), quadratic_icosphere(6, 1.05)}, glass, {Coating{0.05, glass}}}}, om, host, hp);
            const Vec3 x0(0, 0, 1.5);
            const auto r = P.solve_dipole(x0, pt, CVec3{}, so);
            const Vec3 Fb = force_on_offset(P.dipole_field_evaluator(r.h, x0, pt), host, P.exterior_mesh().flat, 0.1);
            const Vec3 Fe = P.emitter_force(r.h, x0, pt), Pi = P.radiated_momentum(r.h, x0, pt);
            const double e = norm(Fb + Fe + Pi) / std::max(norm(Fb), std::max(norm(Fe), norm(Pi)));
            std::printf("  Impulsbilanz im chiralen Wasser, Glaskern mit Glasschicht (2 x 720): %.1e\n", e);
            CHECK(e < 1e-2, "Impulsbilanz im chiralen Aussenraum: %.1e", e);
        }
    }
    // 12. Vorkonditionierer (v0.80): innere Schritte auf dem System ohne E (tanh als Chebyshev-Polynom) gegen nur lokal; gleiche
    //     Loesung, weniger Iterationen (Glas d = 0,2, zwei Teilschichten, 320 Elemente; gemessen bei Toleranz 1e-8 107 -> 47,
    //     sigma gleich auf 1,5e-8)
    {
        int it[2]; real sg[2];
        for (int k = 0; k < 2; ++k) {
            TwoPortOptions o; o.precond_steps = k ? -1 : 0;
            const CurvedTwoPortProblem P({shell(0.2, glass)}, om, {}, hp, EntryParams{}, CurvedNearParams{}, o);
            SolveOptions s6; s6.tol = 1e-8;
            const auto r = P.solve_plane_wave(d, px, s6);
            it[k] = r.iterations; sg[k] = r.sigma_ext;
            if (k) CHECK(P.precond_steps() == 5, "Vorkonditionierer nicht automatisch eingeschaltet (%d)", P.precond_steps());
        }
        std::printf("  Vorkonditionierer, Glas d = 0,2 (Toleranz 1e-8): %d -> %d Iterationen, sigma gleich auf %.1e\n", it[0], it[1], std::abs(sg[1] / sg[0] - 1));
        CHECK(it[1] < 0.6 * it[0], "innerer Vorkonditionierer spart zu wenig: %d -> %d", it[0], it[1]);
        CHECK(std::abs(sg[1] / sg[0] - 1) < 1e-6, "Vorkonditionierer aendert die Loesung");
    }
    REPORT();
}
