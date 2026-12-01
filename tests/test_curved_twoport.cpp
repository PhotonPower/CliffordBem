// Zweitor auf gekruemmten Elementen (v0.76): Erzeuger B_G gegen die Normalableitung einer ebenen Welle (Ordnung in h),
// neutrale Schicht gegen den homogenen Koerper, Glasschale duenn und dick gegen Aden-Kerker (dieselben exakten Werte wie
// test_twoport), Grenzfall duenner Schicht gegen die Naeherung erster Ordnung (v0.73), chirale Schale (CD gegen
// mie_chiral_layered.py, Spiegelsymmetrie), Mehrfachschichten (Zerlegung, Oxid + Glas), Unterteilung dicker Schichten,
// zwei Koerper (Additivitaet).
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "cbem/problems/curved_layered_problem.hpp"
#include "cbem/problems/curved_problem.hpp"
#include "cbem/problems/curved_twoport_problem.hpp"
#include "cbem/sources/chiral_incidence.hpp"
#include "cbem/sources/fields.hpp"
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
            // Toleranz 1e-10: d = 0,2 (zwei Teilschichten) braucht 134 Iterationen, bei 1e-6 nur 82 (Endspurt der Konvergenz)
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
    REPORT();
}
