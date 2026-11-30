// Dipolanregung und Zerfallsraten (v0.26): Kugel aus dem Aussenmedium (Raten = 1), Goldkugel in Wasser gegen die
// Reihenloesung (tools/mie_dipole.py, radial und tangential), verdichtetes Netz bei kleinem Abstand; Fluoreszenzverstaerkung
// (v0.27) gegen Mie (Nahfeld bei der Anregung, Raten bei der Emission); chiraler Emitter (v0.32): freier Helizitaetsdipol
// (g_lum = +-2), schwach chiraler Emitter (g_lum = 4 kappa/(1 + kappa^2)), magnetischer Dipol vor Gold gegen Mie (a_n <-> b_n);
// Dipol im Pasteur-Medium (v0.69): Grenzfall chi = 0, chirale Maxwell-Gleichungen, Energiebilanz gegen free_dipole_im;
// Kraft auf den Dipol im chiralen Medium (v0.72): Rueckstoss free_dipole_recoil und Wechselwirkung mit dem Feld eines zweiten
// Dipols gegen den Fluss des Minkowski-Tensors.
#include <cmath>
#include <functional>
#include "cbem/problems/scattering_problem.hpp"
#include "cbem/sources/dipole.hpp"
#include "cbem/sources/near_field.hpp"
#include "cbem/sources/optical_force.hpp"
#include "cbem/geometry/sauter_schwab.hpp"
#include "check.hpp"
using namespace cbem;

static void test_chiral_dipole_field() {
    // chiral_dipole_field (v0.69): chi = 0 gleich dipole_field; Residuum der chiralen Maxwell-Gleichungen (Differenzen 4. Ordnung);
    // Poynting-Fluss durch Kugeln um den Dipol (verlustfrei, unabhaengig vom Radius) gleich omega/2 free_dipole_im
    const real om = 0.7; const Vec3 r0(0.1, -0.2, 0.3);
    const CVec3 p{0.3, cplx(0, 1), 0.5}, md{cplx(0.2, -0.1), 0.4, cplx(0, 0.3)}, z3{};
    const cplx I1(0, 1);
    double e0 = 0, res = 0, en = 0;
    {
        const Medium a{2.25, 1.3, 0.0}; const Vec3 x(0.9, 0.4, -0.7); CVec3 E1, H1, E2, H2;
        for (const CVec3* mm : {&z3, &md}) {
            dipole_field(a, om, r0, p, x, E1, H1, *mm); chiral_dipole_field(a, om, r0, p, x, E2, H2, *mm);
            for (int c = 0; c < 3; ++c) e0 = std::max(e0, std::max(std::abs(E1[c] - E2[c]) / std::abs(E1[c]), std::abs(H1[c] - H2[c]) / std::abs(H1[c])));
        }
    }
    const Medium m{2.25, 1.3, 0.25};
    for (const CVec3* mm : {&z3, &md}) {
        for (const Vec3& x : {Vec3(0.9, 0.4, -0.7), Vec3(-0.2, 0.1, 0.6), Vec3(2.0, -1.0, 1.5)}) {
            const real h = 1e-3, o[4] = {-2, -1, 1, 2}; CVec3 dE[3], dH[3];
            for (int d = 0; d < 3; ++d) {
                CVec3 Ea[4], Ha[4];
                for (int q = 0; q < 4; ++q) { Vec3 y = x; (d == 0 ? y.x : d == 1 ? y.y : y.z) += o[q] * h; chiral_dipole_field(m, om, r0, p, y, Ea[q], Ha[q], *mm); }
                for (int c = 0; c < 3; ++c) {
                    dE[d][c] = (Ea[0][c] - 8.0 * Ea[1][c] + 8.0 * Ea[2][c] - Ea[3][c]) / (12 * h);
                    dH[d][c] = (Ha[0][c] - 8.0 * Ha[1][c] + 8.0 * Ha[2][c] - Ha[3][c]) / (12 * h);
                }
            }
            CVec3 E, H; chiral_dipole_field(m, om, r0, p, x, E, H, *mm);
            const CVec3 cE{dE[1][2] - dE[2][1], dE[2][0] - dE[0][2], dE[0][1] - dE[1][0]}, cH{dH[1][2] - dH[2][1], dH[2][0] - dH[0][2], dH[0][1] - dH[1][0]};
            double n = 0, d = 0;
            for (int c = 0; c < 3; ++c) {
                const cplx r1 = cE[c] - I1 * om * (m.mu * H[c] - I1 * m.chi * E[c]), r2 = cH[c] + I1 * om * (m.eps * E[c] + I1 * m.chi * H[c]);
                d += std::norm(r1) + std::norm(r2); n += std::norm(cE[c]) + std::norm(cH[c]);
            }
            res = std::max(res, std::sqrt(d / n));
        }
        for (real R : {0.5, 3.0}) {
            std::vector<real> ct, wt; gauss_legendre01(48, ct, wt); double P = 0; const int nph = 96;
            for (std::size_t i = 0; i < ct.size(); ++i) {
                const real c = 2 * ct[i] - 1, sn = std::sqrt(1 - c * c);
                for (int j = 0; j < nph; ++j) {
                    const real ph = 2 * pi * (j + 0.5) / nph; const Vec3 nn(sn * std::cos(ph), sn * std::sin(ph), c);
                    CVec3 E, H; chiral_dipole_field(m, om, r0, p, r0 + nn * R, E, H, *mm);
                    const CVec3 S{E[1] * std::conj(H[2]) - E[2] * std::conj(H[1]), E[2] * std::conj(H[0]) - E[0] * std::conj(H[2]), E[0] * std::conj(H[1]) - E[1] * std::conj(H[0])};
                    P += 2 * wt[i] * (2 * pi / nph) * R * R * 0.5 * std::real(S[0] * nn.x + S[1] * nn.y + S[2] * nn.z);
                }
            }
            en = std::max(en, std::abs(P / (0.5 * om * free_dipole_im(m, om, p, *mm)) - 1));
        }
    }
    real Pp, Pm; free_dipole_im(m, om, p, z3, &Pp, &Pm);
    const real kp = om * (1.5 * std::sqrt(1.3) + 0.25), km = om * (1.5 * std::sqrt(1.3) - 0.25);
    const real gl = 2 * (Pp - Pm) / (Pp + Pm), glx = 2 * (kp * kp - km * km) / (kp * kp + km * km);
    std::printf("  chiraler Dipol: chi = 0 gegen dipole_field %.1e, Maxwell-Residuum %.1e, Energiebilanz %.1e, g_lum frei %.4f (%.4f)\n", e0, res, en, gl, glx);
    CHECK(e0 < 1e-13, "chiral_dipole_field bei chi = 0 weicht ab: %.1e", e0);
    CHECK(res < 1e-8, "chiral_dipole_field verletzt die chiralen Maxwell-Gleichungen: %.1e", res);
    CHECK(en < 1e-12, "Energiebilanz des chiralen Dipols: %.1e", en);
    CHECK(std::abs(gl - glx) < 1e-12, "g_lum des linearen Dipols im chiralen Medium: %.6f statt %.6f", gl, glx);
}

static void test_chiral_dipole_force() {
    const real om = 0.7; const Vec3 x1(0.1, -0.2, 0.3), x2(0.9, 0.5, -0.4);
    const CVec3 pc{1.0, cplx(0, 1), 0.0}, p1{0.3, cplx(0, 1), 0.5}, m1{cplx(0.2, -0.1), 0.4, cplx(0, 0.3)}, z3{};
    const CVec3 p2{1.0, 0.2, cplx(-0.4, 0.3)}, m2{0.0, cplx(0.5, 0.1), 0.2};
    std::vector<real> ct, wt; gauss_legendre01(64, ct, wt); const int nph = 128;
    auto flux = [&](const Medium& m, const Vec3& c0, real R, const std::function<void(const Vec3&, CVec3&, CVec3&)>& f) {
        Vec3 F(0, 0, 0);
        for (std::size_t i = 0; i < ct.size(); ++i) {
            const real c = 2 * ct[i] - 1, sn = std::sqrt(1 - c * c);
            for (int j = 0; j < nph; ++j) {
                const real ph = 2 * pi * (j + 0.5) / nph; const Vec3 nn(sn * std::cos(ph), sn * std::sin(ph), c);
                CVec3 E, H; f(c0 + nn * R, E, H); F = F + stress_dot_normal(E, H, nn, m) * (2 * wt[i] * (2 * pi / nph) * R * R);
            }
        }
        return F;
    };
    double er = 0, ei = 0, e0 = 0;
    for (const Medium& m : {Medium{2.25, 1.3, 0.25}, Medium{2.25, 1.3, 0.0}}) {
        // Rueckstoss: Tensorfluss des freien Dipols = -Pi (Radius 0,5 und 3; zirkular, allgemein, mit magnetischem Anteil)
        for (int cs = 0; cs < 3; ++cs) {
            const CVec3& pp = cs == 0 ? pc : p1; const CVec3& mm = cs == 2 ? m1 : z3;
            const Vec3 Pi = free_dipole_recoil(m, om, pp, mm);
            const real scale = 0.5 * om * free_dipole_im(m, om, pp, mm) * std::real(std::sqrt(m.eps * m.mu));   // P n (c = 1)
            for (real R : {0.5, 3.0}) {
                const Vec3 F = flux(m, x1, R, [&](const Vec3& x, CVec3& E, CVec3& H) { chiral_dipole_field(m, om, x1, pp, x, E, H, mm); });
                er = std::max(er, norm(F + Pi) / scale);
            }
        }
        // Wechselwirkung: Fluss durch eine Kugel nur um x1 = 1/2 Re[p1 grad E2* + m1 grad H2*] - Pi(1)
        const Vec3 F = flux(m, x1, 0.2, [&](const Vec3& x, CVec3& E, CVec3& H) {
            CVec3 E1, H1; chiral_dipole_field(m, om, x1, p1, x, E1, H1, m1); chiral_dipole_field(m, om, x2, p2, x, E, H, m2);
            for (int c = 0; c < 3; ++c) { E[c] += E1[c]; H[c] += H1[c]; } });
        const real h = 1e-3, o[4] = {-2, -1, 1, 2}, wq[4] = {1, -8, 8, -1}; real G[3];
        for (int d = 0; d < 3; ++d) {
            CVec3 dE{}, dH{};
            for (int q = 0; q < 4; ++q) {
                Vec3 y = x1; (d == 0 ? y.x : d == 1 ? y.y : y.z) += o[q] * h; CVec3 E, H; chiral_dipole_field(m, om, x2, p2, y, E, H, m2);
                for (int c = 0; c < 3; ++c) { dE[c] += wq[q] / (12 * h) * E[c]; dH[c] += wq[q] / (12 * h) * H[c]; }
            }
            cplx sm = 0; for (int c = 0; c < 3; ++c) sm += p1[c] * std::conj(dE[c]) + m1[c] * std::conj(dH[c]);
            G[d] = 0.5 * std::real(sm);
        }
        const Vec3 Pi = free_dipole_recoil(m, om, p1, m1);
        ei = std::max(ei, norm(F - Vec3(G[0] - Pi.x, G[1] - Pi.y, G[2] - Pi.z)) / norm(F));
        if (m.chi == 0.0) {                                               // achiral: Rueckstoss wie emitter_force
            const CVec3 mc{std::conj(m1[0]), std::conj(m1[1]), std::conj(m1[2])};
            const CVec3 pxm{p1[1] * mc[2] - p1[2] * mc[1], p1[2] * mc[0] - p1[0] * mc[2], p1[0] * mc[1] - p1[1] * mc[0]};
            const real k = std::real(m.k(om)), c = om * k * k * k / (12 * pi);
            e0 = norm(Pi - Vec3(c * std::real(pxm[0]), c * std::real(pxm[1]), c * std::real(pxm[2]))) / norm(Pi);
        }
    }
    std::printf("  Dipolkraft im chiralen Medium: Rueckstoss gegen Tensorfluss %.1e, Wechselwirkung %.1e, achiral wie emitter_force %.1e\n", er, ei, e0);
    CHECK(er < 1e-12, "free_dipole_recoil weicht vom Tensorfluss ab: %.1e", er);
    CHECK(ei < 1e-10, "Dipolkraft (Wechselwirkung) weicht vom Tensorfluss ab: %.1e", ei);
    CHECK(e0 < 1e-13, "free_dipole_recoil achiral ungleich (omega k^3/12 pi) Re(p x m*): %.1e", e0);
}

int main() {
    test_chiral_dipole_force();
    test_chiral_dipole_field();
    const Medium gold{cplx(-11, 1.2), 1.0, 0.0}, water{1.7689, 1.0, 0.0};
    HMatrixParams hp; hp.eps = 1e-8; SolveOptions so; so.tol = 1e-10;
    const CVec3 pr{1.0, 0.0, 0.0}, pt{0.0, 0.0, 1.0};
    auto rates = [&](const TriangleMesh& m, const Medium& core, real r0, const CVec3& p) {
        ScatteringProblem P({m}, {core}, 0.5, water, hp); const Vec3 x0(r0, 0, 0);
        const auto b = project_dipole(P.mesh(), water, 0.5, x0, p); const auto r = P.solve_rhs(b, so);
        return dipole_rates(P.mesh(), r.h, b, water, 0.5, x0, p); };
    // 1. Kugel aus dem Aussenmedium: keine Aenderung der Raten
    {
        const auto R = rates(make_icosphere(4), water, 1.3, pt);
        std::printf("  Kugel aus dem Aussenmedium: gamma_tot %.8f, gamma_rad %.8f\n", R.total, R.radiative);
        CHECK(std::abs(R.total - 1) < 1e-8 && std::abs(R.radiative - 1) < 1e-6, "Raten ohne Streuer nicht 1");
    }
    // 2. Goldkugel, Abstand 1 Radius (r0 = 2), gleichmaessiges Netz n = 8, gegen die Reihenloesung
    {
        const real ref[2][2] = {{3.236070, 2.967922}, {0.608173, 0.549501}};   // {gesamt, strahlend} radial, tangential
        for (int o = 0; o < 2; ++o) {
            const auto R = rates(make_icosphere(8), gold, 2.0, o == 0 ? pr : pt);
            std::printf("  r0 = 2, %s: gamma_tot %.4f (Ref %.4f, %+.1f %%), gamma_rad %.4f (Ref %.4f, %+.1f %%)\n", o == 0 ? "radial    " : "tangential",
                        R.total, ref[o][0], 100 * (R.total / ref[o][0] - 1), R.radiative, ref[o][1], 100 * (R.radiative / ref[o][1] - 1));
            CHECK(std::abs(R.total / ref[o][0] - 1) < 0.03 && std::abs(R.radiative / ref[o][1] - 1) < 0.03, "Raten bei r0 = 2 weichen ab");
        }
    }
    // 3. kleiner Abstand (d = 0,25): verdichtetes Netz trifft die Gesamtrate deutlich besser als das gleichmaessige
    {
        const real ref_t = 23.010256;                                         // radial, gesamt
        const auto U = rates(make_icosphere(8), gold, 1.25, pr), G = rates(make_icosphere_graded(8, Vec3(1, 0, 0), 0.3), gold, 1.25, pr);
        std::printf("  d = 0,25, radial: gleichmaessig %+.1f %%, verdichtet %+.1f %%\n", 100 * (U.total / ref_t - 1), 100 * (G.total / ref_t - 1));
        CHECK(std::abs(G.total / ref_t - 1) < 0.05, "verdichtetes Netz zu ungenau");
        CHECK(std::abs(G.total / ref_t - 1) < 0.3 * std::abs(U.total / ref_t - 1), "Verdichtung verbessert nichts");
    }
    // 4. Fluoreszenzverstaerkung, Emitter bei r0 = 1,5 (d = 0,5), Anregung x-polarisiert entlang z, q0 = 0,1 (Mie: 33,933)
    {
        const TriangleMesh m = make_icosphere_graded(8, Vec3(1, 0, 0), 0.5);
        ScatteringProblem P({m}, {gold}, 0.5, water, hp); const Vec3 x0(1.5, 0, 0), d(0, 0, 1); const CVec3 pe{1.0, 0.0, 0.0};
        const auto re = P.solve_plane_wave(d, pe, so);
        const auto nf = exterior_near_field(P.mesh(), re.h, water, 0.5, d, pe, {x0});
        real exc[3]; for (int a = 0; a < 3; ++a) exc[a] = std::norm(nf[0].E[a]);
        DipoleRates R[3];
        for (int a = 0; a < 3; ++a) {
            CVec3 p{0.0, 0.0, 0.0}; p[a] = 1.0;
            const auto b = project_dipole(P.mesh(), water, 0.5, x0, p); const auto r = P.solve_rhs(b, so);
            R[a] = dipole_rates(P.mesh(), r.h, b, water, 0.5, x0, p);
        }
        const real F = fluorescence_enhancement(exc, R, 0.1), Fx = 33.932694;
        std::printf("  Fluoreszenz (q0 = 0,1): Anregung %.3f (Mie 7.936), F/F0 %.3f (Mie %.3f, %+.1f %%)\n", exc[0], F, Fx, 100 * (F / Fx - 1));
        CHECK(std::abs(F / Fx - 1) < 0.06, "Fluoreszenzverstaerkung weicht von Mie ab");
        CHECK(std::abs(R[1].total / R[2].total - 1) < 0.02, "Kugelsymmetrie der tangentialen Raten verletzt");
    }
    // 5. chiraler Emitter
    {
        const real smu = std::sqrt(1.0 / 1.7689);                                // sqrt(mu/eps) in Wasser
        auto rates_m = [&](const TriangleMesh& m, const Medium& core, real r0, const CVec3& p, const CVec3& md) {
            ScatteringProblem P({m}, {core}, 0.5, water, hp); const Vec3 x0(r0, 0, 0);
            const auto b = project_dipole(P.mesh(), water, 0.5, x0, p, 24, md); const auto r = P.solve_rhs(b, so);
            return dipole_rates(P.mesh(), r.h, b, water, 0.5, x0, p, 40, md); };
        for (int sg : {+1, -1}) {                                               // m = sg i sqrt(mu/eps) p: rein eine Helizitaet
            const auto R = rates_m(make_icosphere(4), water, 1.3, pt, CVec3{0.0, 0.0, cplx(0, sg * smu)});
            std::printf("  Helizitaetsdipol (%+d): g_lum %.6f, Raten %.6f / %.6f\n", sg, R.glum, R.total, R.radiative);
            CHECK(std::abs(std::abs(R.glum) - 2) < 1e-6 && R.glum * sg < 0, "Helizitaetsdipol strahlt nicht rein");
            CHECK(std::abs(R.total - 1) < 1e-8 && std::abs(R.radiative - 1) < 1e-6, "Raten des Helizitaetsdipols ohne Streuer nicht 1");
        }
        const real kap = 0.01; const auto K = rates_m(make_icosphere(4), water, 1.3, pt, CVec3{0.0, 0.0, cplx(0, kap * smu)});
        CHECK(std::abs(std::abs(K.glum_free) - 4 * kap / (1 + kap * kap)) < 1e-8, "g_lum des schwach chiralen Emitters falsch");
        CHECK(std::abs(K.rad_plus + K.rad_minus - K.radiative) < 1e-10, "Helizitaetsanteile summieren sich nicht");
        const auto Mg = rates_m(make_icosphere(8), gold, 2.0, CVec3{}, pt);        // magnetischer Dipol tangential, r0 = 2
        const real mt = 1.969990, mr = 1.863432;                               // Mie (a_n <-> b_n): gesamt, strahlend
        std::printf("  magnetischer Dipol tangential, r0 = 2: gamma_tot %.4f (Mie %.4f), gamma_rad %.4f (Mie %.4f)\n", Mg.total, mt, Mg.radiative, mr);
        CHECK(std::abs(Mg.total / mt - 1) < 0.02 && std::abs(Mg.radiative / mr - 1) < 0.02, "magnetischer Dipol weicht von Mie ab");
    }
    REPORT();
}
