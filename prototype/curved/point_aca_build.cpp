// ACA auf Quadraturpunkten (v0.64) gegen ACA auf Elementpaaren im echten Aufbau: Zeit je H-Matrix (Nahfeld-Cache vorher
// aufgebaut, wie in CurvedScatteringProblem), Rang, Speicher, Produktfehler gegen eps 1e-8 (nur mit --error), dazu das
// ganze Streuproblem (Aufbau, Loesen, sigma_ext) mit beiden Verfahren. Goldkugel, omega a = 0,5, beide Wellenzahlen.
// Bauen (aus dem Projektverzeichnis, nach dem Bau von build/):
//   g++ -std=c++17 -O3 -fopenmp -DCBEM_USE_OPENMP -Iinclude prototype/curved/point_aca_build.cpp build/libcbem.a -o point_aca_build
//   OMP_NUM_THREADS=1 ./point_aca_build 8 --error      (Ikosaederkugel mit 20 n^2 Elementen; n = 8: 1280, n = 16: 5120)
//   ./point_aca_build 16                                (alle Threads)
// Ausgabe: je Wellenzahl und Verfahren die kleinste von drei Zeiten; die Zeilen "Problem" vergleichen Aufbau und Loesen.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "cbem/hmatrix/curved_hmatrix.hpp"
#include "cbem/problems/curved_problem.hpp"

using namespace cbem;
using clk = std::chrono::steady_clock;
static double since(clk::time_point t) { return std::chrono::duration<double>(clk::now() - t).count(); }

int main(int argc, char** argv) {
    const int n = argc > 1 ? std::atoi(argv[1]) : 8;
    bool with_error = false;
    for (int i = 2; i < argc; ++i) if (!std::strcmp(argv[i], "--error")) with_error = true;
    const real om = 0.5; const Medium gold{cplx(-11, 1.2)};
    const QuadraticMesh q = quadratic_icosphere(n);
    std::printf("%zu Elemente, %d Threads\n", q.size(), omp_threads());
    for (cplx k : {Medium{}.k(om), gold.k(om)}) {
        auto t0 = clk::now();
        CurvedKernelEntries E(q, k);                                     // Nahfeld-Cache wie im Loeser
        std::printf("k = %.3f%+.3fi: Nahfeld-Cache %.2f s\n", k.real(), k.imag(), since(t0));
        std::vector<cplx> Z(E.size() * kCurvedComps * 8), yr;
        for (std::size_t i = 0; i < Z.size(); ++i) Z[i] = cplx(std::sin(0.37 * i), std::cos(0.91 * i));
        if (with_error) {
            HMatrixParams pr = curved_hmatrix_params(); pr.eps = 1e-8; pr.single_precision = false;
            CurvedHMatrix Hr(E, pr); yr.assign(E.size() * 8, cplx(0)); Hr.apply(Z, yr);
        }
        for (bool pa : {false, true}) {
            HMatrixParams p = curved_hmatrix_params(); p.point_aca = pa;
            double best = 1e300, rank = 0, mb = 0, err = -1;
            for (int rep = 0; rep < 3; ++rep) {
                CurvedHMatrix H(E, p);
                best = std::min(best, H.stats().seconds); rank = H.stats().mean_rank; mb = H.stats().bytes() / 1e6;
                if (with_error && rep == 0) {
                    std::vector<cplx> y(E.size() * 8, cplx(0)); H.apply(Z, y);
                    double num = 0, den = 0; for (std::size_t i = 0; i < y.size(); ++i) { num += std::norm(y[i] - yr[i]); den += std::norm(yr[i]); }
                    err = std::sqrt(num / den);
                }
            }
            std::printf("  %-12s: H-Matrix %.3f s (min von 3), Rang %.2f, %.0f MB", pa ? "Punkte" : "Elementpaare", best, rank, mb);
            if (err >= 0) std::printf(", Produktfehler %.2e", err);
            std::printf("\n");
        }
    }
    SolveOptions so; so.tol = 1e-8;
    double sig[2] = {0, 0};
    for (bool pa : {false, true}) {
        HMatrixParams p = curved_hmatrix_params(); p.point_aca = pa;
        auto t0 = clk::now();
        CurvedScatteringProblem P({q}, {gold}, om, Medium{}, p);
        const double tb = since(t0);
        t0 = clk::now();
        const auto r = P.solve_plane_wave(Vec3(0, 0, 1), CVec3{cplx(1), cplx(0), cplx(0)}, so);
        const double ts = since(t0);
        sig[pa] = r.sigma_ext;
        std::printf("Problem %-12s: Aufbau %.2f s (Nahfeld %.2f s), Loesen %.2f s (%d It.), sigma_ext %.12f, %.0f MB\n",
                    pa ? "Punkte" : "Elementpaare", tb, P.near_seconds(), ts, r.iterations, r.sigma_ext, P.hmatrix_bytes() / 1e6);
    }
    std::printf("sigma_ext Punkte gegen Elementpaare: %.2e relativ\n", std::abs(sig[1] / sig[0] - 1));
}
