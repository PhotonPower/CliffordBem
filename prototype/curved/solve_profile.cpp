// Loesen gekruemmter Elemente: Wohin geht die Zeit? (Phase C der Arbeitsanweisung, nur Messung, nichts umgebaut.)
// Goldkugel (eps = -11 + 1,2i), omega a = 0,5, Ikosaederkugel mit 20 n^2 Elementen, Voreinstellungen des Loesers
// (curved_hmatrix_params(), GMRES mit Blockvorkonditionierer, Toleranz 1e-8).
// Bauen (aus dem Projektverzeichnis, nach dem Bau von build/):
//   g++ -std=c++17 -O3 -fopenmp -DCBEM_USE_OPENMP -Iinclude prototype/curved/solve_profile.cpp build/libcbem.a -o solve_profile
//   ./solve_profile 16 1 2 4 8 16 32      (n, danach die Threadzahlen; Aufbau und Loesen nur fuer die erste und letzte)
// Ausgabe:
//   1. Aufbau und Loesen (Iterationen, Zeit je Iteration) fuer die erste und die letzte Threadzahl,
//   2. Zeit eines Produkts CurvedHMatrix::apply je Wellenzahl (Median von 15), Speicher, effektive Bandbreite, Kopiertest,
//   3. Anteile einer Iteration: H-Matrix-Produkt (beide Wellenzahlen), Cauchy-Operator ohne H-Matrix (Lb-Abbildung),
//      Transmissionsabbildung J_G, Vorkonditionierer P, GMRES-Rest (Orthogonalisierung u. a.),
//   4. Skalierung des Produkts mit der Threadzahl.
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "cbem/hmatrix/curved_hmatrix.hpp"
#include "cbem/problems/curved_problem.hpp"

using namespace cbem;
using clk = std::chrono::steady_clock;
static double since(clk::time_point t) { return std::chrono::duration<double>(clk::now() - t).count(); }

template <class F> static double median_time(F f, int reps) {
    f();                                                   // Aufwaermen
    std::vector<double> t;
    for (int i = 0; i < reps; ++i) { auto t0 = clk::now(); f(); t.push_back(since(t0)); }
    std::sort(t.begin(), t.end());
    return t[t.size() / 2];
}

// Kopiertest: 2 GB nach 2 GB mit allen aktuellen Threads; Bandbreite = gelesene + geschriebene Bytes / Zeit
static double copy_bandwidth() {
    const std::size_t n = (std::size_t(1) << 28);          // 2^28 double = 2 GB je Feld
    std::vector<double> a(n, 1.0), b(n, 0.0);
    auto run = [&] {
#pragma omp parallel for schedule(static)
        for (long i = 0; i < static_cast<long>(n); ++i) b[i] = a[i];
    };
    const double t = median_time(run, 5);
    return 2.0 * n * sizeof(double) / t / 1e9;
}

int main(int argc, char** argv) {
    const int n = argc > 1 ? std::atoi(argv[1]) : 8;
    std::vector<int> thr;
    for (int i = 2; i < argc; ++i) thr.push_back(std::atoi(argv[i]));
    if (thr.empty()) thr = {1, omp_get_max_threads()};
    const real om = 0.5; const Medium gold{cplx(-11, 1.2)};
    const QuadraticMesh q = quadratic_icosphere(n);
    const std::size_t N = q.size();
    std::printf("n = %d: %zu Elemente, %zu Unbekannte, Threads:", n, N, 24 * N);
    for (int t : thr) std::printf(" %d", t);
    std::printf("\n");

    SolveOptions so; so.tol = 1e-8;
    std::unique_ptr<CurvedScatteringProblem> P;
    const cplx ks[2] = {Medium{}.k(om), gold.k(om)};
    const int reps = 15;

    // --- 1. Aufbau und Loesen
    for (std::size_t ti = 0; ti < thr.size(); ++ti) {
        if (ti != 0 && ti + 1 != thr.size()) continue;
        omp_set_num_threads(thr[ti]);
        P.reset();
        auto t0 = clk::now();
        P = std::make_unique<CurvedScatteringProblem>(std::vector<QuadraticMesh>{q}, std::vector<Medium>{gold}, om, Medium{}, curved_hmatrix_params());
        const double tb = since(t0);
        const Vec3 d(0, 0, 1); const CVec3 pol{cplx(1), cplx(0), cplx(0)};
        t0 = clk::now();
        const auto b = project_plane_wave_curved(q, ks[0], 1.0, d, pol);
        const double trhs = since(t0);
        t0 = clk::now();
        const auto r = P->solve_rhs(b, so);
        const double ts = since(t0);
        std::printf("[1] %2d Threads: Aufbau %.2f s (davon Nahfeld %.2f s), rechte Seite %.2f s, Loesen %.2f s, %d Iterationen, "
                    "%.3f s je Iteration, Residuum %.1e, H-Matrizen %.0f MB\n",
                    thr[ti], tb, P->near_seconds(), trhs, ts, r.iterations, ts / r.iterations, (double)r.residual, P->hmatrix_bytes() / 1e6);
        std::fflush(stdout);
    }

    // --- H-Matrizen und Cauchy-Operatoren getrennt (gleiche Voreinstellung, Aufbau mit allen Threads)
    omp_set_num_threads(thr.back());
    std::unique_ptr<CurvedKernelEntries> E[2];
    std::unique_ptr<CurvedHMatrix> H[2];
    std::unique_ptr<CurvedCauchyOperator> C[2];
    for (int w = 0; w < 2; ++w) {
        E[w] = std::make_unique<CurvedKernelEntries>(q, ks[w]);
        H[w] = std::make_unique<CurvedHMatrix>(*E[w]);
        C[w] = std::make_unique<CurvedCauchyOperator>(q, *H[w]);
    }
    const std::size_t NI = 3 * N;                          // Indizes (psi-Basis): H-Matrix und Cauchy-Operator arbeiten mit 3 N
    std::vector<cplx> Z(NI * kCurvedComps * 8), Y(NI * 8), X24(24 * N), Y24(24 * N);
    for (std::size_t i = 0; i < Z.size(); ++i) Z[i] = cplx(std::sin(0.37 * i), std::cos(0.91 * i));
    for (std::size_t i = 0; i < X24.size(); ++i) X24[i] = cplx(std::sin(0.23 * i), std::cos(0.57 * i));

    // --- 2. Speicher und Bandbreite
    std::printf("[2] Speicher je Wellenzahl (aussen / innen):\n");
    for (int w = 0; w < 2; ++w) {
        const HStats& s = H[w]->stats();
        const double bd = s.entries_dense * s.entry_bytes, bl = s.entries_lowrank * s.entry_bytes;
        std::printf("    k = %.3f%+.3fi: dicht %.0f MB (%zu Bloecke), Niedrigrang %.0f MB (%zu Bloecke, Rang %.1f), %.0f B je Eintrag\n",
                    ks[w].real(), ks[w].imag(), bd / 1e6, s.n_dense, bl / 1e6, s.n_lowrank, s.mean_rank, s.entry_bytes);
    }
    for (std::size_t ti = 0; ti < thr.size(); ++ti) {
        omp_set_num_threads(thr[ti]);
        std::printf("    Kopiertest %2d Threads: %.1f GB/s\n", thr[ti], copy_bandwidth());
    }

    // --- 3./4. Produkt, Anteile, Skalierung je Threadzahl
    std::printf("[3/4] Zeiten in ms je Aufruf (Median von %d):\n", reps);
    std::printf("    Thr | H aussen | H innen | Cauchy-Rest aussen | J_G | Precond | T.apply gesamt | H-Anteil | GB/s (H-Produkt)\n");
    double t1 = 0;
    for (std::size_t ti = 0; ti < thr.size(); ++ti) {
        omp_set_num_threads(thr[ti]);
        double th[2], tc[2];
        for (int w = 0; w < 2; ++w) {
            th[w] = median_time([&] { std::fill(Y.begin(), Y.end(), cplx(0)); H[w]->apply(Z, Y); }, reps);
            tc[w] = median_time([&] { C[w]->apply(X24, Y24); }, reps);
        }
        const double tj = median_time([&] { P->T().apply_J(X24, Y24); }, reps);
        const double tp = median_time([&] { P->T().precondition(X24, Y24); }, reps);
        const double tt = median_time([&] { P->T().apply(X24, Y24); }, reps);
        const double bytes = H[0]->stats().bytes() + H[1]->stats().bytes();
        const double hsum = th[0] + th[1];
        std::printf("    %3d | %8.1f | %7.1f | %18.1f | %3.1f | %7.1f | %14.1f | %7.0f%% | %.1f\n", thr[ti], 1e3 * th[0], 1e3 * th[1],
                    1e3 * (tc[0] - th[0]), 1e3 * tj, 1e3 * tp, 1e3 * tt, 100 * hsum / tt, bytes / hsum / 1e9);
        if (ti == 0) t1 = hsum;
        std::printf("        Skalierung des Produkts (beide H): %.1f ms, Beschleunigung %.2f gegen %d Thread(s)\n", 1e3 * hsum, t1 / hsum, thr[0]);
        std::fflush(stdout);
    }
}
