// Calderon-Vorkonditionierer fuer T_1 = 1/2 (1 + E_2) + 1/2 (1 - E_1) J_G auf gekruemmten Elementen (Messung nach v0.80):
//   M = 1/2 [(1 + J_G^{-1}) - E (J_G^{-1} - 1)] = 1/2 (1 + E) + 1/2 (1 - E) J_G^{-1},  E = E_2 oder E_1,
// die exakte Inverse von T_1, wenn E_1 = E_2 = E mit E^2 = 1 und J mit E vertauschte (tut es nicht, siehe calderon_symbol.py).
// Vergleich der Iterationen mit dem lokalen Vorkonditionierer 2 (1 + J_G)^{-1}; je Iteration kostet M eine E-Anwendung mehr (etwa
// 1,5-fach). Ergebnis: bei Metallen mehr Iterationen (Gold 26 -> 50), bei Glas 10 -> 8 -- kein Gewinn (docs/results_curved.md).
// Aufruf: calderon_precond n Re(eps) Im(eps) omega [eps_aussen]
// Bauen (aus dem Projektverzeichnis, nach dem Bau von build/):
//   g++ -std=c++17 -O3 -fopenmp -DCBEM_USE_OPENMP -Iinclude prototype/curved/calderon_precond.cpp build/libcbem.a -o calderon_precond
#include <cstdio>
#include <cstdlib>
#include "cbem/linalg/dense.hpp"
#include "cbem/operators/curved_operators.hpp"
#include "cbem/problems/curved_problem.hpp"
using namespace cbem;
static std::vector<cplx> inv24(const std::vector<cplx>& A) {
    Matrix M(24, 24); for (int r = 0; r < 24; ++r) for (int c = 0; c < 24; ++c) M(r, c) = A[r * 24 + c];
    std::vector<std::size_t> piv; lu_factor(M, piv); std::vector<cplx> I(576);
    for (int c = 0; c < 24; ++c) { std::vector<cplx> e(24, 0); e[c] = 1; lu_solve(M, piv, e.data()); for (int r = 0; r < 24; ++r) I[r * 24 + c] = e[r]; }
    return I;
}
int main(int argc, char** argv) {
    const int n = std::atoi(argv[1]); const cplx eps(std::atof(argv[2]), std::atof(argv[3])); const real om = std::atof(argv[4]); const real eout = argc > 5 ? std::atof(argv[5]) : 1.0;
    const QuadraticMesh m = quadratic_icosphere(n);
    const Medium in{eps, 1.0, 0.0}, out{eout, 1.0, 0.0};
    CurvedKernelEntries e1(m, in.k(om)), e2(m, out.k(om));
    CurvedHMatrix h1(e1), h2(e2);
    CurvedCauchyOperator E1(m, h1), E2(m, h2);
    const auto S = curved_psi_matrices(m);
    CurvedTransmissionOperator T(m, S, E1, E2, std::vector<Medium>(m.size(), in), out);
    std::vector<std::vector<cplx>> Jinv(m.size()); for (std::size_t t = 0; t < m.size(); ++t) Jinv[t] = inv24(T.JG()[t]);
    const Vec3 d(0, 0, 1); const CVec3 px{1.0, 0.0, 0.0};
    const auto b = project_plane_wave_curved(m, out.k(om), out.eps, d, px);
    LinOp A = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T.apply(x, y); };
    LinOp Ml = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T.precondition(x, y); };
    auto cald = [&](const BoundaryOperator& E) {
        return LinOp([&](const std::vector<cplx>& x, std::vector<cplx>& y) {
            std::vector<cplx> jx, w, Ew; curved_block_apply(Jinv, x, jx);
            w.resize(x.size()); for (std::size_t i = 0; i < x.size(); ++i) w[i] = jx[i] - x[i];
            E.apply(w, Ew);
            y.resize(x.size()); for (std::size_t i = 0; i < x.size(); ++i) y[i] = 0.5 * (x[i] + jx[i] - Ew[i]);
        }); };
    const LinOp M2 = cald(E2), M1 = cald(E1);
    double s0 = 0;
    for (real tol : {1e-6, 1e-10}) {
        std::vector<cplx> x0, x1, x2;
        const auto r0 = gmres(A, b, x0, &Ml, tol, 300, 3000), r2 = gmres(A, b, x2, &M2, tol, 300, 3000), r1 = gmres(A, b, x1, &M1, tol, 300, 3000);
        std::vector<cplx> hs(b.size()); auto sig = [&](const std::vector<cplx>& x) { for (std::size_t i = 0; i < b.size(); ++i) hs[i] = x[i] - b[i]; return extinction_cross_section_curved(m, hs, out.k(om), out.eps, d, px); };
        if (tol == 1e-10) s0 = sig(x0);
        std::printf("n=%d eps %.2f%+.2fi om %.2f tol %.0e: lokal %d It., Calderon(E2) %d It., Calderon(E1) %d It.; sigma rel. %.1e / %.1e\n", n, eps.real(), eps.imag(), om, tol,
                    r0.iterations, r2.iterations, r1.iterations, s0 ? std::abs(sig(x2) / s0 - 1) : 0.0, s0 ? std::abs(sig(x1) / s0 - 1) : 0.0);
        std::fflush(stdout);
    }
}
