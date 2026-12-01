#include "cbem/solvers/gmres.hpp"
#include <random>
#include "check.hpp"
using namespace cbem;
int main() {
    const int n = 60; std::mt19937 g(5); std::normal_distribution<real> nd;
    std::vector<cplx> A(n * n); for (auto& v : A) v = cplx(nd(g), nd(g)) * 0.1;
    for (int i = 0; i < n; ++i) A[i * n + i] += cplx(2.0, 0.5);
    LinOp op = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { y.assign(n, 0); for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) y[i] += A[i * n + j] * x[j]; };
    LinOp diag = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { y.resize(n); for (int i = 0; i < n; ++i) y[i] = x[i] / A[i * n + i]; };
    std::vector<cplx> xt(n), b; for (auto& v : xt) v = cplx(nd(g), nd(g)); op(xt, b);
    const std::vector<const LinOp*> precs = {nullptr, &diag};
    for (int restart : {10, 100}) for (const LinOp* M : precs) {
        std::vector<cplx> x; GmresResult r = gmres(op, b, x, M, 1e-10, restart, 500);
        real e = 0, s = 0; for (int i = 0; i < n; ++i) { e += std::norm(x[i] - xt[i]); s += std::norm(xt[i]); }
        std::printf("  Neustart %d, %s: %d It., Residuum %.1e, Fehler %.1e\n", restart, M ? "mit Vork." : "ohne     ", r.iterations, r.rel_residual, std::sqrt(e / s));
        CHECK(r.converged && std::sqrt(e / s) < 1e-8, "GMRES nicht konvergiert");
    }
    // flexibles GMRES (v0.80): mit festem linearem Vorkonditionierer gleich gmres; mit veraenderlichem (innere GMRES-Schritte) konvergent
    for (int restart : {10, 100}) {
        std::vector<cplx> x1, x2; const GmresResult r1 = gmres(op, b, x1, &diag, 1e-10, restart, 500), r2 = fgmres(op, b, x2, diag, 1e-10, restart, 500);
        real e = 0, s = 0; for (int i = 0; i < n; ++i) { e += std::norm(x1[i] - x2[i]); s += std::norm(x1[i]); }
        std::printf("  FGMRES mit festem Vorkonditionierer, Neustart %d: %d / %d It., Abstand %.1e\n", restart, r2.iterations, r1.iterations, std::sqrt(e / s));
        CHECK(r2.converged && r2.iterations == r1.iterations && std::sqrt(e / s) < 1e-9, "FGMRES weicht von GMRES ab");
    }
    {
        LinOp inner = [&](const std::vector<cplx>& v, std::vector<cplx>& z) { z.clear(); gmres(op, v, z, &diag, 1e-14, 3, 3); };
        std::vector<cplx> x; const GmresResult r = fgmres(op, b, x, inner, 1e-10, 50, 500);
        real e = 0, s = 0; for (int i = 0; i < n; ++i) { e += std::norm(x[i] - xt[i]); s += std::norm(xt[i]); }
        std::printf("  FGMRES mit innerem GMRES (3 Schritte): %d It., Fehler %.1e\n", r.iterations, std::sqrt(e / s));
        CHECK(r.converged && std::sqrt(e / s) < 1e-8, "FGMRES mit innerer Loesung nicht konvergiert");
    }
    REPORT();
}
