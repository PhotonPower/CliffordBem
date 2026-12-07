// Konvergenz der Impulsbilanzen aus test_curved_layered (11b-d) mit dem Netz n (20 n^2 Elemente je Flaeche) und der Quadratur der
// Kraftflaeche (force_on_sphere mit ntheta = 32...256, force_on_offset mit Abstand 0,1 und 0,05). Ergebnis in docs/results_curved.md.
// Bauen (aus dem Projektverzeichnis, nach dem Bau von build/):
//   g++ -std=c++17 -O3 -fopenmp -DCBEM_USE_OPENMP -Iinclude prototype/curved/impulsbilanz_konvergenz.cpp build/libcbem.a -o impuls
//   OMP_NUM_THREADS=12 ./impuls 6        (n = 4, 6, 8: 320, 720, 1280 Elemente je Flaeche)
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "cbem/problems/curved_layered_problem.hpp"
#include "cbem/sources/curved_near_field.hpp"
#include "cbem/sources/fields.hpp"
using namespace cbem;
int main(int argc, char** argv) {
    const int n = std::atoi(argv[1]);                     // Netz
    const real om = 0.5; const Medium gold{cplx(-11, 1.2)}, glass{2.25};
    SolveOptions so; so.tol = 1e-10;
    const Medium water{1.7689, 1.0, 0.0}, host{1.7689, 1.0, 0.05};
    const CVec3 pt{1.0, cplx(0, 0.5), 0.3};
    // (c) Dipol in der Schale
    { CurvedLayeredGeometry g(water); add_layered_body(g, {quadratic_icosphere(n, 1.2), quadratic_icosphere(n)}, {glass, gold});
      CurvedLayeredScatteringProblem P(g, om); const Vec3 x0(0,0,1.1);
      auto r = P.solve_dipole(x0, pt, CVec3{}, so); auto nf = P.dipole_field_evaluator(r.h, x0, pt); Vec3 Pi = P.radiated_momentum(r.h, x0, pt);
      for (int nt : {32, 64, 128, 256}) { Vec3 Fs = force_on_sphere(nf, water, Vec3(0,0,0), 1.5, nt);
        std::printf("(c) n=%d ntheta=%3d: |Fs+Pi|/|Pi| %.2e  (|Fs| %.4e, |Pi| %.4e, Fs.z %.4e Pi.z %.4e)\n", n, nt, norm(Fs+Pi)/norm(Pi), norm(Fs), norm(Pi), Fs[2], Pi[2]); std::fflush(stdout); } }
    // (d) chirales Wasser, Glaskugel, Parallelflaeche
    { CurvedLayeredGeometry g2(host); add_body(g2, quadratic_icosphere(n), glass); CurvedLayeredScatteringProblem Q(g2, om);
      const Vec3 x0(0,0,1.3); auto r2 = Q.solve_dipole(x0, pt, CVec3{}, so); auto nf = Q.dipole_field_evaluator(r2.h, x0, pt);
      Vec3 Fe = Q.emitter_force(r2.h, x0, pt), Pi = Q.radiated_momentum(r2.h, x0, pt);
      for (real dl : {0.1, 0.05}) { Vec3 Fb = force_on_offset(nf, host, Q.exterior_mesh().flat, dl);
        std::printf("(d) n=%d delta=%.2f: |Fb+Fe+Pi|/max %.2e (|Fb| %.4e |Fe| %.4e |Pi| %.4e) z: %.5e %.5e %.5e\n", n, dl, norm(Fb+Fe+Pi)/std::max(norm(Fb),std::max(norm(Fe),norm(Pi))), norm(Fb), norm(Fe), norm(Pi), Fb[2], Fe[2], Pi[2]); std::fflush(stdout); } }
    // (b) achiral Wasser, Goldkugel, Dipol bei 1,3
    { CurvedLayeredGeometry g(water); add_body(g, quadratic_icosphere(n), gold); CurvedLayeredScatteringProblem P(g, om);
      const Vec3 x0(0,0,1.3); auto r = P.solve_dipole(x0, pt, CVec3{}, so); auto nf = P.dipole_field_evaluator(r.h, x0, pt);
      Vec3 Fe = P.emitter_force(r.h, x0, pt), Pi = P.radiated_momentum(r.h, x0, pt);
      Vec3 Fb = force_on_offset(nf, water, P.exterior_mesh().flat, 0.1);
      std::printf("(b) n=%d: |Fb+Fe+Pi|/max %.2e (|Fb| %.4e |Fe| %.4e |Pi| %.4e)\n", n, norm(Fb+Fe+Pi)/std::max(norm(Fb),std::max(norm(Fe),norm(Pi))), norm(Fb), norm(Fe), norm(Pi)); }
}
