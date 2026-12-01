#include "cbem/problems/curved_twoport_problem.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <stdexcept>

#include "cbem/geometry/sauter_schwab.hpp"
#include "cbem/linalg/dense.hpp"
#include "cbem/problems/curved_layered_problem.hpp"
#include "cbem/sources/chiral_incidence.hpp"
#include "cbem/sources/dipole.hpp"

namespace cbem {

namespace {
Multivector central(cplx a, cplx b) { return Multivector::blade(0, 0.5 * (a + b)) + Multivector::blade(7, cplx(0, 0.5) * (a - b)); }  // a P+ + b P-

// Geometrie im Element als Polynom X = A + B u + C v + D u^2 + E u v + F v^2 (wie CurvedKernelEntries): Tangenten,
// Normale, tangentiale Ableitungen der Normalen und inverse Metrik
struct Geo { Vec3 Xu, Xv, n, nu, nv; real i11, i12, i22, J; };
Geo geometry(const QuadraticMesh& m, std::size_t t, real u, real v) {
    const auto V = m.flat.vertices(t); const auto& M = m.mid[t];
    const Vec3 Bp = V[0] * -3.0 - V[1] + M[0] * 4.0, Cp = V[0] * -3.0 - V[2] + M[2] * 4.0;
    const Vec3 Dp = (V[0] + V[1]) * 2.0 - M[0] * 4.0, Ep = (V[0] - M[0] + M[1] - M[2]) * 4.0, Fp = (V[0] + V[2]) * 2.0 - M[2] * 4.0;
    Geo g;
    g.Xu = Bp + Dp * (2 * u) + Ep * v; g.Xv = Cp + Ep * u + Fp * (2 * v);
    const Vec3 Xuu = Dp * 2.0, Xuv = Ep, Xvv = Fp * 2.0;
    const Vec3 c = cross(g.Xu, g.Xv); g.J = norm(c); g.n = c / g.J;
    auto tang = [&](const Vec3& a) { return a - g.n * dot(g.n, a); };
    g.nu = tang(cross(Xuu, g.Xv) + cross(g.Xu, Xuv)) / g.J; g.nv = tang(cross(Xuv, g.Xv) + cross(g.Xu, Xvv)) / g.J;
    const real g11 = dot(g.Xu, g.Xu), g12 = dot(g.Xu, g.Xv), g22 = dot(g.Xv, g.Xv), det = g11 * g22 - g12 * g12;
    g.i11 = g22 / det; g.i12 = -g12 / det; g.i22 = g11 / det;
    return g;
}

// Parallelflaeche im Abstand nu: Tangenten X_i + nu n_i, duale Basis t^j(nu) = (1 + nu S)^{-1} t^j. W(nu, w) = sum_j t^j(nu)
// (X_j . w) bildet einen Tangentialvektor w (Gradient oder Konormale auf Gamma) auf den der Parallelflaeche ab (exakt in nu)
struct Par { Vec3 Xu, Xv; real i11, i12, i22; };
Par parallel(const Geo& g, real nu) {
    Par p; p.Xu = g.Xu + g.nu * nu; p.Xv = g.Xv + g.nv * nu;
    const real g11 = dot(p.Xu, p.Xu), g12 = dot(p.Xu, p.Xv), g22 = dot(p.Xv, p.Xv), det = g11 * g22 - g12 * g12;
    p.i11 = g22 / det; p.i12 = -g12 / det; p.i22 = g11 / det;
    return p;
}
// Gradient einer Funktion mit Ableitungen fu, fv nach (u, v) auf der Parallelflaeche
Vec3 grad_par(const Par& p, real fu, real fv) { return p.Xu * (p.i11 * fu + p.i12 * fv) + p.Xv * (p.i12 * fu + p.i22 * fv); }

Multivector load(const std::vector<cplx>& x, std::size_t blk) { Multivector m; for (int q = 0; q < 8; ++q) m.c[q] = x[8 * blk + q]; return m; }

// 24 x 24 zeilenweise
using Blk = std::vector<cplx>;
Blk matmul24(const Blk& A, const Blk& B) {
    Blk C(576, cplx(0));
    for (int r = 0; r < 24; ++r) for (int k = 0; k < 24; ++k) { const cplx a = A[r * 24 + k]; if (a == cplx(0)) continue; for (int c = 0; c < 24; ++c) C[r * 24 + c] += a * B[k * 24 + c]; }
    return C;
}
Blk inverse24(const Blk& A) {
    Matrix M(24, 24);
    for (int r = 0; r < 24; ++r) for (int c = 0; c < 24; ++c) M(r, c) = A[r * 24 + c];
    std::vector<std::size_t> piv; lu_factor(M, piv);
    Blk I(576, cplx(0));
    for (int c = 0; c < 24; ++c) {
        std::vector<cplx> e(24, cplx(0)); e[c] = 1.0;
        lu_solve(M, piv, e.data());
        for (int r = 0; r < 24; ++r) I[r * 24 + c] = e[r];
    }
    return I;
}
void mv24(const Blk& A, const cplx* x, cplx* y) { for (int r = 0; r < 24; ++r) { cplx s = 0; for (int c = 0; c < 24; ++c) s += A[r * 24 + c] * x[c]; y[r] = s; } }
// 3 x 3 auf den Basisindex (je Komponente) als 24 x 24
Blk expand3(const std::array<real, 9>& T) {
    Blk B(576, cplx(0));
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) for (int q = 0; q < 8; ++q) B[(8 * a + q) * 24 + 8 * b + q] = T[3 * a + b];
    return B;
}
// Koeffizienten von Basis a nach Basis b (gleiche Parameter): T = S_b^{-T} S_a^T
std::array<real, 9> transfer(const std::array<real, 9>& Sa, const std::array<real, 9>& Sb) {
    const real* s = Sb.data();
    const real det = s[0] * (s[4] * s[8] - s[5] * s[7]) - s[1] * (s[3] * s[8] - s[5] * s[6]) + s[2] * (s[3] * s[7] - s[4] * s[6]);
    std::array<real, 9> inv{};                                       // inv(S_b), zeilenweise
    inv[0] = (s[4] * s[8] - s[5] * s[7]) / det; inv[1] = (s[2] * s[7] - s[1] * s[8]) / det; inv[2] = (s[1] * s[5] - s[2] * s[4]) / det;
    inv[3] = (s[5] * s[6] - s[3] * s[8]) / det; inv[4] = (s[0] * s[8] - s[2] * s[6]) / det; inv[5] = (s[2] * s[3] - s[0] * s[5]) / det;
    inv[6] = (s[3] * s[7] - s[4] * s[6]) / det; inv[7] = (s[1] * s[6] - s[0] * s[7]) / det; inv[8] = (s[0] * s[4] - s[1] * s[3]) / det;
    std::array<real, 9> T{};
    for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) { real v = 0; for (int k = 0; k < 3; ++k) v += inv[k * 3 + a] * Sa[c * 3 + k]; T[3 * a + c] = v; }
    return T;
}
void apply_transfer(const std::vector<std::array<real, 9>>& T, const std::vector<cplx>& x, std::vector<cplx>& y) {
    const std::size_t N = T.size(); y.assign(24 * N, cplx(0));
    for (std::size_t t = 0; t < N; ++t)
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            const real w = T[t][3 * a + b];
            for (int q = 0; q < 8; ++q) y[24 * t + 8 * a + q] += w * x[24 * t + 8 * b + q];
        }
}
// groesste Hauptkruemmung (Betrag) in den Elementmitten
real max_curvature(const QuadraticMesh& m) {
    real kmax = 0;
    for (std::size_t t = 0; t < m.size(); ++t) {
        const Geo g = geometry(m, t, 1.0 / 3, 1.0 / 3);
        const real I11 = dot(g.nu, g.Xu), I12 = 0.5 * (dot(g.nu, g.Xv) + dot(g.nv, g.Xu)), I22 = dot(g.nv, g.Xv);
        const real W11 = g.i11 * I11 + g.i12 * I12, W12 = g.i11 * I12 + g.i12 * I22, W21 = g.i12 * I11 + g.i22 * I12, W22 = g.i12 * I12 + g.i22 * I22;
        const real tr = 0.5 * (W11 + W22), dt = W11 * W22 - W12 * W21, disc = std::sqrt(std::max(0.0, tr * tr - dt));
        kmax = std::max(kmax, std::max(std::abs(tr + disc), std::abs(tr - disc)));
    }
    return kmax;
}
}  // namespace

CurvedDiracOperator curved_dirac_operator(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const Multivector& iK, real nuoff) {
    return curved_dirac_operator(m, S, iK, nuoff, nuoff);
}

CurvedDiracOperator curved_dirac_operator(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const Multivector& iK, real nu_lo,
                                          real nu_hi) {
    // Mittel von D^(nu) ueber [nu_lo, nu_hi] (Gauss-Legendre, 3 Punkte); nu_lo = nu_hi: Auswertung bei nu_lo
    std::vector<real> nus, nws;
    if (nu_hi > nu_lo) { gauss_legendre01(3, nus, nws); for (auto& v : nus) v = nu_lo + (nu_hi - nu_lo) * v; }
    else { nus = {nu_lo}; nws = {1.0}; }
    const std::size_t N = m.size();
    if (S.size() != N) throw std::invalid_argument("curved_dirac_operator: je Element eine psi-Matrix");
    CurvedDiracOperator D; D.N = N;
    D.self.assign(N, {}); D.nb.assign(N, {}); D.cpl.assign(N, {}); D.diag2.assign(N, cplx(0));
    std::map<std::pair<int, int>, std::vector<std::pair<std::size_t, int>>> edges;
    for (std::size_t t = 0; t < N; ++t)
        for (int e = 0; e < 3; ++e) {
            const int a = m.flat.T[t][e], b = m.flat.T[t][(e + 1) % 3];
            edges[{std::min(a, b), std::max(a, b)}].emplace_back(t, e);
        }
    for (const auto& kv : edges)
        if (kv.second.size() != 2) throw std::invalid_argument("curved_dirac_operator: Flaeche nicht geschlossen oder nicht konform");
    std::vector<std::array<int, 3>> nbe(N);                          // Kante des Nachbarn
    for (std::size_t t = 0; t < N; ++t)
        for (int e = 0; e < 3; ++e) {
            const int va = m.flat.T[t][e], vb = m.flat.T[t][(e + 1) % 3];
            const auto& sh = edges.at({std::min(va, vb), std::max(va, vb)});
            const bool first = sh[0].first == t && sh[0].second == e;
            D.nb[t][e] = first ? sh[1].first : sh[0].first; nbe[t][e] = first ? sh[1].second : sh[0].second;
        }
    const QuadRule r = QuadRule::subdivided(2);
    std::vector<real> gs, gw; gauss_legendre01(6, gs, gw);
    const real dlu[3] = {-1, 1, 0}, dlv[3] = {-1, 0, 1};
    CBEM_OMP(omp parallel for schedule(dynamic, 8))
    for (long it = 0; it < static_cast<long>(N); ++it) {
        const std::size_t t = static_cast<std::size_t>(it);
        auto& Mt = D.self[t];
        // Flaechenanteil: psi_a n (iK psi_b - grad^(nu) psi_b), grad^(nu) = (1 + nu S)^{-1} grad (Parallelflaeche)
        for (std::size_t qp = 0; qp < r.w.size(); ++qp) {
            const real u = r.bary[qp][1], v = r.bary[qp][2], lam[3] = {r.bary[qp][0], u, v};
            const Geo g = geometry(m, t, u, v);
            const real w = 0.5 * r.w[qp] * g.J;
            real psi[3], pu[3], pv[3];
            for (int a = 0; a < 3; ++a) {
                psi[a] = pu[a] = pv[a] = 0;
                for (int k = 0; k < 3; ++k) { psi[a] += S[t][a * 3 + k] * lam[k]; pu[a] += S[t][a * 3 + k] * dlu[k]; pv[a] += S[t][a * 3 + k] * dlv[k]; }
            }
            const Multivector Nn = Multivector::vector(g.n), NiK = Nn * iK;
            Multivector Db[3];
            for (std::size_t q = 0; q < nus.size(); ++q) {
                const Par pp = parallel(g, nus[q]);
                for (int b = 0; b < 3; ++b) Db[b] = Db[b] + Nn * Multivector::vector(grad_par(pp, pu[b], pv[b])) * cplx(-nws[q]);
            }
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b)
                Mt[3 * a + b] = Mt[3 * a + b] + NiK * cplx(w * psi[a] * psi[b]) + Db[b] * cplx(w * psi[a]);
        }
        // Kanten: -n D^(nu) z enthaelt -1/2 oint psi_a n (1 + nu S)^{-1} nu_K (z_nb - z_eigen)
        for (int e = 0; e < 3; ++e) {
            const std::size_t tn = D.nb[t][e]; const int en = nbe[t][e];
            const int va = m.flat.T[t][e];
            const int ia = m.flat.T[tn][en] == va ? en : (en + 1) % 3, ib = ia == en ? (en + 1) % 3 : en;
            const real dl[3] = {e == 0 ? -1.0 : e == 2 ? 1.0 : 0.0, e == 0 ? 1.0 : e == 1 ? -1.0 : 0.0, e == 1 ? 1.0 : e == 2 ? -1.0 : 0.0};
            for (std::size_t k = 0; k < gs.size(); ++k) {
                const real s = gs[k];
                real l[3] = {0, 0, 0}; l[e] = 1 - s; l[(e + 1) % 3] = s;
                real ln[3] = {0, 0, 0}; ln[ia] = 1 - s; ln[ib] = s;
                const Geo g = geometry(m, t, l[1], l[2]);
                const Vec3 dX = g.Xu * dl[1] + g.Xv * dl[2];
                const real len = norm(dX);
                const Vec3 nuk = cross(dX, g.n) / len;                       // Konormale nach aussen
                Vec3 Wnuk(0, 0, 0);                                             // (1 + nu S)^{-1} nu_K, gemittelt
                for (std::size_t q = 0; q < nus.size(); ++q) Wnuk = Wnuk + grad_par(parallel(g, nus[q]), dot(g.Xu, nuk), dot(g.Xv, nuk)) * nws[q];
                const Multivector Q = Multivector::vector(g.n) * Multivector::vector(Wnuk);
                const real w = gw[k] * len;
                real pa[3], pb[3], pn[3];
                for (int a = 0; a < 3; ++a) {
                    pa[a] = pn[a] = 0;
                    for (int q = 0; q < 3; ++q) { pa[a] += S[t][a * 3 + q] * l[q]; pn[a] += S[tn][a * 3 + q] * ln[q]; }
                    pb[a] = pa[a];
                }
                for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
                    Mt[3 * a + b] = Mt[3 * a + b] + Q * cplx(0.5 * w * pa[a] * pb[b]);
                    D.cpl[t][e][3 * a + b] = D.cpl[t][e][3 * a + b] + Q * cplx(-0.5 * w * pa[a] * pn[b]);
                }
            }
        }
    }
    // Jacobi: Skalaranteil der Diagonalbloecke von B^2, gemittelt ueber a
    for (std::size_t t = 0; t < N; ++t) {
        cplx s = 0;
        for (int a = 0; a < 3; ++a) {
            Multivector acc;
            for (int b = 0; b < 3; ++b) acc = acc + D.self[t][3 * a + b] * D.self[t][3 * b + a];
            for (int e = 0; e < 3; ++e) {
                const std::size_t tn = D.nb[t][e]; const int en = nbe[t][e];
                for (int b = 0; b < 3; ++b) acc = acc + D.cpl[t][e][3 * a + b] * D.cpl[tn][en][3 * b + a];
            }
            s += acc.c[0];
        }
        D.diag2[t] = s / 3.0;
    }
    return D;
}

std::atomic<long>& curved_dirac_apply_count() { static std::atomic<long> c{0}; return c; }

void CurvedDiracOperator::apply(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    ++curved_dirac_apply_count();
    y.assign(24 * N, cplx(0));
    CBEM_OMP(omp parallel for schedule(static))
    for (long it = 0; it < static_cast<long>(N); ++it) {
        const std::size_t t = static_cast<std::size_t>(it);
        Multivector z[3], zn[3][3];
        for (int b = 0; b < 3; ++b) z[b] = load(x, 3 * t + b);
        for (int e = 0; e < 3; ++e) for (int b = 0; b < 3; ++b) zn[e][b] = load(x, 3 * nb[t][e] + b);
        for (int a = 0; a < 3; ++a) {
            Multivector acc;
            for (int b = 0; b < 3; ++b) acc = acc + self[t][3 * a + b] * z[b];
            for (int e = 0; e < 3; ++e) for (int b = 0; b < 3; ++b) acc = acc + cpl[t][e][3 * a + b] * zn[e][b];
            for (int q = 0; q < 8; ++q) y[24 * t + 8 * a + q] = acc.c[q];
        }
    }
}

std::vector<QuadraticMesh> CurvedTwoPortProblem::layer_surfaces(const QuadraticMesh& core_surface, const std::vector<Coating>& layers) {
    std::vector<QuadraticMesh> S{core_surface}; real t = 0;
    for (const Coating& c : layers) { t += c.thickness; S.push_back(offset_surface(core_surface, t)); }
    return S;
}

CurvedTwoPortProblem::CurvedTwoPortProblem(const QuadraticMesh& core_surface, const Medium& core, const std::vector<Coating>& layers, real omega,
                                           Medium outer, HMatrixParams hp, EntryParams ep, CurvedNearParams np, TwoPortOptions opt,
                                           std::shared_ptr<CurvedNearCache> near_cache)
    : outer_m_(outer), omega_(omega), opt_(opt) {
    build({CurvedTwoPortBody{layer_surfaces(core_surface, layers), core, layers}}, hp, ep, np, near_cache);
}

CurvedTwoPortProblem::CurvedTwoPortProblem(const std::vector<CurvedTwoPortBody>& bodies, real omega, Medium outer, HMatrixParams hp,
                                           EntryParams ep, CurvedNearParams np, TwoPortOptions opt, std::shared_ptr<CurvedNearCache> near_cache)
    : outer_m_(outer), omega_(omega), opt_(opt) {
    build(bodies, hp, ep, np, near_cache);
}

void CurvedTwoPortProblem::setup_body(Body& Bd) {
    Bd.L_in = Bd.lay.size();
    Bd.N = Bd.S[0].size();
    for (auto& s : Bd.S)
        if (s.size() != Bd.N || s.flat.P.size() != Bd.S[0].flat.P.size()) throw std::invalid_argument("CurvedTwoPort: Flaechen mit verschiedener Topologie");
    for (const Layer& Ly : Bd.lay) if (!(Ly.d > 0)) throw std::invalid_argument("CurvedTwoPort: Schichtdicke muss positiv sein");
    // Zuordnung Eingabeschicht <-> Flaechen (ohne Unterteilung die Identitaet)
    Bd.in_lo.clear(); Bd.in_hi.clear(); Bd.sub2in.assign(1, 0);
    for (std::size_t i = 0; i < Bd.lay.size(); ++i) { Bd.in_lo.push_back(i); Bd.in_hi.push_back(i + 1); Bd.sub2in.push_back(i); }
    // Unterteilung dicker Schichten nach der groessten Hauptkruemmung der Kernflaeche
    if (opt_.split > 0) {
        const real kmax = max_curvature(Bd.S[0]);
        if (kmax > 0) {
            const real dmax = opt_.split / kmax;
            std::vector<QuadraticMesh> S2{Bd.S[0]}; std::vector<Layer> L2;
            Bd.sub2in.assign(1, 0);
            for (std::size_t l = 0; l < Bd.lay.size(); ++l) {
                const int parts = std::max(1, static_cast<int>(std::ceil(Bd.lay[l].d / dmax - 1e-9)));
                Bd.in_lo[l] = S2.size() - 1; Bd.in_hi[l] = S2.size() - 1 + static_cast<std::size_t>(parts);
                for (int q = 1; q <= parts; ++q) {
                    Layer Ly; Ly.m = Bd.lay[l].m; Ly.d = Bd.lay[l].d / parts; L2.push_back(std::move(Ly)); Bd.sub2in.push_back(l);
                    if (q == parts) { S2.push_back(Bd.S[l + 1]); continue; }
                    QuadraticMesh Mq = Bd.S[l + 1]; const real a = real(q) / parts;       // lineare Interpolation aller Knoten
                    for (std::size_t v = 0; v < Mq.flat.P.size(); ++v) Mq.flat.P[v] = Bd.S[l].flat.P[v] * (1 - a) + Bd.S[l + 1].flat.P[v] * a;
                    for (std::size_t t = 0; t < Mq.size(); ++t) for (int e = 0; e < 3; ++e) Mq.mid[t][e] = Bd.S[l].mid[t][e] * (1 - a) + Bd.S[l + 1].mid[t][e] * a;
                    Mq.flat.compute_geometry(); Mq.compute_geometry();
                    S2.push_back(std::move(Mq));
                }
            }
            Bd.S = std::move(S2); Bd.lay = std::move(L2);
        }
    }
    Bd.L = Bd.lay.size();
    const std::size_t N = Bd.N, L = Bd.L;
    for (const auto& s : Bd.S) Bd.psi.push_back(curved_psi_matrices(s));
    std::vector<std::vector<cplx>> P;
    curved_transmission_blocks(Bd.S[0], Bd.psi[0], std::vector<Medium>(N, Bd.core), std::vector<Medium>(N, Bd.lay[0].m), Bd.Jc, P);
    for (std::size_t l = 0; l < L; ++l) {
        Layer& Ly = Bd.lay[l];
        const Medium& above = l + 1 < L ? Bd.lay[l + 1].m : outer_m_;
        std::vector<std::vector<cplx>> J;
        curved_transmission_blocks(Bd.S[l + 1], Bd.psi[l + 1], std::vector<Medium>(N, Ly.m), std::vector<Medium>(N, above), J, P);
        Ly.TJtop.resize(N);
        for (std::size_t t = 0; t < N; ++t) Ly.TJtop[t] = matmul24(expand3(transfer(Bd.psi[l + 1][t], Bd.psi[l][t])), J[t]);
        const Multivector iK = central(Ly.m.k(omega_, +1), Ly.m.k(omega_, -1)) * cplx(0, 1);
        // Mittel des Erzeugers ueber die Schicht (erster Magnus-Term; gegen die Mitte halbiert das den Fehler der ungeteilten Schicht:
        // Glas d = 0,2 +0,17 % statt +0,29 %, d = 0,3 +0,49 % statt +0,91 %, 320 Elemente)
        Ly.B = opt_.curvature ? curved_dirac_operator(Bd.S[l], Bd.psi[l], iK, 0.0, Ly.d) : curved_dirac_operator(Bd.S[l], Bd.psi[l], iK, 0.0);
        // Spektralradius von B_G^2 (Potenziteration) fuer die Zahl der Pole: sigma_M >= 10 s_max, Rest linear in s
        {
            std::vector<cplx> x(24 * N), y, z;
            for (std::size_t i = 0; i < x.size(); ++i) x[i] = cplx(std::sin(1.0 + 0.7 * i), std::cos(0.3 * i));
            real lam = 0;
            for (int itp = 0; itp < 30; ++itp) {
                Ly.B.apply(x, z); Ly.B.apply(z, y);
                real nx = 0, ny = 0; for (std::size_t i = 0; i < x.size(); ++i) { nx += std::norm(x[i]); ny += std::norm(y[i]); }
                if (!(ny > 0)) break;
                lam = std::sqrt(ny / nx); const real s = 1 / std::sqrt(ny);
                for (std::size_t i = 0; i < x.size(); ++i) x[i] = y[i] * s;
            }
            Ly.smax = lam;
        }
        if (opt_.poles >= 0) Ly.M = opt_.poles;
        else { const real q = Ly.d * std::sqrt(10 * Ly.smax) / pi; Ly.M = std::min(200, std::max(0, static_cast<int>(std::ceil((q - 1) / 2)))); }
        real s2 = pi * pi / 8, s4 = std::pow(pi, 4) / 96;
        for (int mm = 0; mm < Ly.M; ++mm) { const real o = 2 * mm + 1; Ly.sigma.push_back(std::pow(o * pi / Ly.d, 2)); s2 -= 1 / (o * o); s4 -= 1 / std::pow(o, 4); }
        Ly.tail0 = (4 / Ly.d) * (Ly.d * Ly.d / (pi * pi)) * s2;
        Ly.tail1 = (4 / Ly.d) * std::pow(Ly.d / pi, 4) * s4;
        // Chebyshev-Naeherung von tanh(d B / 2) auf [-rho_c, rho_c] fuer den inneren Vorkonditionierer: ungerade Koeffizienten aus der
        // Interpolation in den Chebyshev-Punkten, Grad so klein, dass der Fehler auf dem Intervall unter 1e-2 liegt (rho_c mit 10 %
        // Reserve ueber der Potenziteration: ausserhalb des Intervalls waechst das Polynom schnell)
        Ly.rho_c = 1.1 * std::sqrt(std::max(Ly.smax, 1e-30));
        {
            const real a = 0.5 * Ly.d * Ly.rho_c;
            for (int deg = 1; deg <= 61; deg += 2) {
                std::vector<real> c(deg + 1, 0.0);
                const int nn = deg + 1;
                for (int k = 0; k <= deg; ++k) {
                    real sum = 0;
                    for (int j = 0; j < nn; ++j) { const real th = pi * (j + 0.5) / nn; sum += std::tanh(a * std::cos(th)) * std::cos(k * th); }
                    c[k] = (k == 0 ? 1.0 : 2.0) * sum / nn;
                }
                for (int k = 0; k <= deg; k += 2) c[k] = 0;                  // ungerade Funktion
                real err = 0;
                for (int j = 0; j <= 200; ++j) {
                    const real x = -1 + 2.0 * j / 200; real v = 0;
                    for (int k = 0; k <= deg; ++k) v += c[k] * std::cos(k * std::acos(x));
                    err = std::max(err, std::abs(v - std::tanh(a * x)));
                }
                Ly.cheb = c;
                if (err < 1e-2) break;
            }
        }
        // Vorkonditionierer der Zeile l (g = 0): X_l = (T J)^{-1} (r_l + X_{l-1}). Ein lokaler Block von tanh(d B / 2) je
        // Element (aus dem Diagonalblock von B_G) brachte keine Ersparnis (d = 0,2: 143 statt 134 Iterationen).
        Ly.invTJ.resize(N);
        for (std::size_t t = 0; t < N; ++t) Ly.invTJ[t] = inverse24(Ly.TJtop[t]);
    }
    // Zeile I: T_{0->L}; Vorkonditionierer (1/2 Phi_L + 1/2 T_{0->L} J_c)^{-1} mit Phi_1 = (TJ_1)^{-1}, Phi_l = (TJ_l)^{-1} Phi_{l-1}
    Bd.T0L.resize(N); Bd.Sinv.resize(N);
    for (std::size_t t = 0; t < N; ++t) {
        Bd.T0L[t] = transfer(Bd.psi[0][t], Bd.psi[L][t]);
        Blk Phi = Bd.lay[0].invTJ[t];
        for (std::size_t l = 1; l < L; ++l) Phi = matmul24(Bd.lay[l].invTJ[t], Phi);
        const Blk T = matmul24(expand3(Bd.T0L[t]), Bd.Jc[t]);
        Blk Sc(576);
        for (int i = 0; i < 576; ++i) Sc[i] = 0.5 * (Phi[i] + T[i]);
        Bd.Sinv[t] = inverse24(Sc);
    }
}

void CurvedTwoPortProblem::build(std::vector<CurvedTwoPortBody> bodies, HMatrixParams hp, EntryParams ep, CurvedNearParams np,
                                 std::shared_ptr<CurvedNearCache> near_cache) {
    if (bodies.empty()) throw std::invalid_argument("CurvedTwoPort: keine Koerper");
    for (auto& bd : bodies) {
        if (bd.layers.empty() || bd.surfaces.size() != bd.layers.size() + 1)
            throw std::invalid_argument("CurvedTwoPort: je Schicht eine Flaeche mehr als Schichten");
        auto Bd = std::make_unique<Body>(); Bd->S = bd.surfaces; Bd->core = bd.core;
        for (const Coating& c : bd.layers) { Layer Ly; Ly.m = c.medium; Ly.d = c.thickness; Bd->lay.push_back(std::move(Ly)); }
        setup_body(*Bd);
        B_.push_back(std::move(Bd));
    }
    Ntot_ = 0; for (auto& b : B_) { b->pre = Ntot_; Ntot_ += b->N; }
    region_medium_.assign(1, outer_m_);
    for (auto& b : B_) {
        b->rbase = static_cast<int>(region_medium_.size());
        region_medium_.push_back(b->core);
        for (std::size_t i = 0; i < b->L_in; ++i) region_medium_.push_back(b->lay[b->in_hi[i] - 1].m);
    }
    std::size_t off = 48 * Ntot_;
    for (auto& b : B_) {
        b->offXL = 24 * b->pre; b->offV = 24 * Ntot_ + 24 * b->pre;
        b->offInt.clear(); for (std::size_t j = 1; j < b->L; ++j) { b->offInt.push_back(off); off += 24 * b->N; }
    }
    size_ = off;
    std::vector<QuadraticMesh> outs; for (auto& b : B_) outs.push_back(b->S.back());
    { std::vector<const TriangleMesh*> ps; for (auto& o : outs) ps.push_back(&o.flat); require_separated_all(ps, {}, "CurvedTwoPortProblem (Aussenflaechen)"); }
    outer_all_ = merge_quadratic(outs);
    const auto cache = near_cache ? near_cache : std::make_shared<CurvedNearCache>();
    auto add = [&](const QuadraticMesh& mesh, cplx k) -> const CurvedCauchyOperator* {
        if (np.static_split && ep.cache_near) ents_.push_back(std::make_unique<CurvedKernelEntries>(mesh, k, cache->get(mesh, ep, np), ep, np));
        else ents_.push_back(std::make_unique<CurvedKernelEntries>(mesh, k, ep, np));
        hms_.push_back(std::make_unique<CurvedHMatrix>(*ents_.back(), hp));
        cops_.push_back(std::make_unique<CurvedCauchyOperator>(mesh, *hms_.back()));
        return cops_.back().get();
    };
    if (std::abs(outer_m_.chi) > 0) {
        const CurvedCauchyOperator* p = add(outer_all_, outer_m_.k(omega_, +1)); const CurvedCauchyOperator* q = add(outer_all_, outer_m_.k(omega_, -1));
        chops_.push_back(std::make_unique<ChiralCauchyOperator>(*p, *q)); E2_ = chops_.back().get();
    } else E2_ = add(outer_all_, outer_m_.k(omega_));
    std::vector<const BoundaryOperator*> inner; std::vector<std::size_t> begin{0};
    for (auto& b : B_) {
        const QuadraticMesh& mb = b->S[0];
        if (std::abs(b->core.chi) > 0) {
            const CurvedCauchyOperator* p = add(mb, b->core.k(omega_, +1)); const CurvedCauchyOperator* q = add(mb, b->core.k(omega_, -1));
            chops_.push_back(std::make_unique<ChiralCauchyOperator>(*p, *q)); inner.push_back(chops_.back().get());
        } else inner.push_back(add(mb, b->core.k(omega_)));
        begin.push_back(begin.back() + 3 * b->N);                        // in Multivektoren (BlockDiagonalOperator)
    }
    if (B_.size() == 1) E1_ = inner[0];
    else { E1bd_ = std::make_unique<BlockDiagonalOperator>(inner, begin); E1_ = E1bd_.get(); }
    // innerer Vorkonditionierer: automatisch, wenn tanh(d B / 2) in einer Teilschicht merklich wirkt (d rho(B_G) / 2 > 0,5); dann sind
    // die hochfrequenten Anteile, die der lokale Vorkonditionierer (g = 0) falsch koppelt, zahlreich. Bei sehr duennen Schichten
    // kosten die inneren Schritte nur.
    cur_inner_tol_ = opt_.inner_tol;
    if (opt_.precond_steps >= 0) precond_steps_ = opt_.precond_steps;
    else {
        real q = 0; for (auto& bp : B_) for (const Layer& Ly : bp->lay) q = std::max(q, 0.5 * Ly.d * std::sqrt(Ly.smax));
        precond_steps_ = q > 0.5 ? 5 : 0;
    }
}

void CurvedTwoPortProblem::resolvent(const CurvedDiracOperator& B, const std::vector<cplx>& b, real sigma, std::vector<cplx>& x, real tol) const {
    std::vector<cplx> tmp;
    LinOp A = [&](const std::vector<cplx>& v, std::vector<cplx>& y) {
        B.apply(v, tmp); B.apply(tmp, y);
        for (std::size_t i = 0; i < v.size(); ++i) y[i] += sigma * v[i];
    };
    LinOp P = [&](const std::vector<cplx>& v, std::vector<cplx>& y) {
        y.resize(v.size());
        for (std::size_t i = 0; i < v.size(); ++i) y[i] = v[i] / (sigma + B.diag2[i / 24]);
    };
    x.clear();
    GmresResult g = gmres(A, b, x, &P, tol, 60, 2000);
    inner_its_ += g.iterations; ++inner_calls_;
}

void CurvedTwoPortProblem::apply_g(const Layer& Ly, const std::vector<cplx>& w, std::vector<cplx>& gw) const { apply_g(Ly, w, gw, cur_inner_tol_); }

void CurvedTwoPortProblem::apply_g(const Layer& Ly, const std::vector<cplx>& w, std::vector<cplx>& gw, real tol) const {
    std::vector<cplx> t1, t2, x;
    Ly.B.apply(w, t1); Ly.B.apply(t1, t2);                              // s w = B^2 w
    gw.resize(w.size());
    for (std::size_t i = 0; i < w.size(); ++i) gw[i] = Ly.tail0 * w[i] - Ly.tail1 * t2[i];
    const real c = 4 / Ly.d;
    for (int m = 0; m < Ly.M; ++m) {
        resolvent(Ly.B, w, Ly.sigma[m], x, tol);
        for (std::size_t i = 0; i < w.size(); ++i) gw[i] += c * x[i];
    }
}

void CurvedTwoPortProblem::apply(const std::vector<cplx>& x, std::vector<cplx>& y) const { apply_impl(x, y, true, false); }
void CurvedTwoPortProblem::apply_local(const std::vector<cplx>& x, std::vector<cplx>& y) const { apply_impl(x, y, false, false); }

// tanh(d B / 2) z ~ sum_k c_k T_k(B / rho) z (ungerade k), Clenshaw-Rekursion: grad B-Anwendungen
void CurvedTwoPortProblem::apply_tanh_cheb(const Layer& Ly, const std::vector<cplx>& z, std::vector<cplx>& y) const {
    const std::size_t n = z.size(); const int deg = static_cast<int>(Ly.cheb.size()) - 1;
    std::vector<cplx> b1(n, cplx(0)), b2(n, cplx(0)), t;
    const real inv = 1 / Ly.rho_c;
    for (int k = deg; k >= 1; --k) {                                    // b_k = c_k z + 2 X b_{k+1} - b_{k+2}
        Ly.B.apply(b1, t);
        for (std::size_t i = 0; i < n; ++i) { const cplx bk = Ly.cheb[k] * z[i] + 2.0 * inv * t[i] - b2[i]; b2[i] = b1[i]; b1[i] = bk; }
    }
    Ly.B.apply(b1, t);                                                   // y = c_0 z + X b_1 - b_2
    y.resize(n);
    for (std::size_t i = 0; i < n; ++i) y[i] = Ly.cheb[0] * z[i] + inv * t[i] - b2[i];
}

void CurvedTwoPortProblem::apply_impl(const std::vector<cplx>& x, std::vector<cplx>& y, bool withE, bool approx_tanh) const {
    const std::size_t Nt = Ntot_;
    std::vector<cplx> XL(x.begin(), x.begin() + 24 * Nt), V(24 * Nt), E2X, E1V;
    for (const auto& bp : B_) {                                             // Kernspur v = J_c X_0
        const Body& Bd = *bp;
        std::vector<cplx> X0(x.begin() + Bd.offV, x.begin() + Bd.offV + 24 * Bd.N), v;
        curved_block_apply(Bd.Jc, X0, v);
        std::copy(v.begin(), v.end(), V.begin() + 24 * Bd.pre);
    }
    if (withE) { E2_->apply(XL, E2X); E1_->apply(V, E1V); } else { E2X.assign(XL.size(), cplx(0)); E1V.assign(V.size(), cplx(0)); }
    y.assign(size_, cplx(0));
    for (const auto& bp : B_) {                                             // Zeile I
        const Body& Bd = *bp;
        std::vector<cplx> W(V.begin() + 24 * Bd.pre, V.begin() + 24 * (Bd.pre + Bd.N)), TW;
        for (std::size_t i = 0; i < W.size(); ++i) W[i] -= E1V[24 * Bd.pre + i];
        apply_transfer(Bd.T0L, W, TW);
        for (std::size_t i = 0; i < 24 * Bd.N; ++i) { const std::size_t g = 24 * Bd.pre + i; y[g] = 0.5 * (XL[g] + E2X[g]) + 0.5 * TW[i]; }
    }
    for (const auto& bp : B_) {                                             // Zweitor-Zeilen
        const Body& Bd = *bp; const std::size_t N = Bd.N, L = Bd.L;
        auto part = [&](std::size_t j) { const std::size_t o = Bd.pos(j); return std::vector<cplx>(x.begin() + o, x.begin() + o + 24 * N); };
        std::vector<cplx> Xprev = part(0), ut, ub, z(24 * N), Bz, gBz;
        for (std::size_t l = 1; l <= L; ++l) {
            const Layer& Ly = Bd.lay[l - 1];
            const std::vector<cplx> Xl = part(l);
            curved_block_apply(Ly.TJtop, Xl, ut);
            ub = Xprev;
            for (std::size_t i = 0; i < z.size(); ++i) z[i] = ut[i] + ub[i];
            Ly.B.apply(z, Bz);
            if (approx_tanh) apply_tanh_cheb(Ly, z, gBz);               // Vorkonditionierer: Chebyshev-Naeherung von tanh(d B / 2)
            else apply_g(Ly, Bz, gBz);
            const std::size_t o = Bd.row(l);
            for (std::size_t i = 0; i < 24 * N; ++i) y[o + i] = ut[i] - ub[i] - gBz[i];
            Xprev = Xl;
        }
    }
}

void CurvedTwoPortProblem::precondition(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    y.assign(x.size(), cplx(0));
    for (const auto& bp : B_) {
        const Body& Bd = *bp; const std::size_t L = Bd.L;
        CBEM_OMP(omp parallel for schedule(static))
        for (long it = 0; it < static_cast<long>(Bd.N); ++it) {
            const std::size_t t = static_cast<std::size_t>(it);
            cplx c[24], tmp[24], v[24], X[24], r0[24];
            // c_L bei X_0 = 0: c_1 = TJ_1^{-1} r_1, c_l = TJ_l^{-1} (r_l + c_{l-1})
            for (std::size_t l = 1; l <= L; ++l) {
                const cplx* rl = &x[Bd.row(l) + 24 * t];
                for (int i = 0; i < 24; ++i) tmp[i] = rl[i] + (l == 1 ? cplx(0) : c[i]);
                mv24(Bd.lay[l - 1].invTJ[t], tmp, c);
            }
            for (int i = 0; i < 24; ++i) r0[i] = x[Bd.row(0) + 24 * t + i] - 0.5 * c[i];
            mv24(Bd.Sinv[t], r0, v);
            for (int i = 0; i < 24; ++i) y[Bd.pos(0) + 24 * t + i] = v[i];
            for (int i = 0; i < 24; ++i) X[i] = v[i];                       // u_bot der Schicht 1 = X_0
            for (std::size_t l = 1; l <= L; ++l) {                          // X_l = TJ_l^{-1} (r_l + X_{l-1})
                const cplx* rl = &x[Bd.row(l) + 24 * t];
                for (int i = 0; i < 24; ++i) tmp[i] = rl[i] + X[i];
                mv24(Bd.lay[l - 1].invTJ[t], tmp, X);
                for (int i = 0; i < 24; ++i) y[Bd.pos(l) + 24 * t + i] = X[i];
            }
        }
    }
}

LayeredResult CurvedTwoPortProblem::solve_rhs(const std::vector<cplx>& ba, const SolveOptions& o) const {
    if (ba.size() != 24 * Ntot_) throw std::invalid_argument("CurvedTwoPortProblem::solve_rhs: rechte Seite der Laenge 24 N (Aussenflaechen) erwartet");
    std::vector<cplx> b(size_, cplx(0)); std::copy(ba.begin(), ba.end(), b.begin());
    return solve_full(b, o);
}

LayeredResult CurvedTwoPortProblem::solve_plane_wave(const Vec3& d0, const CVec3& p, const SolveOptions& o) const {
    const Vec3 d = d0 / norm(d0);
    const PlaneWaveIncidence inc = plane_wave_incidence(outer_m_, omega_, d, p);
    const auto b = project_plane_wave_curved(outer_all_, inc.k, outer_m_.eps, d, p);
    LayeredResult r = solve_rhs(b, o);
    std::vector<cplx> hs(b.size()); for (std::size_t i = 0; i < hs.size(); ++i) hs[i] = r.h[i] - b[i];
    const std::vector<cplx> hc = helicity_part(hs, inc.proj);
    r.sigma_ext = extinction_cross_section_curved(outer_all_, hc, inc.k, outer_m_.eps, d, p);
    r.forward = forward_amplitude_curved(outer_all_, hc, inc.k, outer_m_.eps, d, p);
    return r;
}

namespace {
const int kVec[3] = {1, 2, 4}, kBiv[3] = {6, 5, 3}; const real kBs[3] = {1, -1, 1};   // wie exterior_near_field_curved
void field_from_multivector(const Multivector& F, const Medium& md, CVec3& E, CVec3& H) {
    const cplx se = std::sqrt(md.eps), sm = std::sqrt(md.mu);
    for (int a = 0; a < 3; ++a) { E[a] = F.c[kVec[a]] / se; H[a] = F.c[kBiv[a]] * kBs[a] / sm; }
}
}  // namespace

CurvedTwoPortProblem::Where CurvedTwoPortProblem::where(const Vec3& x) const {
    Where w;
    for (std::size_t b = 0; b < B_.size(); ++b) {
        const Body& Bd = *B_[b];
        if (!(winding_number(Bd.S[Bd.L].flat, x) > 0.5)) continue;
        std::size_t j = 0;                                                  // innerste umschliessende Flaeche
        while (j < Bd.L && !(winding_number(Bd.S[j].flat, x) > 0.5)) ++j;
        w.body = b; w.sub = j;
        w.region = j == 0 ? Bd.rbase : Bd.rbase + 1 + static_cast<int>(Bd.sub2in[j]);
        return w;
    }
    return w;
}

std::vector<int> CurvedTwoPortProblem::locate(const std::vector<Vec3>& pts) const {
    std::vector<int> reg(pts.size(), 0);
    CBEM_OMP(omp parallel for schedule(dynamic, 16))
    for (long i = 0; i < static_cast<long>(pts.size()); ++i) reg[i] = where(pts[i]).region;
    return reg;
}

void CurvedTwoPortProblem::region_data(int r, const std::vector<cplx>& h, QuadraticMesh& rm, std::vector<cplx>& w, std::vector<real>& sg) const {
    if (h.size() != size_) throw std::invalid_argument("CurvedTwoPortProblem: Loesungsvektor der Laenge unknowns() erwartet");
    if (r == 0) { rm = outer_all_; w = exterior_trace(h); sg.assign(outer_all_.size(), 1.0); return; }
    const Body* Bp = nullptr;
    for (const auto& bp : B_) if (r >= bp->rbase && r <= bp->rbase + static_cast<int>(bp->L_in)) Bp = bp.get();
    if (!Bp) throw std::invalid_argument("CurvedTwoPortProblem: kein Gebiet " + std::to_string(r));
    const Body& Bd = *Bp; const std::size_t N = Bd.N;
    auto part = [&](std::size_t j) { const std::size_t o = Bd.pos(j); return std::vector<cplx>(h.begin() + o, h.begin() + o + 24 * N); };
    if (r == Bd.rbase) {                                                // Kern: -n, Kernspur J_c X_0
        rm = Bd.S[0]; sg.assign(N, -1.0);
        std::vector<cplx> v; curved_block_apply(Bd.Jc, part(0), v);
        w.resize(v.size()); for (std::size_t i = 0; i < v.size(); ++i) w[i] = -v[i];
        return;
    }
    // Eingabeschicht i: +n unten (X_lo), -n oben (J_G X_hi, Medium darueber -> Schicht)
    const std::size_t i = static_cast<std::size_t>(r - Bd.rbase - 1), lo = Bd.in_lo[i], hi = Bd.in_hi[i];
    const Medium& m = Bd.lay[hi - 1].m, &above = hi < Bd.L ? Bd.lay[hi].m : outer_m_;
    std::vector<std::vector<cplx>> J, P;
    curved_transmission_blocks(Bd.S[hi], Bd.psi[hi], std::vector<Medium>(N, m), std::vector<Medium>(N, above), J, P);
    std::vector<cplx> top; curved_block_apply(J, part(hi), top);
    const std::vector<cplx> bot = part(lo);
    rm = merge_quadratic({Bd.S[lo], Bd.S[hi]});
    w.resize(48 * N); sg.assign(2 * N, 1.0);
    for (std::size_t k = 0; k < 24 * N; ++k) { w[k] = bot[k]; w[24 * N + k] = -top[k]; }
    for (std::size_t t = N; t < 2 * N; ++t) sg[t] = -1.0;
}

std::vector<Multivector> CurvedTwoPortProblem::rep_field(const QuadraticMesh& rm, const std::vector<cplx>& w, const Medium& md, const std::vector<Vec3>& pts,
                                                         const NearFieldOptions& opt) const {
    const bool useH = pts.size() >= opt.hmatrix_min_points;
    auto field = [&](const std::vector<cplx>& hh, cplx kk) {
        return useH ? scattered_field_curved_hmatrix(rm, hh, kk, pts, opt.eps) : scattered_field_curved(rm, hh, kk, pts);
    };
    if (std::abs(md.chi) == 0) return field(w, md.k(omega_));
    std::vector<Multivector> F(pts.size());                             // chiral: je Helizitaet mit k_pm
    for (int s : {+1, -1}) {
        const auto pf = field(helicity_part(w, s), md.k(omega_, s));
        const Multivector Pp = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * s));
        for (std::size_t i = 0; i < pts.size(); ++i) F[i] = F[i] + Pp * pf[i];
    }
    return F;
}

std::vector<Multivector> CurvedTwoPortProblem::region_representation(int r, const std::vector<cplx>& h, const std::vector<Vec3>& pts,
                                                                     const NearFieldOptions& opt) const {
    if (r <= 0 || r >= regions()) throw std::invalid_argument("CurvedTwoPortProblem::region_representation: kein inneres Gebiet " + std::to_string(r));
    QuadraticMesh rm; std::vector<cplx> w; std::vector<real> sg;
    region_data(r, h, rm, w, sg);
    return rep_field(rm, w, region_medium_[static_cast<std::size_t>(r)], pts, opt);
}

std::vector<NearFieldPoint> CurvedTwoPortProblem::near_field_impl(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                                                  int src, const std::vector<cplx>* fsrc, const std::vector<Vec3>& pts,
                                                                  const NearFieldOptions& opt, std::vector<int>* region) const {
    if (h.size() != size_ || be.size() != 24 * Ntot_)
        throw std::invalid_argument("CurvedTwoPortProblem::near_field: Loesungsvektor (unknowns()) und Spur auf exterior_mesh() erwartet");
    const std::vector<int> reg = locate(pts);
    std::vector<NearFieldPoint> out(pts.size());
    for (const auto& bp : B_)
        for (std::size_t j = 0; j <= bp->L_in; ++j) {                   // zu nah an einer Grenzflaeche (nicht an Zwischenflaechen)
            const QuadraticMesh& s = bp->S[j == 0 ? 0 : bp->in_hi[j - 1]];
            real hm = 0; for (real hh : s.flat.hmax) hm += hh; hm /= std::max<std::size_t>(1, s.flat.hmax.size());
            real bmax = 0; for (real bb : s.bulge) bmax = std::max(bmax, bb);
            const real close = std::max(0.02 * hm, 4.0 / 3.0 * bmax);
            const std::vector<real> dist = distance_to_surface(s.flat, pts, close);
            for (std::size_t i = 0; i < pts.size(); ++i) if (dist[i] < close) out[i].too_close = true;
        }
    for (int r = 0; r < regions(); ++r) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < pts.size(); ++i) if (reg[i] == r) idx.push_back(i);
        if (idx.empty()) continue;
        std::vector<Vec3> x(idx.size()); for (std::size_t j = 0; j < idx.size(); ++j) x[j] = pts[idx[j]];
        if (r == 0) {                                                    // Aussenraum: einfallendes Feld nur, wenn die Quelle aussen liegt
            const auto f = src == 0 ? exterior_near_field_curved(outer_all_, exterior_trace(h), be, outer_m_, omega_, inc, x, opt)
                                    : exterior_near_field_curved(outer_all_, exterior_trace(h), std::vector<cplx>(be.size()), outer_m_, omega_,
                                                                 ZeroField(), x, opt);
            for (std::size_t j = 0; j < idx.size(); ++j) { out[idx[j]].E = f[j].E; out[idx[j]].H = f[j].H; }
            continue;
        }
        QuadraticMesh rm; std::vector<cplx> w; std::vector<real> sg;
        region_data(r, h, rm, w, sg);
        if (r == src && fsrc)                                            // Quellgebiet: Darstellung des quellfreien Anteils
            for (std::size_t t = 0; t < sg.size(); ++t) for (int q = 0; q < 24; ++q) w[24 * t + q] -= sg[t] * (*fsrc)[24 * t + q];
        const Medium& md = region_medium_[static_cast<std::size_t>(r)];
        const auto F = rep_field(rm, w, md, x, opt);
        for (std::size_t j = 0; j < idx.size(); ++j) {
            NearFieldPoint& o = out[idx[j]];
            field_from_multivector(F[j], md, o.E, o.H);
            if (r == src) { CVec3 Ei, Hi; inc.eval(x[j], Ei, Hi); for (int a = 0; a < 3; ++a) { o.E[a] += Ei[a]; o.H[a] += Hi[a]; } }
        }
    }
    const real p2 = inc.reference_E2(), C0 = inc.reference_C();
    for (NearFieldPoint& o : out) {
        real e2 = 0; cplx eh = 0;
        for (int a = 0; a < 3; ++a) { e2 += std::norm(o.E[a]); eh += std::conj(o.E[a]) * o.H[a]; }
        o.enhancement = e2 / p2; o.chirality = std::imag(eh) / C0;
    }
    if (region) *region = reg;
    return out;
}

std::vector<NearFieldPoint> CurvedTwoPortProblem::near_field(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                                             const std::vector<Vec3>& pts, const NearFieldOptions& opt, std::vector<int>* region) const {
    return near_field_impl(h, be, inc, 0, nullptr, pts, opt, region);
}

std::vector<NearFieldPoint> CurvedTwoPortProblem::near_field(const std::vector<cplx>& h, const Vec3& d0, const CVec3& p, const std::vector<Vec3>& pts,
                                                             const NearFieldOptions& opt, std::vector<int>* region) const {
    const Vec3 d = d0 / norm(d0);
    const std::vector<cplx> be = project_plane_wave_curved(outer_all_, plane_wave_incidence(outer_m_, omega_, d, p).k, outer_m_.eps, d, p);
    return near_field(h, be, PlaneWaveField(outer_m_, omega_, d, p), pts, opt, region);
}

// --- Dipole (v0.78) ---------------------------------------------------------------------------------------------------------------
CurvedTwoPortProblem::Where CurvedTwoPortProblem::dipole_where(const Vec3& r0) const {
    const Where wh = where(r0);
    if (wh.region != 0 && wh.sub != 0)
        throw std::invalid_argument("CurvedTwoPortProblem: Dipol in einer Schicht wird nicht unterstuetzt (die Zweitor-Zeile wendet tanh(d B_G / 2) "
                                    "auf die am Dipol spitzen Spuren an; Fehler bis 55 %); exakte Formulierung CurvedLayeredScatteringProblem verwenden");
    return wh;
}

std::vector<cplx> CurvedTwoPortProblem::dipole_rhs(const Vec3& r0, const CVec3& p, const CVec3& md, int* region) const {
    const Where wh = dipole_where(r0);
    const Medium& m = region_medium_[static_cast<std::size_t>(wh.region)];
    const DipoleField F(m, omega_, r0, p, md);
    std::vector<cplx> b(size_, cplx(0));
    if (region) *region = wh.region;
    if (wh.region == 0) {                                                // aussen: Spur auf den Aussenflaechen (Zeile I)
        const auto f = project_point_source_curved(outer_all_, F, m, r0);
        std::copy(f.begin(), f.end(), b.begin());
        return b;
    }
    const Body& Bd = *B_[wh.body];                                       // Kern: 1/2 (1 - E_1) f = f, Zeile I erhaelt T_{0->L} f
    const auto f = project_point_source_curved(Bd.S[0], F, m, r0);
    std::vector<cplx> Tf; apply_transfer(Bd.T0L, f, Tf);
    std::copy(Tf.begin(), Tf.end(), b.begin() + Bd.offXL);
    return b;
}

LayeredResult CurvedTwoPortProblem::solve_full(const std::vector<cplx>& b, const SolveOptions& o) const {
    if (b.size() != size_) throw std::invalid_argument("CurvedTwoPortProblem::solve_full: rechte Seite der Laenge unknowns() erwartet");
    // Resolventen etwa zwei Stellen genauer als die Loesung (gemessen: innere 1e-6 statt 1e-10 aendert sigma um 2e-8 bei 38 % weniger
    // inneren Schritten); nie genauer als inner_tol verlangt
    cur_inner_tol_ = std::max(opt_.inner_tol, 1e-2 * o.tol);
    LinOp A = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { apply(x, y); };
    LinOp M = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { precondition(x, y); };
    LayeredResult r; GmresResult g;
    if (precond_steps_ > 0) {
        // Vorkonditionierer: einige GMRES-Schritte auf dem System ohne E mit tanh(d B / 2) als Chebyshev-Polynom (Fehler < 1e-2, keine
        // Resolventen), lokal vorkonditioniert; die innere Loesung haengt vom Vektor ab, daher flexibles GMRES aussen
        LinOp A0 = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { apply_impl(x, y, false, true); };
        LinOp Mi = [&](const std::vector<cplx>& v, std::vector<cplx>& z) { z.clear(); gmres(A0, v, z, &M, 1e-14, precond_steps_, precond_steps_); };
        g = fgmres(A, b, r.h, Mi, o.tol, o.restart, o.max_iter);
    } else g = gmres(A, b, r.h, &M, o.tol, o.restart, o.max_iter);
    r.iterations = g.iterations; r.residual = g.rel_residual;
    cur_inner_tol_ = opt_.inner_tol;
    return r;
}

LayeredResult CurvedTwoPortProblem::solve_dipole(const Vec3& r0, const CVec3& p, const CVec3& md, const SolveOptions& o) const {
    return solve_full(dipole_rhs(r0, p, md), o);
}

DipoleRates CurvedTwoPortProblem::dipole_rates(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta) const {
    const int src = dipole_where(r0).region;
    const Medium& m = region_medium_[static_cast<std::size_t>(src)];
    QuadraticMesh rm; std::vector<cplx> w; std::vector<real> sg;
    region_data(src, h, rm, w, sg);
    const auto f = project_point_source_curved(rm, DipoleField(m, omega_, r0, p, md), m, r0);
    for (std::size_t t = 0; t < sg.size(); ++t) for (int q = 0; q < 24; ++q) w[24 * t + q] -= sg[t] * f[24 * t + q];
    const Multivector Fs = rep_field(rm, w, m, {r0}, NearFieldOptions{})[0];   // Streufeld am Dipolort
    std::vector<cplx> he = exterior_trace(h);
    if (src == 0) for (std::size_t i = 0; i < he.size(); ++i) he[i] -= f[i];
    DipoleRates R = curved_dipole_rates(Fs, m, src == 0, outer_all_, he, outer_m_, omega_, r0, p, md, ntheta);
    // Abstand zum Rand des Quellgebiets; zu nah schon unter einer mittleren Elementgroesse: Die Spur dieser Flaeche geht durch
    // tanh(d B_G / 2), und am Dipol spitze Spuren gibt B_G nicht wieder (Dipol 0,1 vor der Aussenflaeche, h etwa 0,2: gesamt
    // +79 % statt +10 % der exakten Formulierung; bei 0,25 Abstand +0,7 % wie diese)
    real hm = 0; for (real x : rm.flat.hmax) hm += x; hm /= std::max<std::size_t>(1, rm.flat.hmax.size());
    R.distance = distance_to_surface(rm.flat, {r0}, 10 * hm)[0];
    R.too_close = R.distance < hm;
    return R;
}

std::vector<NearFieldPoint> CurvedTwoPortProblem::dipole_near_field(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md,
                                                                    const std::vector<Vec3>& pts, const NearFieldOptions& opt,
                                                                    std::vector<int>* region) const {
    const int src = dipole_where(r0).region;
    const Medium& m = region_medium_[static_cast<std::size_t>(src)];
    const DipoleField F(m, omega_, r0, p, md);
    if (src == 0) return near_field_impl(h, project_point_source_curved(outer_all_, F, m, r0), F, 0, nullptr, pts, opt, region);
    QuadraticMesh rm; std::vector<cplx> w; std::vector<real> sg;
    region_data(src, h, rm, w, sg);
    const auto f = project_point_source_curved(rm, F, m, r0);
    return near_field_impl(h, std::vector<cplx>(24 * Ntot_), F, src, &f, pts, opt, region);
}

// --- Kraefte (v0.79) ---------------------------------------------------------------------------------------------------------------
NearFieldEval CurvedTwoPortProblem::make_eval(const std::vector<cplx>& h, std::vector<cplx> be, std::shared_ptr<const IncidentField> inc, int src,
                                              std::vector<cplx> fsrc, const NearFieldOptions& opt) const {
    if (h.size() != size_) throw std::invalid_argument("CurvedTwoPortProblem: Loesungsvektor der Laenge unknowns() erwartet");
    if (!inc) throw std::invalid_argument("CurvedTwoPortProblem: kein einfallendes Feld");
    auto hp = std::make_shared<const std::vector<cplx>>(h);
    auto bp = std::make_shared<const std::vector<cplx>>(std::move(be));
    auto fp = std::make_shared<const std::vector<cplx>>(std::move(fsrc));
    return [this, hp, bp, fp, inc, src, opt](const std::vector<Vec3>& pts) {
        return near_field_impl(*hp, *bp, *inc, src, src == 0 ? nullptr : fp.get(), pts, opt, nullptr);
    };
}

NearFieldEval CurvedTwoPortProblem::field_evaluator(const std::vector<cplx>& h, const std::vector<cplx>& be, std::shared_ptr<const IncidentField> inc,
                                                    const NearFieldOptions& opt) const {
    if (be.size() != 24 * Ntot_) throw std::invalid_argument("CurvedTwoPortProblem::field_evaluator: Spur auf exterior_mesh() erwartet");
    return make_eval(h, be, std::move(inc), 0, {}, opt);
}

NearFieldEval CurvedTwoPortProblem::plane_wave_evaluator(const std::vector<cplx>& h, const Vec3& d0, const CVec3& p, const NearFieldOptions& opt) const {
    const Vec3 d = d0 / norm(d0);
    const std::vector<cplx> be = project_plane_wave_curved(outer_all_, plane_wave_incidence(outer_m_, omega_, d, p).k, outer_m_.eps, d, p);
    return make_eval(h, be, std::make_shared<PlaneWaveField>(outer_m_, omega_, d, p), 0, {}, opt);
}

// Quelle des Dipols: im Aussenraum die Spur auf den Aussenflaechen (be), sonst die Spur auf dem Rand des Quellgebiets (fsrc)
void CurvedTwoPortProblem::dipole_traces(const Vec3& r0, const IncidentField& F, const Medium& m, int src, std::vector<cplx>& be,
                                         std::vector<cplx>& fsrc) const {
    if (src == 0) { be = project_point_source_curved(outer_all_, F, m, r0); fsrc.clear(); return; }
    be.assign(24 * Ntot_, cplx(0));
    QuadraticMesh rm; std::vector<cplx> w; std::vector<real> sg;
    region_data(src, std::vector<cplx>(size_, cplx(0)), rm, w, sg);
    fsrc = project_point_source_curved(rm, F, m, r0);
}

NearFieldEval CurvedTwoPortProblem::dipole_field_evaluator(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md,
                                                           const NearFieldOptions& opt) const {
    const int src = dipole_where(r0).region;
    const Medium& m = region_medium_[static_cast<std::size_t>(src)];
    auto F = std::make_shared<DipoleField>(m, omega_, r0, p, md);
    std::vector<cplx> be, fsrc; dipole_traces(r0, *F, m, src, be, fsrc);
    return make_eval(h, std::move(be), F, src, std::move(fsrc), opt);
}

Vec3 CurvedTwoPortProblem::emitter_force(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, real delta) const {
    const int src = dipole_where(r0).region;
    const Medium& m = region_medium_[static_cast<std::size_t>(src)];
    const DipoleField F(m, omega_, r0, p, md);
    std::vector<cplx> be, fsrc; dipole_traces(r0, F, m, src, be, fsrc);
    // Streufeld allein: Quelle ZeroField, Dipolspur abgezogen (aussen ueber be, sonst ueber fsrc)
    const auto g = fields_with_gradients(make_eval(h, std::move(be), std::make_shared<ZeroField>(), src, std::move(fsrc), NearFieldOptions{}), {r0}, delta);
    return emitter_force_from_gradient(g[0], m, omega_, p, md);
}

Vec3 CurvedTwoPortProblem::radiated_momentum(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta) const {
    const int src = dipole_where(r0).region;
    std::vector<cplx> he = exterior_trace(h);
    if (src == 0) {
        const auto f = project_point_source_curved(outer_all_, DipoleField(outer_m_, omega_, r0, p, md), outer_m_, r0);
        for (std::size_t i = 0; i < he.size(); ++i) he[i] -= f[i];
    }
    return curved_radiated_momentum(outer_all_, he, outer_m_, omega_, src == 0, r0, p, md, ntheta);
}

double CurvedTwoPortProblem::hmatrix_bytes() const { double b = 0; for (auto& h : hms_) b += h->stats().bytes(); return b; }

}  // namespace cbem
