#include <memory>
#include "cbem/assembly/curved_entries.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

#include "cbem/geometry/sauter_schwab.hpp"
#include "cbem/kernel/dirac_kernel.hpp"
#include "cbem/kernel/triangle_integrals.hpp"

namespace cbem {

namespace {

// Phi n = s n + v (z . n) + v (z ^ n) mit dem Kernkoeffizienten v (vcoef) und dem Skalar s
inline CurvedComp comps7(const Vec3& z, const Vec3& n, cplx s, cplx v) {
    return CurvedComp{v * dot(z, n), s * n.x, s * n.y, s * n.z,
                      v * (z.x * n.y - z.y * n.x), v * (z.x * n.z - z.z * n.x), v * (z.y * n.z - z.z * n.y)};
}

inline void acc(CurvedBlock& K, const std::array<real, 3>& la, const std::array<real, 3>& lb, real w, const CurvedComp& c) {
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            const real ww = w * la[a] * lb[b];
            CurvedComp& k = K[a * 3 + b];
            for (int q = 0; q < kCurvedComps; ++q) k[q] += ww * c[q];
        }
}

CurvedBlock zero_block() {
    CurvedBlock K;
    for (auto& k : K) k.fill(cplx(0));
    return K;
}

real point_triangle_distance(const Vec3& x, const std::array<Vec3, 3>& p) {
    Vec3 n = cross(p[1] - p[0], p[2] - p[0]); n = n / norm(n);
    real w = dot(x - p[0], n); Vec3 q = x - n * w;
    auto inside = [&](const Vec3& a, const Vec3& b) { return dot(cross(b - a, q - a), n) >= 0; };
    if (inside(p[0], p[1]) && inside(p[1], p[2]) && inside(p[2], p[0])) return std::abs(w);
    real d = 1e300;
    for (int e = 0; e < 3; ++e) {
        const Vec3& a = p[e]; const Vec3& b = p[(e + 1) % 3]; Vec3 ab = b - a;
        real t = std::max(0.0, std::min(1.0, dot(x - a, ab) / dot(ab, ab)));
        d = std::min(d, norm(x - (a + ab * t)));
    }
    return d;
}

using Tri = std::array<std::array<real, 3>, 3>;   // Teildreieck in baryzentrischen Parametern
const Tri kRef = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

}  // namespace

CurvedKernelEntries::CurvedKernelEntries(const QuadraticMesh& mesh, cplx k, EntryParams prm, CurvedNearParams np)
    : m_(mesh), k_(k), prm_(prm), np_(np), r7_(QuadRule::dunavant7()), ro_(np.outer_rule >= 2 ? QuadRule::conical(np.outer_rule) : r7_),
      rc_(np.correction_rule >= 2 ? QuadRule::conical(np.correction_rule) : r7_), q7_(mesh, r7_), S_(curved_psi_matrices(mesh)) {
    for (Adjacency a : {Adjacency::Vertex, Adjacency::Edge, Adjacency::Coincident}) {
        const auto& o = np_.ss_orders[static_cast<int>(a) - 1];
        ss_[static_cast<int>(a)] = o[0] > 0 ? PairRule::sauter_schwab(a, o) : PairRule::sauter_schwab(a, prm_.ss_order);
    }
    poly_.resize(m_.size());
    for (std::size_t t = 0; t < m_.size(); ++t) {
        // Formfunktionen in u = lambda_1, v = lambda_2 ausmultipliziert (Ecken V, Kantenmitten M01, M12, M20)
        const auto V = m_.flat.vertices(t); const auto& M = m_.mid[t];
        Poly& g = poly_[t];
        g.A = V[0];
        g.B = V[0] * -3.0 - V[1] + M[0] * 4.0;
        g.C = V[0] * -3.0 - V[2] + M[2] * 4.0;
        g.D = (V[0] + V[1]) * 2.0 - M[0] * 4.0;
        g.E = (V[0] - M[0] + M[1] - M[2]) * 4.0;
        g.F = (V[0] + V[2]) * 2.0 - M[2] * 4.0;
    }
    psiw_.resize(q7_.w.size());
    for (std::size_t t = 0; t < m_.size(); ++t)
        for (int p = 0; p < q7_.q; ++p)
            for (int a = 0; a < 3; ++a) {
                real s = 0;
                for (int k = 0; k < 3; ++k) s += S_[t][a * 3 + k] * q7_.lam[p][k];
                psiw_[t * q7_.q + p][a] = q7_.weights(t)[p] * s;
            }
    if (np_.polar_radial > 0) { gauss_legendre01(np_.polar_radial, pr_x_, pr_w_); gauss_legendre01(np_.polar_angular, pa_x_, pa_w_); }
    if (prm_.cache_near) {
        if (np_.static_split) st_ = curved_near_static(mesh, prm_, np_);   // eigene statische Anteile (nach dem Aufbau freigegeben)
        build_near_cache();
        st_.reset();
    }
}

std::vector<Vec3> CurvedKernelEntries::index_points() const {
    std::vector<Vec3> p(3 * m_.size());
    for (std::size_t t = 0; t < m_.size(); ++t) {
        const auto v = m_.flat.vertices(t);
        for (int a = 0; a < 3; ++a) p[3 * t + a] = (m_.flat.centroid[t] + v[a]) * 0.5;
    }
    return p;
}

std::array<CurvedComp, 3> CurvedKernelEntries::point_integrals(const Vec3& x, std::size_t j, real far_factor) const {
    std::array<CurvedComp, 3> G;
    for (auto& g : G) g.fill(cplx(0));
    const auto v = m_.flat.vertices(j); const Vec3& c = m_.flat.centroid[j];
    const real rad = std::max(norm(v[0] - c), std::max(norm(v[1] - c), norm(v[2] - c))) + m_.bulge[j];
    if (norm(x - c) > far_factor * rad) {
        const int nq = q7_.q; const Vec3* y = q7_.points(j); const Vec3* ny = q7_.normals(j); const auto* gy = &psiw_[j * nq];
        for (int q = 0; q < nq; ++q) {
            const Vec3 z = x - y[q]; const KernelValue kv = dirac_kernel_fast(z, k_);
            const CurvedComp cc = comps7(z, ny[q], kv.s, kv.vcoef);
            for (int a = 0; a < 3; ++a) for (int r = 0; r < kCurvedComps; ++r) G[a][r] += gy[q][a] * cc[r];
        }
        return G;
    }
    std::array<CurvedComp, 3> L;                                         // Gewichte lambda_b, dann psi_a = sum_k S_ak lambda_k
    for (auto& l : L) l.fill(cplx(0));
    if (np_.subtract) inner_subtracted(x, j, L);
    else inner(x, j, kRef, 0.5, 0, L);
    const auto& S = S_[j];
    for (int a = 0; a < 3; ++a) for (int k = 0; k < 3; ++k) for (int r = 0; r < kCurvedComps; ++r) G[a][r] += S[a * 3 + k] * L[k][r];
    return G;
}

bool CurvedKernelEntries::is_near(std::size_t i, std::size_t j) const {
    const real d = norm(m_.flat.centroid[i] - m_.flat.centroid[j]);
    return d < prm_.near_factor * std::max(m_.flat.hmax[i], m_.flat.hmax[j]);
}

Adjacency CurvedKernelEntries::adjacency(std::size_t i, std::size_t j) const {
    if (i == j) return Adjacency::Coincident;
    int c = 0;
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) c += (m_.flat.T[i][a] == m_.flat.T[j][b]);
    return c == 0 ? Adjacency::None : (c == 1 ? Adjacency::Vertex : (c == 2 ? Adjacency::Edge : Adjacency::Coincident));
}

real CurvedKernelEntries::distance_to_element(const Vec3& x, std::size_t j) const {
    // untere Schranke: Abstand zum Sehnendreieck minus groesste Abweichung der Flaeche davon (4/3 der Kantenmitten-Abweichung)
    return point_triangle_distance(x, m_.flat.vertices(j)) - 4.0 / 3.0 * m_.bulge[j];
}

real CurvedKernelEntries::distance_to_boundary(const Vec3& x, std::size_t j) const {
    // je Kante die quadratische Randkurve X(t) (t in [0, 1]), Minimum von |x - X(t)| per Goldenem Schnitt (auf der kurzen,
    // schwach gekruemmten Kurve unimodal)
    real dmin = 1e300;
    for (int e = 0; e < 3; ++e) {
        auto at = [&](real t) { std::array<real, 3> l{0, 0, 0}; l[e] = 1 - t; l[(e + 1) % 3] = t; return norm(x - gX(j, l)); };
        const real g = 0.5 * (std::sqrt(5.0) - 1);
        real a = 0, b = 1, c = b - g * (b - a), d = a + g * (b - a), fc = at(c), fd = at(d);
        for (int it = 0; it < 30; ++it) {
            if (fc < fd) { b = d; d = c; fd = fc; c = b - g * (b - a); fc = at(c); }
            else { a = c; c = d; fc = fd; d = a + g * (b - a); fd = at(d); }
        }
        dmin = std::min({dmin, fc, fd, at(0.0), at(1.0)});
    }
    return dmin;
}

real CurvedKernelEntries::distance_to_curved(const Vec3& x, std::size_t j) const {
    const Tangent T = tangent_at(x, j);
    if (std::min({T.lam[0], T.lam[1], T.lam[2]}) > 1e-12) return norm(x - gX(j, T.lam));   // Fusspunkt im Inneren
    return distance_to_boundary(x, j);
}

CurvedBlock CurvedKernelEntries::to_psi(std::size_t i, std::size_t j, const CurvedBlock& L) const {
    const auto& Si = S_[i]; const auto& Sj = S_[j];
    CurvedBlock T = zero_block(), R = zero_block();
    for (int k = 0; k < 3; ++k) for (int b = 0; b < 3; ++b) for (int a = 0; a < 3; ++a)
        for (int c = 0; c < kCurvedComps; ++c) T[k * 3 + b][c] += Si[k * 3 + a] * L[a * 3 + b][c];
    for (int k = 0; k < 3; ++k) for (int l = 0; l < 3; ++l) for (int b = 0; b < 3; ++b)
        for (int c = 0; c < kCurvedComps; ++c) R[k * 3 + l][c] += T[k * 3 + b][c] * Sj[l * 3 + b];
    return R;
}

CurvedKernelEntries::CurvedKernelEntries(const QuadraticMesh& mesh, cplx k, std::shared_ptr<const CurvedNearStatic> st, EntryParams prm,
                                         CurvedNearParams np)
    : CurvedKernelEntries(mesh, k, [&] { EntryParams p = prm; p.cache_near = false; return p; }(), np) {
    prm_ = prm;
    if (!st) throw std::invalid_argument("CurvedKernelEntries: keine statischen Nahanteile");
    if (st->elements != mesh.size() || std::abs(st->checksum - curved_mesh_checksum(mesh)) > 1e-9 * (1 + std::abs(st->checksum)))
        throw std::invalid_argument("CurvedKernelEntries: statische Nahanteile gehoeren zu einem anderen Netz");
    if (!same_near_quadrature(st->prm, st->np, prm, np))
        throw std::invalid_argument("CurvedKernelEntries: statische Nahanteile mit anderen Quadraturparametern");
    st_ = std::move(st);
    if (prm_.cache_near) build_near_cache();
}

bool same_near_quadrature(const EntryParams& a, const CurvedNearParams& x, const EntryParams& b, const CurvedNearParams& y) {
    return a.ss_order == b.ss_order && x.outer_ratio == y.outer_ratio && x.inner_ratio == y.inner_ratio && x.outer_depth == y.outer_depth &&
           x.inner_depth == y.inner_depth && x.subtract == y.subtract && x.subtract_outer_ratio == y.subtract_outer_ratio &&
           x.correction_ratio == y.correction_ratio && x.outer_rule == y.outer_rule && x.correction_rule == y.correction_rule &&
           x.ss_orders == y.ss_orders && x.adapt_to_boundary == y.adapt_to_boundary && x.polar_radial == y.polar_radial &&
           x.polar_angular == y.polar_angular && x.polar_below == y.polar_below;
}

std::shared_ptr<const CurvedNearStatic> curved_near_static_part(const CurvedNearStatic& st, const QuadraticMesh& part, std::size_t begin) {
    const std::size_t n = part.size();
    if (begin + n > st.elements) throw std::invalid_argument("curved_near_static_part: Teil ausserhalb des Netzes");
    auto out = std::make_shared<CurvedNearStatic>();
    out->elements = n; out->checksum = curved_mesh_checksum(part); out->prm = st.prm; out->np = st.np;
    out->nb.resize(n); out->P.resize(n); if (st.with_a4()) out->A4.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t gi = begin + i;
        for (std::size_t a = 0; a < st.nb[gi].size(); ++a) {
            const std::size_t gj = st.nb[gi][a];
            if (gj < begin || gj >= begin + n) continue;
            out->nb[i].push_back(gj - begin); out->P[i].push_back(st.P[gi][a]);
            if (st.with_a4()) out->A4[i].push_back(st.A4[gi][a]);
        }
    }
    return out;
}

std::shared_ptr<const CurvedNearStatic> CurvedNearCache::get(const QuadraticMesh& mesh, const EntryParams& ep, const CurvedNearParams& np) {
    const real cs = curved_mesh_checksum(mesh);
    std::lock_guard<std::mutex> lk(mu_);
    for (const auto& it : items_)
        if (it->elements == mesh.size() && std::abs(it->checksum - cs) <= 1e-9 * (1 + std::abs(cs)) && same_near_quadrature(it->prm, it->np, ep, np)) {
            ++hits_; return it;
        }
    ++misses_;
    items_.push_back(curved_near_static(mesh, ep, np));
    return items_.back();
}
void CurvedNearCache::put(std::shared_ptr<const CurvedNearStatic> st) { std::lock_guard<std::mutex> lk(mu_); if (st) items_.push_back(std::move(st)); }
std::size_t CurvedNearCache::size() const { std::lock_guard<std::mutex> lk(mu_); return items_.size(); }
std::size_t CurvedNearCache::hits() const { std::lock_guard<std::mutex> lk(mu_); return hits_; }
std::size_t CurvedNearCache::misses() const { std::lock_guard<std::mutex> lk(mu_); return misses_; }
double CurvedNearCache::seconds() const { std::lock_guard<std::mutex> lk(mu_); double t = 0; for (const auto& it : items_) t += it->seconds; return t; }
void CurvedNearCache::clear() { std::lock_guard<std::mutex> lk(mu_); items_.clear(); hits_ = misses_ = 0; }

real curved_mesh_checksum(const QuadraticMesh& m) {
    real s = 0; std::size_t c = 0;
    for (const Vec3& p : m.flat.P) s += (++c % 7 + 1) * (p.x + 2 * p.y + 3 * p.z);
    for (const auto& M : m.mid) for (const Vec3& p : M) s += (++c % 5 + 1) * (3 * p.x + p.y + 2 * p.z);
    return s + static_cast<real>(m.flat.T.size());
}

namespace {
// Rest R_k = Phi_k n - A_0 - (-ik) A_1 - k^2 A_2 (s, v); fuer |k| r < 0,5 als Reihe (keine Ausloeschung)
KernelValue kernel_rest(const Vec3& z, cplx k, bool a4) {
    const real r = norm(z);
    const cplx ik = cplx(0, 1) * k;
    if (r == 0) return {-(ik * ik) / (4 * pi), -(ik * ik * ik) / (12 * pi)};   // Grenzwerte (n = 1 bzw. n = 3 der Reihen)
    if (std::abs(k) * r < 0.5) {
        // Rest der Reihen: s ohne n = 0, 2; v ohne n = 2 (und n = 4 mit A_4)
        cplx s = 0, v = 0, t = ik;                                       // t = (ik)^n r^{n-1} / n! fuer n = 1
        const real ir2 = 1 / (r * r);
        for (int n = 1; n <= 24; ++n) {
            if (n != 2) s += ik * t;
            if (n >= 3 && !(a4 && n == 4)) v += static_cast<real>(n - 1) * t * ir2;
            t *= ik * r / static_cast<real>(n + 1);
        }
        return {-s / (4 * pi), -v / (4 * pi)};
    }
    const cplx e = std::exp(ik * r), ik3 = ik * ik * ik, ik4 = ik3 * ik;
    return {-ik * (e - 1.0) / (4 * pi * r) + ik3 * r / (8 * pi),
            (e * (1.0 - ik * r) - 1.0) / (4 * pi * r * r * r) - k * k / (8 * pi * r) + (a4 ? ik4 * r / (32 * pi) : cplx(0))};
}
}  // namespace

CurvedBlock CurvedKernelEntries::block_remainder(std::size_t i, std::size_t j) const {
    CurvedBlock K = zero_block();
    const int nq = q7_.q;
    const Vec3* x = q7_.points(i); const auto* gx = &psiw_[i * nq];
    const Vec3* y = q7_.points(j); const Vec3* ny = q7_.normals(j); const auto* gy = &psiw_[j * nq];
    for (int p = 0; p < nq; ++p) {
        std::array<CurvedComp, 3> T;
        for (auto& t : T) t.fill(cplx(0));
        for (int q = 0; q < nq; ++q) {
            const Vec3 z = x[p] - y[q]; const KernelValue kv = kernel_rest(z, k_, st_ && st_->with_a4());
            const CurvedComp c = comps7(z, ny[q], kv.s, kv.vcoef);
            for (int b = 0; b < 3; ++b) { const real g = gy[q][b]; for (int cc = 0; cc < kCurvedComps; ++cc) T[b][cc] += g * c[cc]; }
        }
        for (int a = 0; a < 3; ++a) {
            const real g = gx[p][a];
            for (int b = 0; b < 3; ++b) { CurvedComp& kk = K[a * 3 + b]; for (int cc = 0; cc < kCurvedComps; ++cc) kk[cc] += g * T[b][cc]; }
        }
    }
    return K;
}

std::vector<std::vector<std::size_t>> CurvedKernelEntries::near_lists() const {
    const std::size_t N = m_.size();
    std::vector<std::vector<std::size_t>> nb(N);
    CBEM_OMP(omp parallel for schedule(dynamic, 8))
    for (long i = 0; i < static_cast<long>(N); ++i)
        for (std::size_t j = 0; j < N; ++j) if (is_near(i, j)) nb[i].push_back(j);   // is_near ist symmetrisch
    return nb;
}

std::vector<std::vector<CurvedBlock>> CurvedKernelEntries::near_blocks(const std::vector<std::vector<std::size_t>>& nb) const {
    const std::size_t N = m_.size();
    std::vector<std::vector<CurvedBlock>> val(N);
    // Ecken- und Kantenpaare je einmal fuer (i, j) und (j, i) (v0.57); (j, i) zunaechst bei i abgelegt, danach einsortiert
    std::vector<std::vector<std::pair<std::size_t, CurvedBlock>>> partner(N);
    CBEM_OMP(omp parallel for schedule(dynamic, 8))
    for (long i = 0; i < static_cast<long>(N); ++i) {
        val[i].resize(nb[i].size());
        for (std::size_t a = 0; a < nb[i].size(); ++a) {
            const std::size_t j = nb[i][a];
            const Adjacency adj = adjacency(i, j);
            if (adj == Adjacency::Vertex || adj == Adjacency::Edge) {
                if (j < static_cast<std::size_t>(i)) continue;                // vom Partner berechnet
                CurvedBlock Kij, Kji;
                lambda_sauter_schwab_pair(i, j, adj, Kij, Kji);
                val[i][a] = to_psi(i, j, Kij);
                partner[i].emplace_back(j, to_psi(j, i, Kji));
            } else val[i][a] = to_psi(i, j, adj == Adjacency::Coincident ? lambda_sauter_schwab(i, j, adj) : lambda_near(i, j));
        }
    }
    for (std::size_t i = 0; i < N; ++i)
        for (auto& [j, K] : partner[i]) {
            const std::size_t a = std::lower_bound(nb[j].begin(), nb[j].end(), i) - nb[j].begin();
            val[j][a] = K;
        }
    return val;
}

std::shared_ptr<const CurvedNearStatic> curved_near_static(const QuadraticMesh& mesh, EntryParams prm, CurvedNearParams np, bool with_a4) {
    const auto t0 = std::chrono::steady_clock::now();
    auto st = std::make_shared<CurvedNearStatic>();
    st->elements = mesh.size(); st->checksum = curved_mesh_checksum(mesh); st->prm = prm; st->np = np;
    EntryParams p0 = prm; p0.cache_near = false;
    CurvedKernelEntries E(mesh, 0.0, p0, np);
    st->nb = E.near_lists();
    st->P.resize(mesh.size());
    {
        E.set_static_mode(0);                                            // ein Durchlauf: A_0 ... A_3 gepackt
        const auto val = E.near_blocks(st->nb);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            st->P[i].resize(val[i].size());
            for (std::size_t a = 0; a < val[i].size(); ++a)
                for (int c = 0; c < 9; ++c) for (int q = 0; q < kCurvedComps; ++q)
                    st->P[i][a][c * kCurvedComps + q] = std::complex<float>(static_cast<float>(val[i][a][c][q].real()), static_cast<float>(val[i][a][c][q].imag()));
        }
    }
    if (with_a4) {
        E.set_static_mode(4);
        const auto val = E.near_blocks(st->nb);
        st->A4.resize(mesh.size());
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            st->A4[i].resize(val[i].size());
            for (std::size_t a = 0; a < val[i].size(); ++a)
                for (int c = 0; c < 9; ++c) for (int q = 0; q < kCurvedComps; ++q) st->A4[i][a][c * kCurvedComps + q] = static_cast<float>(val[i][a][c][q].real());
        }
    }
    st->seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

void CurvedKernelEntries::build_near_cache() {
    auto t0 = std::chrono::steady_clock::now();
    const std::size_t N = m_.size();
    std::vector<std::vector<std::size_t>> nb;
    std::vector<std::vector<CurvedBlock>> val;
    if (st_) {                                                           // A_0 + (-ik) A_1 + k^2 A_2 + R_k
        nb = st_->nb; val.resize(N);
        const cplx ik = cplx(0, 1) * k_;
        // Koeffizienten: Vektor-Komponenten A_0 + k^2 A_2 (+ k^4/8 ... A_4), Skalar-Komponenten -ik A_1 - (ik)^3/2 A_3
        const cplx cv0 = 1.0, cv2 = k_ * k_, cs1 = -ik, cs3 = -ik * ik * ik / 2.0, c4 = -ik * ik * ik * ik / 8.0;
        const bool a4 = st_->with_a4();
        CBEM_OMP(omp parallel for schedule(dynamic, 8))
        for (long i = 0; i < static_cast<long>(N); ++i) {
            val[i].resize(nb[i].size());
            for (std::size_t a = 0; a < nb[i].size(); ++a) {
                CurvedBlock K = block_remainder(i, nb[i][a]);
                const auto& P = st_->P[i][a];
                for (int cc = 0; cc < 9; ++cc) for (int q = 0; q < kCurvedComps; ++q) {
                    const std::complex<float> pk = P[cc * kCurvedComps + q];
                    const bool scal = q >= 1 && q <= 3;
                    K[cc][q] += scal ? cs1 * real(pk.real()) + cs3 * real(pk.imag()) : cv0 * real(pk.real()) + cv2 * real(pk.imag());
                    if (a4 && !scal) K[cc][q] += c4 * real(st_->A4[i][a][cc * kCurvedComps + q]);
                }
                val[i][a] = K;
            }
        }
    } else { nb = near_lists(); val = near_blocks(nb); }
    cache_.assign(N, {});
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t a = 0; a < nb[i].size(); ++a) cache_[i].emplace_back(nb[i][a], val[i][a]);
        n_near_ += nb[i].size();
    }
    cached_ = true;
    t_near_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

CurvedBlock CurvedKernelEntries::block(std::size_t i, std::size_t j) const {
    if (cached_) {
        const auto& row = cache_[i];
        auto it = std::lower_bound(row.begin(), row.end(), j, [](const auto& e, std::size_t v) { return e.first < v; });
        if (it != row.end() && it->first == j) return it->second;
        return block_far(i, j);
    }
    return to_psi(i, j, lambda_exact(i, j));
}

CurvedBlock CurvedKernelEntries::block_far(std::size_t i, std::size_t j) const {
    // wie to_psi(lambda_far): Gewichte w psi_a statt w lambda_a, zweistufig kontrahiert (erst ueber y, dann ueber x)
    CurvedBlock K = zero_block();
    const int nq = q7_.q;
    const Vec3* x = q7_.points(i); const auto* gx = &psiw_[i * nq];
    const Vec3* y = q7_.points(j); const Vec3* ny = q7_.normals(j); const auto* gy = &psiw_[j * nq];
    for (int p = 0; p < nq; ++p) {
        std::array<CurvedComp, 3> T;
        for (auto& t : T) t.fill(cplx(0));
        for (int q = 0; q < nq; ++q) {
            const Vec3 z = x[p] - y[q]; const KernelValue kv = dirac_kernel_fast(z, k_);
            const CurvedComp c = comps7(z, ny[q], kv.s, kv.vcoef);
            for (int b = 0; b < 3; ++b) { const real g = gy[q][b]; for (int cc = 0; cc < kCurvedComps; ++cc) T[b][cc] += g * c[cc]; }
        }
        for (int a = 0; a < 3; ++a) {
            const real g = gx[p][a];
            for (int b = 0; b < 3; ++b) { CurvedComp& k = K[a * 3 + b]; for (int cc = 0; cc < kCurvedComps; ++cc) k[cc] += g * T[b][cc]; }
        }
    }
    return K;
}

CurvedBlock CurvedKernelEntries::lambda_exact(std::size_t i, std::size_t j) const {
    if (!is_near(i, j)) return lambda_far(i, j);
    const Adjacency a = adjacency(i, j);
    if (a != Adjacency::None) return lambda_sauter_schwab(i, j, a);
    return lambda_near(i, j);
}

CurvedBlock CurvedKernelEntries::lambda_far(std::size_t i, std::size_t j) const {
    CurvedBlock K = zero_block();
    const Vec3* x = q7_.points(i); const real* wx = q7_.weights(i);
    const Vec3* y = q7_.points(j); const Vec3* ny = q7_.normals(j); const real* wy = q7_.weights(j);
    for (int p = 0; p < q7_.q; ++p)
        for (int q = 0; q < q7_.q; ++q) {
            const Vec3 z = x[p] - y[q]; const KernelValue kv = dirac_kernel_fast(z, k_);
            acc(K, q7_.lam[p], q7_.lam[q], wx[p] * wy[q], comps7(z, ny[q], kv.s, kv.vcoef));
        }
    return K;
}

void CurvedKernelEntries::inner(const Vec3& x, std::size_t j, const Tri& tri, real aref, int depth, std::array<CurvedComp, 3>& out) const {
    const Vec3 c0 = gX(j, tri[0]), c1 = gX(j, tri[1]), c2 = gX(j, tri[2]);
    const Vec3 c = (c0 + c1 + c2) / 3.0;
    const real rho = std::max(norm(c0 - c), std::max(norm(c1 - c), norm(c2 - c)));
    const real d = norm(x - c) - rho;
    if (depth < np_.inner_depth && !(rho < np_.inner_ratio * d)) {
        const real l01 = norm(c1 - c0), l12 = norm(c2 - c1), l20 = norm(c0 - c2);
        int e = (l01 >= l12 && l01 >= l20) ? 0 : (l12 >= l20 ? 1 : 2);
        const auto& A = tri[e]; const auto& B = tri[(e + 1) % 3]; const auto& C = tri[(e + 2) % 3];
        const std::array<real, 3> M = {(A[0] + B[0]) / 2, (A[1] + B[1]) / 2, (A[2] + B[2]) / 2};
        inner(x, j, {A, M, C}, aref / 2, depth + 1, out);
        inner(x, j, {M, B, C}, aref / 2, depth + 1, out);
        return;
    }
    for (std::size_t p = 0; p < r7_.w.size(); ++p) {
        std::array<real, 3> l;
        for (int k = 0; k < 3; ++k) l[k] = r7_.bary[p][0] * tri[0][k] + r7_.bary[p][1] * tri[1][k] + r7_.bary[p][2] * tri[2][k];
        Vec3 n; const real J = gJ(j, l, &n);
        const Vec3 z = x - gX(j, l); const KernelValue kv = kern(z);
        const CurvedComp cc = comps7(z, n, kv.s, kv.vcoef);
        const real w = r7_.w[p] * aref * J;
        for (int b = 0; b < 3; ++b) for (int q = 0; q < kCurvedComps; ++q) out[b][q] += w * l[b] * cc[q];
    }
}

void CurvedKernelEntries::outer(std::size_t i, std::size_t j, const Tri& tri, real aref, int depth, CurvedBlock& K) const {
    const Vec3 c0 = gX(i, tri[0]), c1 = gX(i, tri[1]), c2 = gX(i, tri[2]);
    const Vec3 c = (c0 + c1 + c2) / 3.0;
    const real rho = std::max(norm(c0 - c), std::max(norm(c1 - c), norm(c2 - c)));
    real d;
    if (np_.adapt_to_boundary) {
        // Abstand zur gekruemmten Flaeche; Hoehen der Ecken ueber ihren Fusspunkten mit gleichem Vorzeichen: Teilstueck auf
        // einer Seite, dann Abstand zum Rand des inneren Elements
        d = distance_to_curved(c, j) - rho;
        real wmin = 1e300, wmax = -1e300;
        for (const Vec3* p : {&c0, &c1, &c2}) {
            const Tangent T = tangent_at(*p, j);
            const real w = dot(*p - gX(j, T.lam), T.n);
            wmin = std::min(wmin, w); wmax = std::max(wmax, w);
        }
        const real tolw = 1e-12 * m_.flat.hmax[j];
        if (wmin > tolw || wmax < -tolw) d = std::max(d, distance_to_boundary(c, j) - rho);
    } else d = distance_to_element(c, j) - rho;
    const real ratio = np_.subtract ? np_.subtract_outer_ratio : np_.outer_ratio;
    if (depth < np_.outer_depth && !(rho < ratio * d)) {
        const real l01 = norm(c1 - c0), l12 = norm(c2 - c1), l20 = norm(c0 - c2);
        int e = (l01 >= l12 && l01 >= l20) ? 0 : (l12 >= l20 ? 1 : 2);
        const auto& A = tri[e]; const auto& B = tri[(e + 1) % 3]; const auto& C = tri[(e + 2) % 3];
        const std::array<real, 3> M = {(A[0] + B[0]) / 2, (A[1] + B[1]) / 2, (A[2] + B[2]) / 2};
        outer(i, j, {A, M, C}, aref / 2, depth + 1, K);
        outer(i, j, {M, B, C}, aref / 2, depth + 1, K);
        return;
    }
    for (std::size_t p = 0; p < ro_.w.size(); ++p) {
        std::array<real, 3> l;
        for (int k = 0; k < 3; ++k) l[k] = ro_.bary[p][0] * tri[0][k] + ro_.bary[p][1] * tri[1][k] + ro_.bary[p][2] * tri[2][k];
        const real w = ro_.w[p] * aref * gJ(i, l);
        std::array<CurvedComp, 3> in; for (auto& v : in) v.fill(cplx(0));
        if (np_.subtract) inner_subtracted(gX(i, l), j, in);
        else inner(gX(i, l), j, kRef, 0.5, 0, in);
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) for (int q = 0; q < kCurvedComps; ++q) K[a * 3 + b][q] += w * l[a] * in[b][q];
    }
}

CurvedKernelEntries::Tangent CurvedKernelEntries::tangent_at(const Vec3& x, std::size_t j) const {
    // Fusspunkt: Projektion auf das Sehnendreieck (baryzentrisch, in das Dreieck geklemmt), dann zwei Newton-Schritte auf der
    // gekruemmten Flaeche (Genauigkeit beeinflusst nur die Wirksamkeit der Subtraktion, nicht ihre Richtigkeit)
    const auto v = m_.flat.vertices(j); const Vec3& nf = m_.flat.normal[j];
    const real A2 = dot(cross(v[1] - v[0], v[2] - v[0]), nf);
    std::array<real, 3> l;
    for (int k = 0; k < 3; ++k) l[k] = dot(cross(v[(k + 2) % 3] - v[(k + 1) % 3], x - v[(k + 1) % 3]), nf) / A2;
    auto clamp = [](std::array<real, 3>& q) {
        real s = 0; for (auto& c : q) { c = std::max(c, 0.0); s += c; }
        for (auto& c : q) c /= s;
    };
    clamp(l);
    for (int it = 0; it < 2; ++it) {
        Vec3 Xu, Xv; gFrame(j, l, Xu, Xv);
        const Vec3 r = x - gX(j, l);
        const real a11 = dot(Xu, Xu), a12 = dot(Xu, Xv), a22 = dot(Xv, Xv), b1 = dot(r, Xu), b2 = dot(r, Xv);
        const real det = a11 * a22 - a12 * a12;
        const real du = (a22 * b1 - a12 * b2) / det, dv = (a11 * b2 - a12 * b1) / det;
        l = {l[0] - du - dv, l[1] + du, l[2] + dv};
        clamp(l);
    }
    Tangent T; T.lam = l;
    gFrame(j, l, T.Xu, T.Xv);
    const Vec3 c = cross(T.Xu, T.Xv); T.J = norm(c); T.n = c / T.J;
    T.X0 = gX(j, l) - T.Xu * l[1] - T.Xv * l[2];                     // X_aff(u, v) = X0 + Xu u + Xv v
    return T;
}

void CurvedKernelEntries::inner_subtracted(const Vec3& x, std::size_t j, std::array<CurvedComp, 3>& out) const {
    const Tangent T = tangent_at(x, j);
    // analytisch: singulaerer Kern ueber dem Tangentialdreieck mit n(u*), Gewichte lambda_b (dS = J(u*) du dv)
    const std::array<Vec3, 3> tri = {T.X0, T.X0 + T.Xu, T.X0 + T.Xv};
    std::array<Vec3, 3> Ig; std::array<real, 3> Ii;
    triangle_integrals_linear(x, tri, T.n, Ig, Ii);
    const cplx ik = cplx(0, 1) * k_;
    for (int b = 0; b < 3; ++b) {                                      // gepackt: Realteil A_0 (z/r^3), A_1 (1/r); A_4: nichts
        if (kmode_ == 4) break;
        const CurvedComp c = comps7(Ig[b] / (4 * pi), T.n, kmode_ < 0 ? -ik * Ii[b] / (4 * pi) : cplx(Ii[b] / (4 * pi)), 1.0);
        for (int q = 0; q < kCurvedComps; ++q) out[b][q] += c[q];
    }
    if (np_.polar_radial > 0 && norm(x - gX(j, T.lam)) < np_.polar_below * m_.flat.hmax[j]) correction_polar(x, j, T, out);
    else correction(x, j, T, kRef, 0.5, 0, out);
}

void CurvedKernelEntries::correction_polar(const Vec3& x, std::size_t j, const Tangent& T, std::array<CurvedComp, 3>& out) const {
    const real hx = norm(x - gX(j, T.lam));                          // Abstand vom Fusspunkt
    const real P[2] = {T.lam[1], T.lam[2]};                          // Fusspunkt in (u, v)
    auto phys = [&](real du, real dv) { return norm(T.Xu * du + T.Xv * dv); };   // Laenge im Tangentialmass
    static const real V[3][2] = {{0, 0}, {1, 0}, {0, 1}};
    for (int e = 0; e < 3; ++e) {
        const real* A = V[e]; const real* B = V[(e + 1) % 3];
        const real a2 = std::abs((A[0] - P[0]) * (B[1] - A[1]) - (A[1] - P[1]) * (B[0] - A[0]));   // 2 x Flaeche des Teildreiecks
        if (a2 < 1e-14) continue;                                     // Fusspunkt auf dieser Kante
        // Lotfusspunkt F des Fusspunkts auf der Kante AB (im Tangentialmass), Teilung in [F, A] und [F, B]
        const Vec3 ab = T.Xu * (B[0] - A[0]) + T.Xv * (B[1] - A[1]), ap = T.Xu * (P[0] - A[0]) + T.Xv * (P[1] - A[1]);
        const real tf = std::max(0.0, std::min(1.0, dot(ap, ab) / dot(ab, ab)));
        const real F[2] = {A[0] + tf * (B[0] - A[0]), A[1] + tf * (B[1] - A[1])};
        const real hp = phys(F[0] - P[0], F[1] - P[1]);              // Lotabstand
        for (const real* E : {A, B}) {
            const real len = phys(E[0] - F[0], E[1] - F[1]);
            if (len < 1e-14 * phys(B[0] - A[0], B[1] - A[1])) continue;
            const real b2 = std::abs((F[0] - P[0]) * (E[1] - F[1]) - (F[1] - P[1]) * (E[0] - F[0]));   // 2 x Flaeche (P, F, E)
            if (b2 < 1e-16) continue;
            const real ds = std::max(hp / len, 1e-14), ms = std::asinh(1.0 / ds);
            for (std::size_t q = 0; q < pa_x_.size(); ++q) {
                const real s = ds * std::sinh(ms * pa_x_[q]), dsw = ds * ms * std::cosh(ms * pa_x_[q]) * pa_w_[q];
                const real D0 = F[0] + s * (E[0] - F[0]) - P[0], D1 = F[1] + s * (E[1] - F[1]) - P[1];   // Strahl zur Kante
                const real L = phys(D0, D1);
                const real delta = std::max(hx / L, 1e-14), mu = std::asinh(1.0 / delta);
                for (std::size_t r = 0; r < pr_x_.size(); ++r) {
                    const real t = pr_x_[r];
                    const real rho = delta * std::sinh(mu * t), drho = delta * mu * std::cosh(mu * t);
                    const real u = P[0] + rho * D0, v = P[1] + rho * D1;
                    correction_point(x, j, T, {1 - u - v, u, v}, dsw * pr_w_[r] * drho * rho * b2, out);
                }
            }
        }
    }
}

void CurvedKernelEntries::correction(const Vec3& x, std::size_t j, const Tangent& T, const Tri& tri, real aref, int depth,
                                     std::array<CurvedComp, 3>& out) const {
    const Vec3 c0 = gX(j, tri[0]), c1 = gX(j, tri[1]), c2 = gX(j, tri[2]);
    const Vec3 c = (c0 + c1 + c2) / 3.0;
    const real rho = std::max(norm(c0 - c), std::max(norm(c1 - c), norm(c2 - c)));
    const real d = norm(x - c) - rho;
    if (depth < np_.inner_depth && !(rho < np_.correction_ratio * d)) {
        const real l01 = norm(c1 - c0), l12 = norm(c2 - c1), l20 = norm(c0 - c2);
        int e = (l01 >= l12 && l01 >= l20) ? 0 : (l12 >= l20 ? 1 : 2);
        const auto& A = tri[e]; const auto& B = tri[(e + 1) % 3]; const auto& C = tri[(e + 2) % 3];
        const std::array<real, 3> M = {(A[0] + B[0]) / 2, (A[1] + B[1]) / 2, (A[2] + B[2]) / 2};
        correction(x, j, T, {A, M, C}, aref / 2, depth + 1, out);
        correction(x, j, T, {M, B, C}, aref / 2, depth + 1, out);
        return;
    }
    for (std::size_t p = 0; p < rc_.w.size(); ++p) {
        std::array<real, 3> l;
        for (int k = 0; k < 3; ++k) l[k] = rc_.bary[p][0] * tri[0][k] + rc_.bary[p][1] * tri[1][k] + rc_.bary[p][2] * tri[2][k];
        correction_point(x, j, T, l, rc_.w[p] * aref, out);
    }
}

// Rest im Parameterpunkt l mit Gewicht w (Referenzmass du dv): lambda_b (J f(x - X) n - J(u*) f_sing(x - X_aff) n(u*))
void CurvedKernelEntries::correction_point(const Vec3& x, std::size_t j, const Tangent& T, const std::array<real, 3>& l, real w,
                                           std::array<CurvedComp, 3>& out) const {
    const cplx ik = cplx(0, 1) * k_;
    Vec3 n; const real J = gJ(j, l, &n);
    const Vec3 z = x - gX(j, l); const KernelValue kv = kern(z);
    const CurvedComp full = comps7(z, n, kv.s, kv.vcoef);
    const Vec3 za = x - (T.X0 + T.Xu * l[1] + T.Xv * l[2]);              // Tangentialdreieck, gleicher Parameter
    const real ra = norm(za);
    const cplx ss = kmode_ < 0 ? -ik / (4 * pi * ra) : kmode_ == 0 ? cplx(1.0 / (4 * pi * ra)) : cplx(0);
    const cplx sv = kmode_ <= 0 ? cplx(1.0 / (4 * pi * ra * ra * ra)) : cplx(0);
    const CurvedComp sing = comps7(za, T.n, ss, sv);
    for (int b = 0; b < 3; ++b) {
        const real wb = w * l[b];
        for (int q = 0; q < kCurvedComps; ++q) out[b][q] += wb * (J * full[q] - T.J * sing[q]);
    }
}

CurvedBlock CurvedKernelEntries::lambda_near(std::size_t i, std::size_t j) const {
    CurvedBlock K = zero_block();
    outer(i, j, kRef, 0.5, 0, K);
    return K;
}

CurvedBlock CurvedKernelEntries::lambda_sauter_schwab(std::size_t i, std::size_t j, Adjacency adj) const {
    CurvedBlock K = zero_block();
    sauter_schwab(i, j, adj, K, nullptr);
    return K;
}

void CurvedKernelEntries::lambda_sauter_schwab_pair(std::size_t i, std::size_t j, Adjacency adj, CurvedBlock& Kij, CurvedBlock& Kji) const {
    if (adj == Adjacency::Coincident || adj == Adjacency::None) throw std::invalid_argument("lambda_sauter_schwab_pair: nur Ecke oder Kante");
    Kij = zero_block(); Kji = zero_block();
    sauter_schwab(i, j, adj, Kij, &Kji);
}

// Regel auf tau_i x tau_j; mit Kt zugleich der Block (j, i): x' = y auf tau_j, y' = x auf tau_i, z' = -z, Normale n(x)
void CurvedKernelEntries::sauter_schwab(std::size_t i, std::size_t j, Adjacency adj, CurvedBlock& K, CurvedBlock* Kt) const {
    const auto& T = m_.flat.T;
    std::array<int, 3> ti = T[i], tj = T[j];
    if (adj == Adjacency::Edge || adj == Adjacency::Vertex) {             // gemeinsame Ecken zuerst (wie KernelEntries)
        std::array<int, 3> oi{}, oj{}; int ns = 0;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) if (ti[a] == tj[b]) { oi[ns] = ti[a]; oj[ns] = tj[b]; ++ns; }
        int ki = ns, kj = ns;
        for (int a = 0; a < 3; ++a) { bool sh = false; for (int q = 0; q < ns; ++q) sh |= (ti[a] == oi[q]); if (!sh) oi[ki++] = ti[a]; }
        for (int b = 0; b < 3; ++b) { bool sh = false; for (int q = 0; q < ns; ++q) sh |= (tj[b] == oj[q]); if (!sh) oj[kj++] = tj[b]; }
        ti = oi; tj = oj;
        if (adj == Adjacency::Edge) {
            const auto& P = m_.flat.P;
            auto ang = [&](int a, int b, int c) { Vec3 u = P[b] - P[a], v = P[c] - P[a]; return std::acos(dot(u, v) / (norm(u) * norm(v))); };
            real keep = ang(tj[0], tj[1], tj[2]) - ang(ti[0], ti[1], ti[2]);
            real flip = ang(tj[1], tj[0], tj[2]) - ang(ti[1], ti[0], ti[2]);
            if (flip > keep) { std::swap(ti[0], ti[1]); std::swap(tj[0], tj[1]); }
        }
    }
    // Position der umgeordneten Ecke k in der Originalreihenfolge des Elements
    int perm_i[3], perm_j[3];
    for (int k = 0; k < 3; ++k) for (int a = 0; a < 3; ++a) { if (T[i][a] == ti[k]) perm_i[k] = a; if (T[j][a] == tj[k]) perm_j[k] = a; }
    const PairRule& R = ss_[static_cast<int>(adj)];
    const bool coinc = (adj == Adjacency::Coincident);
    for (std::size_t q = 0; q < R.w.size(); ++q) {
        const real lpx[3] = {1 - R.x[q][0] - R.x[q][1], R.x[q][0], R.x[q][1]};
        const real lpy[3] = {1 - R.y[q][0] - R.y[q][1], R.y[q][0], R.y[q][1]};
        std::array<real, 3> lx{}, ly{};
        for (int k = 0; k < 3; ++k) { lx[perm_i[k]] = lpx[k]; ly[perm_j[k]] = lpy[k]; }
        Vec3 nx, ny;
        const real Jx = gJ(i, lx, &nx), Jy = gJ(j, ly, &ny);
        const Vec3 x = gX(i, lx), y = gX(j, ly), z = x - y;
        const real r = norm(z);
        if (r < 1e-14) continue;
        const KernelValue kv = kern(z);
        const real w = R.w[q] * Jx * Jy;
        if (!coinc || kmode_ == 4) {                                       // A_4: beschraenkt, ohne Zerlegung
            acc(K, lx, ly, w, comps7(z, ny, kv.s, kv.vcoef));
            if (Kt) acc(*Kt, ly, lx, w, comps7(z * -1.0, nx, kv.s, kv.vcoef));
            continue;
        }
        // Selbstterm: Rest (ohne Phi_0) normal; Phi_0 = z/(4 pi r^3) n(y) = K_a + K_s
        const cplx p0 = 1.0 / (4 * pi * r * r * r);
        acc(K, lx, ly, w, comps7(z, ny, kv.s, kv.vcoef - p0));
        const Vec3 na = (nx + ny) * 0.5, ns = (ny - nx) * 0.5;
        const CurvedComp Ka = comps7(z, na, 0.0, p0), Ks = comps7(z, ns, 0.0, p0);
        acc(K, lx, ly, w, Ks);                                            // schwach singulaer
        for (int a = 0; a < 3; ++a)                                        // Hauptwert: antisymmetrisierte Gewichte
            for (int b = 0; b < 3; ++b) {
                const real f = 0.5 * w * (lx[a] * ly[b] - ly[a] * lx[b]);
                for (int c = 0; c < kCurvedComps; ++c) K[a * 3 + b][c] += f * Ka[c];
            }
    }
}

}  // namespace cbem
