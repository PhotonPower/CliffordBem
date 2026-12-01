#include "cbem/hmatrix/curved_hmatrix.hpp"
#include "cbem/kernel/dirac_kernel.hpp"
#include "cbem/linalg/axpy8.hpp"

#include <algorithm>
#include <chrono>

namespace cbem {

namespace {
constexpr int C7 = kCurvedComps;

// Y += K Z fuer einen dichten Block; K: |R| x |C| Eintraege zu je 7 Komponenten (T = cplx oder complex<float>)
template <class T>
void dense_apply(const std::vector<std::size_t>& R, const std::vector<std::size_t>& C, const T* K, const std::vector<cplx>& Z, std::vector<cplx>& Yo) {
    const std::size_t nc = C.size();
    std::vector<cplx> buf;
    for (std::size_t a = 0; a < R.size(); ++a) {
        cplx* y = &Yo[R[a] * 8];
        real acc[16]; load8(acc, y);
        const cplx* row = row_as_double(K + a * nc * C7, nc * C7, buf);
        for (std::size_t c = 0; c < nc; ++c) {
            const cplx* k = row + c * C7;
            const cplx* z = &Z[C[c] * C7 * 8];
            for (int q = 0; q < C7; ++q) axpy8(acc, k[q], z + q * 8);
        }
        store8(y, acc);
    }
}

// Y += U V^T Z fuer einen niedrigrangigen Block; U: m x r, V: (7 n) x r, spaltenweise
template <class T>
void lr_apply(const std::vector<std::size_t>& R, const std::vector<std::size_t>& C, std::size_t r, const T* U, const T* V,
              const std::vector<cplx>& Z, std::vector<cplx>& Yo, std::vector<cplx>& tmp) {
    const std::size_t m = R.size(), n = C.size();
    tmp.assign(r * 8, cplx(0));
    for (std::size_t k = 0; k < r; ++k) {
        const T* v = V + k * C7 * n;
        real acc[16]; load8(acc, &tmp[k * 8]);
        for (int c = 0; c < C7; ++c)
            for (std::size_t j = 0; j < n; ++j) axpy8(acc, v[c * n + j], &Z[C[j] * C7 * 8 + c * 8]);
        store8(&tmp[k * 8], acc);
    }
    for (std::size_t a = 0; a < m; ++a) {
        cplx* y = &Yo[R[a] * 8];
        real acc[16]; load8(acc, y);
        for (std::size_t k = 0; k < r; ++k) axpy8(acc, U[k * m + a], &tmp[k * 8]);
        store8(y, acc);
    }
}

// ACA auf Quadraturpunkten (v0.64) fuer einen zulaessigen Block mit den Indizes R (Zeilen) und C (Spalten), je drei
// zusammenhaengende Indizes 3 t + a eines Elements. block_far summiert
//   K_c^{ab}(s, t) = sum_p sum_q (w psi_a)(x_p) (w psi_b)(y_q) A_c(G(x_p - y_q), n(y_q)),
// mit den vier Kernwerten G = (s, v z_x, v z_y, v z_z) und den sieben Komponenten A_c, linear in G mit Koeffizienten aus
// n(y_q). Die ACA approximiert G auf den Punkten (Zeilen: Punkte x, Spalten: (Kernwert m, Punkt y)) wie die gemeinsame ACA
// der ebenen Elemente: G_m(x, y) ~ sum_k u_k(x) w_km(y). Daraus
//   U(3 s + a, k)          = sum_p (w psi_a)(x_p) u_k(x_p),
//   V(c n + 3 t + b, k)    = sum_q (w psi_b)(y_q) A_c(w_k.(y_q), n(y_q)),
// also dieselbe Darstellung wie die ACA auf Elementpaaren (U: m x r, V: 7 n x r); die Nachkompression folgt im Aufrufer.
LowRank point_aca_block(const CurvedKernelEntries& E, const std::vector<std::size_t>& R, const std::vector<std::size_t>& C,
                        const HMatrixParams& prm) {
    const CurvedQuadrature& Q = E.far_quadrature();
    const std::size_t nq = static_cast<std::size_t>(Q.q), me = R.size() / 3, ne = C.size() / 3;
    const std::size_t mp = me * nq, np = ne * nq;                        // Punkte in Zeilen und Spalten
    const cplx k = E.wavenumber();
    std::vector<Vec3> xs(mp), ys(np), ny(np);
    for (std::size_t e = 0; e < me; ++e) for (std::size_t p = 0; p < nq; ++p) xs[e * nq + p] = Q.points(R[3 * e] / 3)[p];
    for (std::size_t e = 0; e < ne; ++e)
        for (std::size_t q = 0; q < nq; ++q) { ys[e * nq + q] = Q.points(C[3 * e] / 3)[q]; ny[e * nq + q] = Q.normals(C[3 * e] / 3)[q]; }
    auto kernel4 = [&](const Vec3& x, const Vec3& y, cplx* g) {
        const Vec3 z = x - y; const KernelValue kv = dirac_kernel_fast(z, k);
        g[0] = kv.s; g[1] = kv.vcoef * z.x; g[2] = kv.vcoef * z.y; g[3] = kv.vcoef * z.z;
    };
    // Spaltenzwischenspeicher je Punkt y (vier Kernwerte ueber alle Zeilenpunkte); Zeilen lesen dort, wo vorhanden
    std::vector<std::vector<cplx>> colc(np);
    RowFn row = [&](std::size_t i, cplx* out) {
        cplx g[4];
        for (std::size_t q = 0; q < np; ++q) {
            const std::vector<cplx>& cc = colc[q];
            if (!cc.empty()) { for (int c = 0; c < 4; ++c) out[c * np + q] = cc[c * mp + i]; continue; }
            kernel4(xs[i], ys[q], g);
            for (int c = 0; c < 4; ++c) out[c * np + q] = g[c];
        }
    };
    ColFn col = [&](std::size_t J, cplx* out) {
        const std::size_t c = J / np, q = J % np;
        std::vector<cplx>& cc = colc[q];
        if (cc.empty()) {
            cc.assign(4 * mp, cplx(0)); cplx g[4];
            for (std::size_t i = 0; i < mp; ++i) { kernel4(xs[i], ys[q], g); for (int m = 0; m < 4; ++m) cc[m * mp + i] = g[m]; }
        }
        std::copy(cc.begin() + c * mp, cc.begin() + (c + 1) * mp, out);
    };
    const LowRank F = aca_select(prm.aca_plus, row, col, mp, 4 * np, prm.eps);
    const std::size_t r = F.rank(), m = R.size(), n = C.size();
    LowRank B; B.U = Matrix(m, r); B.V = Matrix(C7 * n, r);
    for (std::size_t kk = 0; kk < r; ++kk) {
        const cplx* u = F.U.col(kk); cplx* U = B.U.col(kk);
        for (std::size_t e = 0; e < me; ++e) {
            const std::array<real, 3>* gx = E.far_psi_weights(R[3 * e] / 3);
            for (int a = 0; a < 3; ++a) { cplx s = 0; for (std::size_t p = 0; p < nq; ++p) s += gx[p][a] * u[e * nq + p]; U[3 * e + a] = s; }
        }
        const cplx* w = F.V.col(kk); cplx* V = B.V.col(kk);
        for (std::size_t e = 0; e < ne; ++e) {
            const std::array<real, 3>* gy = E.far_psi_weights(C[3 * e] / 3);
            cplx acc[3][C7] = {};
            for (std::size_t q = 0; q < nq; ++q) {
                const std::size_t j = e * nq + q; const Vec3& nn = ny[j];
                const cplx w0 = w[j], w1 = w[np + j], w2 = w[2 * np + j], w3 = w[3 * np + j];
                const cplx A[C7] = {w1 * nn.x + w2 * nn.y + w3 * nn.z, w0 * nn.x, w0 * nn.y, w0 * nn.z,
                                    w1 * nn.y - w2 * nn.x, w1 * nn.z - w3 * nn.x, w2 * nn.z - w3 * nn.y};
                for (int b = 0; b < 3; ++b) { const real g = gy[q][b]; for (int c = 0; c < C7; ++c) acc[b][c] += g * A[c]; }
            }
            for (int b = 0; b < 3; ++b) for (int c = 0; c < C7; ++c) V[c * n + 3 * e + b] = acc[b][c];
        }
    }
    return B;
}

std::vector<std::complex<float>> to_float(const cplx* p, std::size_t n) {
    std::vector<std::complex<float>> f(n);
    for (std::size_t i = 0; i < n; ++i) f[i] = std::complex<float>(static_cast<float>(p[i].real()), static_cast<float>(p[i].imag()));
    return f;
}
}

CurvedHMatrix::CurvedHMatrix(const CurvedKernelEntries& E, HMatrixParams prm)
    : N_(E.size()), prm_(prm), tree_(E.mesh().flat, std::max<std::size_t>(1, prm.leaf / 3)), k_(E.wavenumber()) {
    auto t0 = std::chrono::steady_clock::now();
    std::vector<std::size_t> perm; perm.reserve(3 * tree_.perm.size());
    for (std::size_t t : tree_.perm) for (std::size_t a = 0; a < 3; ++a) perm.push_back(3 * t + a);
    tree_.perm = std::move(perm);
    for (auto& nd : tree_.nodes) { nd.begin *= 3; nd.end *= 3; }
    std::vector<std::pair<int, int>> adm, inadm;
    partition(0, 0, adm, inadm);
    auto idx = [&](int node) {
        const ClusterNode& c = tree_.nodes[node];
        return std::vector<std::size_t>(tree_.perm.begin() + c.begin, tree_.perm.begin() + c.end);
    };
    dense_.resize(inadm.size());
    CBEM_OMP(omp parallel for schedule(dynamic))
    for (long b = 0; b < static_cast<long>(inadm.size()); ++b) {
        Dense& D = dense_[b];
        D.R = idx(inadm[b].first); D.C = idx(inadm[b].second);
        const std::size_t nc = D.C.size();
        D.K.resize(D.R.size() * nc);
        for (std::size_t a = 0; a < D.R.size(); a += 3)
            for (std::size_t c = 0; c < nc; c += 3) {
                const CurvedBlock Bk = E.block(D.R[a] / 3, D.C[c] / 3);
                for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) D.K[(a + p) * nc + c + q] = Bk[p * 3 + q];
            }
    }
    lr_.resize(adm.size());
    CBEM_OMP(omp parallel for schedule(dynamic))
    for (long b = 0; b < static_cast<long>(adm.size()); ++b) {
        LR& B = lr_[b];
        B.R = idx(adm[b].first); B.C = idx(adm[b].second);
        const std::size_t m = B.R.size(), n = B.C.size();
        const bool ex = prm_.exact_in_lowrank;
        if (prm_.point_aca && !ex) { B.f = point_aca_block(E, B.R, B.C, prm_); recompress(B.f, prm_.eps); continue; }
        auto blk = [&](std::size_t ti, std::size_t tj) { return ex ? E.block(ti, tj) : E.block_far(ti, tj); };
        // Elementpaare, die schon im Zwischenspeicher der anderen Richtung stehen, werden von dort kopiert statt neu berechnet
        std::vector<std::vector<cplx>> rowc(m / 3), colc(n / 3);
        RowFn row = [&](std::size_t i, cplx* out) {
            std::vector<cplx>& rc = rowc[i / 3];
            if (rc.empty()) {
                rc.assign(3 * C7 * n, cplx(0));
                for (std::size_t j = 0; j < n; j += 3) {
                    const std::vector<cplx>& cc = colc[j / 3];
                    if (!cc.empty()) {
                        for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) for (int c = 0; c < C7; ++c)
                            rc[p * C7 * n + c * n + j + q] = cc[(q * C7 + c) * m + i - i % 3 + p];
                        continue;
                    }
                    const CurvedBlock Bk = blk(B.R[i] / 3, B.C[j] / 3);
                    for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) for (int c = 0; c < C7; ++c)
                        rc[p * C7 * n + c * n + j + q] = Bk[p * 3 + q][c];
                }
            }
            std::copy(rc.begin() + (i % 3) * C7 * n, rc.begin() + (i % 3 + 1) * C7 * n, out);
        };
        ColFn col = [&](std::size_t J, cplx* out) {
            const std::size_t c = J / n, j = J % n;
            std::vector<cplx>& cc = colc[j / 3];
            if (cc.empty()) {
                cc.assign(3 * C7 * m, cplx(0));
                for (std::size_t i = 0; i < m; i += 3) {
                    const std::vector<cplx>& rc = rowc[i / 3];
                    if (!rc.empty()) {
                        for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) for (int c7 = 0; c7 < C7; ++c7)
                            cc[(q * C7 + c7) * m + i + p] = rc[p * C7 * n + c7 * n + j - j % 3 + q];
                        continue;
                    }
                    const CurvedBlock Bk = blk(B.R[i] / 3, B.C[j] / 3);
                    for (int p = 0; p < 3; ++p) for (int q = 0; q < 3; ++q) for (int c7 = 0; c7 < C7; ++c7)
                        cc[(q * C7 + c7) * m + i + p] = Bk[p * 3 + q][c7];
                }
            }
            std::copy(cc.begin() + ((j % 3) * C7 + c) * m, cc.begin() + ((j % 3) * C7 + c + 1) * m, out);
        };
        B.f = aca_select(prm_.aca_plus, row, col, m, C7 * n, prm_.eps);
        recompress(B.f, prm_.eps);
    }
    st_.n_dense = dense_.size(); st_.n_lowrank = lr_.size();
    std::size_t rsum = 0;
    for (auto& D : dense_) st_.entries_dense += C7 * D.K.size();
    for (auto& B : lr_) { st_.entries_lowrank += B.f.storage(); rsum += B.f.rank(); st_.max_rank = std::max(st_.max_rank, B.f.rank()); }
    st_.mean_rank = lr_.empty() ? 0 : double(rsum) / lr_.size();
    for (auto& B : lr_) B.r = B.f.rank();
    if (prm_.single_precision) {                                          // einfache Genauigkeit; double-Speicher freigeben
        for (auto& D : dense_) { D.Kf = to_float(D.K.empty() ? nullptr : D.K[0].data(), C7 * D.K.size()); std::vector<CurvedComp>().swap(D.K); }
        for (auto& B : lr_) { B.Uf = to_float(B.f.U.a.data(), B.f.U.a.size()); B.Vf = to_float(B.f.V.a.data(), B.f.V.a.size()); B.f = LowRank{}; }
        st_.entry_bytes = 8;
    }
    st_.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void CurvedHMatrix::partition(int t, int s, std::vector<std::pair<int, int>>& adm, std::vector<std::pair<int, int>>& inadm) const {
    const ClusterNode& a = tree_.nodes[t]; const ClusterNode& b = tree_.nodes[s];
    real dist = box_distance(a, b), h = std::max(a.hmax, b.hmax);
    bool ok = std::min(a.diam, b.diam) <= prm_.eta * dist && dist > 0 && dist > prm_.sep_factor * h &&
              std::abs(k_) * std::max(a.diam, b.diam) <= prm_.max_kdiam;
    if (ok) { adm.emplace_back(t, s); return; }
    if (a.leaf() || b.leaf()) { inadm.emplace_back(t, s); return; }
    for (int x : a.child) for (int y : b.child) partition(x, y, adm, inadm);
}

void CurvedHMatrix::apply(const std::vector<cplx>& Z, std::vector<cplx>& Y) const {
    const bool sp = prm_.single_precision;
    auto dense_block = [&](const Dense& D, std::vector<cplx>& Yo) {
        if (sp) dense_apply(D.R, D.C, D.Kf.data(), Z, Yo);
        else if (!D.K.empty()) dense_apply(D.R, D.C, D.K[0].data(), Z, Yo);
    };
    auto lr_block = [&](const LR& B, std::vector<cplx>& Yo, std::vector<cplx>& tmp) {
        if (sp) lr_apply(B.R, B.C, B.r, B.Uf.data(), B.Vf.data(), Z, Yo, tmp);
        else lr_apply(B.R, B.C, B.r, B.f.U.a.data(), B.f.V.a.data(), Z, Yo, tmp);
    };
    const long nd = static_cast<long>(dense_.size()), nb = nd + static_cast<long>(lr_.size());
    if (omp_threads() == 1) {
        std::vector<cplx> tmp;
        for (long b = 0; b < nb; ++b) { if (b < nd) dense_block(dense_[b], Y); else lr_block(lr_[b - nd], Y, tmp); }
        return;
    }
    CBEM_OMP(omp parallel)
    {
        std::vector<cplx> Yl(Y.size(), cplx(0)), tmp;
        CBEM_OMP(omp for schedule(dynamic) nowait)
        for (long b = 0; b < nb; ++b) { if (b < nd) dense_block(dense_[b], Yl); else lr_block(lr_[b - nd], Yl, tmp); }
        CBEM_OMP(omp critical)
        for (std::size_t i = 0; i < Y.size(); ++i) Y[i] += Yl[i];
    }
}

}  // namespace cbem
