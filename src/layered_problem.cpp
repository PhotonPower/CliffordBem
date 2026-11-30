#include "cbem/problems/layered_problem.hpp"
#include <stdexcept>
#include <string>
#include "cbem/sources/chiral_incidence.hpp"
#include "cbem/sources/fields.hpp"
#include "cbem/geometry/gmsh_io.hpp"
#include "cbem/sources/incident_field.hpp"

namespace cbem {

int add_body(LayeredGeometry& g, const TriangleMesh& surface, const Medium& inner, int parent) {
    const int r = g.add_region(inner);
    g.add_surface(surface, r, parent);
    return r;
}

std::vector<int> add_layered_body(LayeredGeometry& g, const std::vector<TriangleMesh>& surf, const std::vector<Medium>& media, int parent) {
    if (surf.empty() || surf.size() != media.size()) throw std::invalid_argument("add_layered_body: ein Medium je Flaeche");
    std::vector<int> regions;
    int out = parent;
    for (std::size_t l = 0; l < surf.size(); ++l) {
        const int r = g.add_region(media[l]);
        g.add_surface(surf[l], r, out);
        regions.push_back(r); out = r;
    }
    return regions;
}

std::vector<int> add_coated_body(LayeredGeometry& g, const TriangleMesh& surface, const Medium& core,
                                 const std::vector<Coating>& coatings, bool outward, int parent) {
    const std::size_t L = coatings.size();
    std::vector<real> t(L + 1, 0.0);                           // t_j = d_0 + ... + d_{j-1}
    for (std::size_t j = 0; j < L; ++j) {
        if (!(coatings[j].thickness > 0)) throw std::invalid_argument("add_coated_body: Schichtdicke muss positiv sein");
        t[j + 1] = t[j] + coatings[j].thickness;
    }
    std::vector<TriangleMesh> surf; std::vector<Medium> media;
    for (std::size_t l = 0; l <= L; ++l) {                     // von aussen nach innen
        const real off = t[L - l] - (outward ? 0.0 : t[L]);
        surf.push_back(off == 0.0 ? surface : offset_surface(surface, off));
        media.push_back(l < L ? coatings[L - 1 - l].medium : core);
    }
    return add_layered_body(g, surf, media, parent);
}

LayeredTransmissionOperator::LayeredTransmissionOperator(std::vector<Region> regions, std::vector<Mat8> J)
    : R_(std::move(regions)), J_(std::move(J)) {
    P_.resize(J_.size());
    for (std::size_t t = 0; t < J_.size(); ++t) {
        Mat8 A = J_[t]; for (int i = 0; i < 8; ++i) A[i * 8 + i] += 1.0;
        P_[t] = inverse8(A); for (auto& v : P_[t]) v *= 2.0;
    }
}

void LayeredTransmissionOperator::apply(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    const std::size_t N = J_.size();
    std::vector<cplx> Jx(8 * N);
    for (std::size_t t = 0; t < N; ++t) cbem::apply(J_[t], &x[8 * t], &Jx[8 * t]);
    y.assign(8 * N, cplx(0));
    std::vector<cplx> w, Ew;
    for (const Region& R : R_) {
        const std::size_t n = R.tri.size();
        w.resize(8 * n);
        for (std::size_t l = 0; l < n; ++l) {
            const cplx* u = R.is_inner[l] ? &Jx[8 * R.tri[l]] : &x[8 * R.tri[l]];
            const real sg = R.is_inner[l] ? 1.0 : -1.0;       // Normale aus dem Gebiet heraus
            for (int q = 0; q < 8; ++q) w[8 * l + q] = sg * u[q];
        }
        R.E->apply(w, Ew);
        for (std::size_t l = 0; l < n; ++l) {
            const std::size_t g = R.tri[l];
            const cplx* u = R.is_inner[l] ? &Jx[8 * g] : &x[8 * g];
            for (int q = 0; q < 8; ++q) y[8 * g + q] += 0.5 * (u[q] - Ew[8 * l + q]);
        }
    }
}

void LayeredTransmissionOperator::precondition(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    y.resize(x.size());
    for (std::size_t t = 0; t < J_.size(); ++t) cbem::apply(P_[t], &x[8 * t], &y[8 * t]);
}

LayeredScatteringProblem::LayeredScatteringProblem(const LayeredGeometry& g, real omega, HMatrixParams hp, EntryParams ep)
    : g_(g), omega_(omega), all_(make_multibody(g.surfaces)) {
    const std::size_t S = g_.surfaces.size(), NR = g_.region_medium.size();
    if (S == 0) throw std::invalid_argument("LayeredScatteringProblem: keine Flaechen");
    for (std::size_t r = 0; r < NR; ++r) {                        // Flaechen, die an dasselbe Gebiet grenzen, duerfen sich nicht beruehren
        std::vector<const TriangleMesh*> ps;
        for (std::size_t s = 0; s < S; ++s) if (g_.outside[s] == static_cast<int>(r)) ps.push_back(&g_.surfaces[s]);
        if (ps.size() > 1) require_separated_all(ps, {}, "LayeredScatteringProblem, Gebiet " + std::to_string(r));
    }
    for (std::size_t s = 0; s < S; ++s) {
        const int a = g_.inside[s], b = g_.outside[s];
        if (a <= 0 || a >= static_cast<int>(NR) || b < 0 || b >= static_cast<int>(NR) || a == b)
            throw std::invalid_argument("LayeredScatteringProblem: ungueltige Gebiete an Flaeche " + std::to_string(s));
    }
    const TriangleMesh& m = all_.all;
    std::vector<Mat8> J(m.size());
    for (std::size_t s = 0; s < S; ++s)
        for (std::size_t t = all_.body_begin[s]; t < all_.body_begin[s + 1]; ++t)
            J[t] = transmission_map(m.normal[t], g_.region_medium[g_.inside[s]], g_.region_medium[g_.outside[s]]);

    auto add = [&](const TriangleMesh& mesh, cplx k) -> CauchyOperator* {
        ents_.push_back(std::make_unique<KernelEntries>(mesh, k, ep));
        hms_.push_back(std::make_unique<KernelHMatrix>(*ents_.back(), hp));
        cops_.push_back(std::make_unique<CauchyOperator>(mesh, *hms_.back()));
        return cops_.back().get();
    };
    std::vector<LayeredTransmissionOperator::Region> regions;
    region_pos_.assign(NR, -1);
    for (std::size_t r = 0; r < NR; ++r) {
        std::vector<TriangleMesh> parts; LayeredTransmissionOperator::Region R;
        for (std::size_t s = 0; s < S; ++s) {
            const bool in = g_.inside[s] == static_cast<int>(r), out = g_.outside[s] == static_cast<int>(r);
            if (!in && !out) continue;
            parts.push_back(g_.surfaces[s]);
            for (std::size_t t = all_.body_begin[s]; t < all_.body_begin[s + 1]; ++t) { R.tri.push_back(t); R.is_inner.push_back(in ? 1 : 0); }
        }
        if (parts.empty()) {
            if (r == 0) throw std::invalid_argument("LayeredScatteringProblem: keine Flaeche am Aussenraum");
            continue;                                              // unbenutztes Gebiet
        }
        region_mesh_.push_back(std::make_unique<TriangleMesh>(make_multibody(parts).all));
        const TriangleMesh& rm = *region_mesh_.back();
        const Medium& md = g_.region_medium[r];
        if (std::abs(md.chi) > 0) {
            CauchyOperator* p = add(rm, md.k(omega, +1));
            CauchyOperator* q = add(rm, md.k(omega, -1));
            chops_.push_back(std::make_unique<ChiralCauchyOperator>(*p, *q));
            R.E = chops_.back().get();
        } else R.E = add(rm, md.k(omega));
        if (r == 0) ext_tri_ = R.tri;
        region_pos_[r] = static_cast<int>(region_mesh_.size()) - 1;
        region_tri_.push_back(R.tri); region_inner_.push_back(R.is_inner);
        regions.push_back(std::move(R));
    }
    T_ = std::make_unique<LayeredTransmissionOperator>(std::move(regions), std::move(J));
}

LayeredResult LayeredScatteringProblem::solve_plane_wave(const Vec3& d, const CVec3& p, const SolveOptions& o) const {
    const Medium& ext = g_.region_medium[0];
    const PlaneWaveIncidence inc = plane_wave_incidence(ext, omega_, d, p);   // chiral: Helizitaetswelle mit k_sigma
    const TriangleMesh& me = *region_mesh_[0];                  // Rand des Aussenraums
    const std::vector<cplx> be = project_plane_wave(me, inc.k, ext.eps, d, p);
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_tri_.size(); ++l) for (int q = 0; q < 8; ++q) b[8 * ext_tri_[l] + q] = be[8 * l + q];
    LinOp A = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->apply(x, y); };
    LinOp M = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->precondition(x, y); };
    LayeredResult r; GmresResult gr = gmres(A, b, r.h, &M, o.tol, o.restart, o.max_iter);
    r.iterations = gr.iterations; r.residual = gr.rel_residual;
    std::vector<cplx> hs(be.size());
    for (std::size_t l = 0; l < ext_tri_.size(); ++l) for (int q = 0; q < 8; ++q) hs[8 * l + q] = r.h[8 * ext_tri_[l] + q] - be[8 * l + q];
    r.sigma_ext = extinction_in_medium(me, hs, ext, inc, d, p);
    r.forward = forward_amplitude_in_medium(me, hs, ext, inc, d, p);
    return r;
}

double LayeredScatteringProblem::hmatrix_bytes() const { double b = 0; for (auto& h : hms_) b += h->stats().bytes(); return b; }
std::size_t LayeredScatteringProblem::near_pairs() const { std::size_t n = 0; for (auto& e : ents_) n += e->near_pairs(); return n; }
double LayeredScatteringProblem::near_seconds() const { double t = 0; for (auto& e : ents_) t += e->near_seconds(); return t; }

std::vector<cplx> LayeredScatteringProblem::exterior_trace(const std::vector<cplx>& h) const {
    if (h.size() != T_->size()) throw std::invalid_argument("LayeredScatteringProblem::exterior_trace: Spur aller Flaechen erwartet");
    std::vector<cplx> he(8 * ext_tri_.size());
    for (std::size_t l = 0; l < ext_tri_.size(); ++l) for (int q = 0; q < 8; ++q) he[8 * l + q] = h[8 * ext_tri_[l] + q];
    return he;
}

LayeredResult LayeredScatteringProblem::solve_full(const std::vector<cplx>& b, const SolveOptions& o) const {
    if (b.size() != T_->size()) throw std::invalid_argument("LayeredScatteringProblem::solve_full: rechte Seite aller Flaechen erwartet");
    LinOp A = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->apply(x, y); };
    LinOp M = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->precondition(x, y); };
    LayeredResult r; const GmresResult gr = gmres(A, b, r.h, &M, o.tol, o.restart, o.max_iter);
    r.iterations = gr.iterations; r.residual = gr.rel_residual;
    return r;
}

LayeredResult LayeredScatteringProblem::solve_rhs(const std::vector<cplx>& be, const SolveOptions& o) const {
    if (be.size() != 8 * ext_tri_.size())
        throw std::invalid_argument("LayeredScatteringProblem::solve_rhs: rechte Seite der Laenge 8 N auf exterior_mesh() erwartet");
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_tri_.size(); ++l) for (int q = 0; q < 8; ++q) b[8 * ext_tri_[l] + q] = be[8 * l + q];
    return solve_full(b, o);
}

std::vector<int> LayeredScatteringProblem::locate(const std::vector<Vec3>& pts) const {
    const std::size_t S = g_.surfaces.size();
    std::vector<real> vol(S);
    for (std::size_t s = 0; s < S; ++s) vol[s] = std::abs(signed_volume(g_.surfaces[s]));
    std::vector<int> reg(pts.size(), 0);
    CBEM_OMP(omp parallel for schedule(dynamic, 16))
    for (long i = 0; i < static_cast<long>(pts.size()); ++i) {
        real best = 1e300;
        for (std::size_t s = 0; s < S; ++s)
            if (vol[s] < best && winding_number(g_.surfaces[s], pts[i]) > 0.5) { best = vol[s]; reg[i] = g_.inside[s]; }
    }
    return reg;
}

std::vector<Multivector> LayeredScatteringProblem::region_representation(int r, const std::vector<cplx>& h, const std::vector<Vec3>& pts,
                                                                         const NearFieldOptions& opt) const {
    if (r <= 0 || r >= static_cast<int>(region_pos_.size()) || region_pos_[r] < 0)
        throw std::invalid_argument("LayeredScatteringProblem::region_representation: kein inneres Gebiet " + std::to_string(r));
    return region_rep(r, h, nullptr, pts, opt);
}

std::vector<Multivector> LayeredScatteringProblem::region_rep(int r, const std::vector<cplx>& h, const std::vector<cplx>* sub,
                                                              const std::vector<Vec3>& pts, const NearFieldOptions& opt) const {
    if (h.size() != T_->size() || (sub && sub->size() != h.size()))
        throw std::invalid_argument("LayeredScatteringProblem: Spur aller Flaechen erwartet");
    const std::size_t ix = static_cast<std::size_t>(region_pos_[r]);
    const TriangleMesh& rm = *region_mesh_[ix];
    const auto& tri = region_tri_[ix]; const auto& inner = region_inner_[ix];
    const std::vector<Mat8>& J = T_->J();
    std::vector<cplx> w(8 * tri.size());
    for (std::size_t l = 0; l < tri.size(); ++l) {
        const std::size_t t = tri[l];
        cplx u[8];
        if (inner[l]) cbem::apply(J[t], &h[8 * t], u); else for (int q = 0; q < 8; ++q) u[q] = h[8 * t + q];
        const real sg = inner[l] ? -1.0 : 1.0;                         // Normale ins Gebiet
        for (int q = 0; q < 8; ++q) w[8 * l + q] = sg * (sub ? u[q] - (*sub)[8 * t + q] : u[q]);
    }
    const bool useH = pts.size() >= opt.hmatrix_min_points;
    auto field = [&](const std::vector<cplx>& hh, cplx kk) {
        if (!useH) return scattered_field(rm, hh, kk, pts);
        HMatrixParams hp; hp.eps = opt.eps; return NearFieldOperator(rm, kk, pts, hp).apply(hh);
    };
    const Medium& md = g_.region_medium[r];
    if (std::abs(md.chi) == 0) return field(w, md.k(omega_));
    std::vector<Multivector> F(pts.size());
    for (int s : {+1, -1}) {
        const auto part = field(helicity_part(w, s), md.k(omega_, s));
        const Multivector P = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * s));
        for (std::size_t i = 0; i < pts.size(); ++i) F[i] = F[i] + P * part[i];
    }
    return F;
}

std::vector<NearFieldPoint> LayeredScatteringProblem::near_field_source(const std::vector<cplx>& h, const std::vector<cplx>& b, const IncidentField& inc,
                                                                        int src, const std::vector<Vec3>& pts, const NearFieldOptions& opt,
                                                                        std::vector<int>* region) const {
    if (h.size() != T_->size() || b.size() != T_->size())
        throw std::invalid_argument("LayeredScatteringProblem::near_field: Spur und rechte Seite aller Flaechen erwartet");
    if (src < 0 || src >= static_cast<int>(region_pos_.size()) || region_pos_[src] < 0)
        throw std::invalid_argument("LayeredScatteringProblem::near_field: ungueltiges Quellgebiet");
    const std::vector<int> reg = locate(pts);
    std::vector<NearFieldPoint> out(pts.size());
    for (const TriangleMesh& s : g_.surfaces) {                          // zu nah an irgendeiner Flaeche
        real hm = 0; for (real hh : s.hmax) hm += hh; hm /= std::max<std::size_t>(1, s.hmax.size());
        const std::vector<real> dist = distance_to_surface(s, pts, 0.02 * hm);
        for (std::size_t i = 0; i < pts.size(); ++i) if (dist[i] < 0.02 * hm) out[i].too_close = true;
    }
    const int VEC[3] = {1, 2, 4}, BIV[3] = {6, 5, 3}; const real BS[3] = {1, -1, 1};
    for (int r = 0; r < static_cast<int>(g_.region_medium.size()); ++r) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < pts.size(); ++i) if (reg[i] == r) idx.push_back(i);
        if (idx.empty()) continue;
        std::vector<Vec3> x(idx.size()); for (std::size_t j = 0; j < idx.size(); ++j) x[j] = pts[idx[j]];
        const auto F = region_rep(r, h, r == src ? &b : nullptr, x, opt);
        const Medium& md = g_.region_medium[r];
        const cplx se = std::sqrt(md.eps), sm = std::sqrt(md.mu);
        for (std::size_t j = 0; j < idx.size(); ++j) {
            NearFieldPoint& o = out[idx[j]];
            for (int a = 0; a < 3; ++a) { o.E[a] = F[j].c[VEC[a]] / se; o.H[a] = F[j].c[BIV[a]] * BS[a] / sm; }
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

std::vector<NearFieldPoint> LayeredScatteringProblem::near_field(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                                                 const std::vector<Vec3>& pts, const NearFieldOptions& opt, std::vector<int>* region) const {
    if (be.size() != 8 * ext_tri_.size()) throw std::invalid_argument("LayeredScatteringProblem::near_field: Spur der Anregung auf exterior_mesh() erwartet");
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_tri_.size(); ++l) for (int q = 0; q < 8; ++q) b[8 * ext_tri_[l] + q] = be[8 * l + q];
    return near_field_source(h, b, inc, 0, pts, opt, region);
}

std::vector<NearFieldPoint> LayeredScatteringProblem::near_field(const std::vector<cplx>& h, const Vec3& d0, const CVec3& p, const std::vector<Vec3>& pts,
                                                                 const NearFieldOptions& opt, std::vector<int>* region) const {
    const Vec3 d = d0 / norm(d0);
    const Medium& ext = exterior_medium();
    const std::vector<cplx> be = project_plane_wave(exterior_mesh(), plane_wave_incidence(ext, omega_, d, p).k, ext.eps, d, p);
    return near_field(h, be, PlaneWaveField(ext, omega_, d, p), pts, opt, region);
}

}  // namespace cbem
