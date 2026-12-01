#include "cbem/problems/curved_layered_problem.hpp"

#include <map>
#include <stdexcept>
#include <string>

#include "cbem/geometry/sauter_schwab.hpp"
#include "cbem/problems/curved_problem.hpp"
#include "cbem/solvers/gmres.hpp"
#include "cbem/sources/chiral_incidence.hpp"

namespace cbem {

int add_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& inner, int parent) {
    const int r = g.add_region(inner);
    g.add_surface(surface, r, parent);
    return r;
}

std::vector<int> add_layered_body(CurvedLayeredGeometry& g, const std::vector<QuadraticMesh>& surf, const std::vector<Medium>& media, int parent) {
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

std::vector<int> add_coated_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& core,
                                 const std::vector<Coating>& coatings, bool outward, int parent) {
    const std::size_t L = coatings.size();
    std::vector<real> t(L + 1, 0.0);                           // t_j = d_0 + ... + d_{j-1}
    for (std::size_t j = 0; j < L; ++j) {
        if (!(coatings[j].thickness > 0)) throw std::invalid_argument("add_coated_body: Schichtdicke muss positiv sein");
        t[j + 1] = t[j] + coatings[j].thickness;
    }
    std::vector<QuadraticMesh> surf; std::vector<Medium> media;
    for (std::size_t l = 0; l <= L; ++l) {                     // von aussen nach innen
        const real off = t[L - l] - (outward ? 0.0 : t[L]);
        surf.push_back(off == 0.0 ? surface : offset_surface(surface, off));
        media.push_back(l < L ? coatings[L - 1 - l].medium : core);
    }
    return add_layered_body(g, surf, media, parent);
}

CurvedLayeredTransmissionOperator::CurvedLayeredTransmissionOperator(std::vector<Region> regions, std::vector<std::vector<cplx>> JG,
                                                                     std::vector<std::vector<cplx>> P, std::vector<CurvedCoupling> coupling)
    : R_(std::move(regions)), JG_(std::move(JG)), P_(std::move(P)), C_(std::move(coupling)) {}

void CurvedLayeredTransmissionOperator::apply_J(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    curved_block_apply(JG_, x, y);
    for (const CurvedCoupling& c : C_)                                   // Kopplung benachbarter Elemente (duenne Schichten)
        for (int r = 0; r < 24; ++r) {
            cplx s = 0; for (int q = 0; q < 24; ++q) s += c.B[r * 24 + q] * x[24 * c.col + q];
            y[24 * c.row + r] += s;
        }
}

void CurvedLayeredTransmissionOperator::precondition(const std::vector<cplx>& x, std::vector<cplx>& y) const { curved_block_apply(P_, x, y); }

void CurvedLayeredTransmissionOperator::apply(const std::vector<cplx>& x, std::vector<cplx>& y) const {
    std::vector<cplx> Jx;
    apply_J(x, Jx);
    y.assign(x.size(), cplx(0));
    std::vector<cplx> w, Ew;
    for (const Region& R : R_) {
        const std::size_t n = R.el.size();
        w.resize(24 * n);
        for (std::size_t l = 0; l < n; ++l) {
            const cplx* u = R.is_inner[l] ? &Jx[24 * R.el[l]] : &x[24 * R.el[l]];
            const real sg = R.is_inner[l] ? 1.0 : -1.0;       // Normale aus dem Gebiet heraus
            for (int q = 0; q < 24; ++q) w[24 * l + q] = sg * u[q];
        }
        R.E->apply(w, Ew);
        for (std::size_t l = 0; l < n; ++l) {
            const std::size_t g = R.el[l];
            const cplx* u = R.is_inner[l] ? &Jx[24 * g] : &x[24 * g];
            for (int q = 0; q < 24; ++q) y[24 * g + q] += 0.5 * (u[q] - Ew[24 * l + q]);
        }
    }
}

CurvedLayeredScatteringProblem::CurvedLayeredScatteringProblem(const CurvedLayeredGeometry& g, real omega, HMatrixParams hp, EntryParams ep,
                                                               CurvedNearParams np, std::shared_ptr<CurvedNearCache> near_cache)
    : g_(g), omega_(omega) {
    const std::size_t S = g_.surfaces.size(), NR = g_.region_medium.size();
    if (S == 0) throw std::invalid_argument("CurvedLayeredScatteringProblem: keine Flaechen");
    for (std::size_t r = 0; r < NR; ++r) {                        // Flaechen, die an dasselbe Gebiet grenzen, duerfen sich nicht beruehren
        std::vector<const TriangleMesh*> ps;
        for (std::size_t s = 0; s < S; ++s) if (g_.outside[s] == static_cast<int>(r)) ps.push_back(&g_.surfaces[s].flat);
        if (ps.size() > 1) require_separated_all(ps, {}, "CurvedLayeredScatteringProblem, Gebiet " + std::to_string(r));
    }
    for (std::size_t s = 0; s < S; ++s) {
        const int a = g_.inside[s], b = g_.outside[s];
        if (a <= 0 || a >= static_cast<int>(NR) || b < 0 || b >= static_cast<int>(NR) || a == b)
            throw std::invalid_argument("CurvedLayeredScatteringProblem: ungueltige Gebiete an Flaeche " + std::to_string(s));
    }
    all_ = merge_quadratic(g_.surfaces, &begin_);
    std::vector<Medium> in(all_.size()), out(all_.size());
    for (std::size_t s = 0; s < S; ++s)
        for (std::size_t t = begin_[s]; t < begin_[s + 1]; ++t) { in[t] = g_.region_medium[g_.inside[s]]; out[t] = g_.region_medium[g_.outside[s]]; }
    std::vector<std::vector<cplx>> JG, P;
    const auto Sall = curved_psi_matrices(all_);
    curved_transmission_blocks(all_, Sall, in, out, JG, P);
    std::vector<CurvedCoupling> coup;
    for (std::size_t s = 0; s < g_.thin.size() && s < S; ++s) {        // duenne Schichten (v0.73): J_eff = J_G + L_G, P ohne Schicht
        if (g_.thin[s].empty()) continue;
        std::vector<std::size_t> el; for (std::size_t t = begin_[s]; t < begin_[s + 1]; ++t) el.push_back(t);
        curved_thin_layer_blocks(all_, Sall, el, g_.region_medium[g_.inside[s]], g_.region_medium[g_.outside[s]], g_.thin[s],
                                 s < g_.thin_inner_fraction.size() ? g_.thin_inner_fraction[s] : 0.0, omega_, JG, &coup);
    }

    const auto cache = near_cache ? near_cache : std::make_shared<CurvedNearCache>();
    auto add = [&](const QuadraticMesh& mesh, cplx k) -> CurvedCauchyOperator* {
        if (np.static_split && ep.cache_near) ents_.push_back(std::make_unique<CurvedKernelEntries>(mesh, k, cache->get(mesh, ep, np), ep, np));
        else ents_.push_back(std::make_unique<CurvedKernelEntries>(mesh, k, ep, np));
        hms_.push_back(std::make_unique<CurvedHMatrix>(*ents_.back(), hp));
        cops_.push_back(std::make_unique<CurvedCauchyOperator>(mesh, *hms_.back()));
        return cops_.back().get();
    };
    std::vector<CurvedLayeredTransmissionOperator::Region> regions;
    region_pos_.assign(NR, -1);
    for (std::size_t r = 0; r < NR; ++r) {
        std::vector<QuadraticMesh> parts; CurvedLayeredTransmissionOperator::Region R;
        for (std::size_t s = 0; s < S; ++s) {
            const bool is_in = g_.inside[s] == static_cast<int>(r), is_out = g_.outside[s] == static_cast<int>(r);
            if (!is_in && !is_out) continue;
            parts.push_back(g_.surfaces[s]);
            for (std::size_t t = begin_[s]; t < begin_[s + 1]; ++t) { R.el.push_back(t); R.is_inner.push_back(is_in ? 1 : 0); }
        }
        if (parts.empty()) {
            if (r == 0) throw std::invalid_argument("CurvedLayeredScatteringProblem: keine Flaeche am Aussenraum");
            continue;                                              // unbenutztes Gebiet
        }
        region_mesh_.push_back(std::make_unique<QuadraticMesh>(merge_quadratic(parts)));
        const QuadraticMesh& rm = *region_mesh_.back();
        const Medium& md = g_.region_medium[r];
        if (std::abs(md.chi) > 0) {
            CurvedCauchyOperator* p = add(rm, md.k(omega, +1));
            CurvedCauchyOperator* q = add(rm, md.k(omega, -1));
            chops_.push_back(std::make_unique<ChiralCauchyOperator>(*p, *q));
            R.E = chops_.back().get();
        } else R.E = add(rm, md.k(omega));
        if (r == 0) ext_el_ = R.el;
        region_pos_[r] = static_cast<int>(region_mesh_.size()) - 1;
        region_el_.push_back(R.el); region_inner_.push_back(R.is_inner);
        regions.push_back(std::move(R));
    }
    T_ = std::make_unique<CurvedLayeredTransmissionOperator>(std::move(regions), std::move(JG), std::move(P), std::move(coup));
}

LayeredResult CurvedLayeredScatteringProblem::solve_plane_wave(const Vec3& d0, const CVec3& p, const SolveOptions& o) const {
    const Vec3 d = d0 / norm(d0);
    const Medium& ext = g_.region_medium[0];
    const PlaneWaveIncidence inc = plane_wave_incidence(ext, omega_, d, p);   // chiral: Helizitaetswelle mit k_sigma
    const QuadraticMesh& me = *region_mesh_[0];                   // Rand des Aussenraums
    const std::vector<cplx> be = project_plane_wave_curved(me, inc.k, ext.eps, d, p);
    LayeredResult r = solve_rhs(be, o);
    std::vector<cplx> hs(be.size());
    for (std::size_t l = 0; l < ext_el_.size(); ++l) for (int q = 0; q < 24; ++q) hs[24 * l + q] = r.h[24 * ext_el_[l] + q] - be[24 * l + q];
    const std::vector<cplx> hc = helicity_part(hs, inc.proj);
    r.sigma_ext = extinction_cross_section_curved(me, hc, inc.k, ext.eps, d, p);
    r.forward = forward_amplitude_curved(me, hc, inc.k, ext.eps, d, p);
    return r;
}

LayeredResult CurvedLayeredScatteringProblem::solve_rhs(const std::vector<cplx>& be, const SolveOptions& o) const {
    if (be.size() != 24 * ext_el_.size())
        throw std::invalid_argument("CurvedLayeredScatteringProblem::solve_rhs: rechte Seite der Laenge 24 N auf exterior_mesh() erwartet");
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_el_.size(); ++l) for (int q = 0; q < 24; ++q) b[24 * ext_el_[l] + q] = be[24 * l + q];
    return solve_full(b, o);
}

std::vector<cplx> CurvedLayeredScatteringProblem::exterior_trace(const std::vector<cplx>& h) const {
    if (h.size() != T_->size()) throw std::invalid_argument("CurvedLayeredScatteringProblem::exterior_trace: Spur aller Flaechen erwartet");
    std::vector<cplx> he(24 * ext_el_.size());
    for (std::size_t l = 0; l < ext_el_.size(); ++l) for (int q = 0; q < 24; ++q) he[24 * l + q] = h[24 * ext_el_[l] + q];
    return he;
}

std::vector<int> CurvedLayeredScatteringProblem::locate(const std::vector<Vec3>& pts) const {
    const std::size_t S = g_.surfaces.size();
    std::vector<real> vol(S);
    for (std::size_t s = 0; s < S; ++s) vol[s] = std::abs(signed_volume(g_.surfaces[s]));
    std::vector<int> reg(pts.size(), 0);
    CBEM_OMP(omp parallel for schedule(dynamic, 16))
    for (long i = 0; i < static_cast<long>(pts.size()); ++i) {
        real best = 1e300;
        for (std::size_t s = 0; s < S; ++s)
            if (vol[s] < best && winding_number(g_.surfaces[s].flat, pts[i]) > 0.5) { best = vol[s]; reg[i] = g_.inside[s]; }
    }
    return reg;
}

std::vector<Multivector> CurvedLayeredScatteringProblem::region_representation(int r, const std::vector<cplx>& h, const std::vector<Vec3>& pts,
                                                                               const NearFieldOptions& opt) const {
    if (r <= 0 || r >= static_cast<int>(region_pos_.size()) || region_pos_[r] < 0)
        throw std::invalid_argument("CurvedLayeredScatteringProblem::region_representation: kein inneres Gebiet " + std::to_string(r));
    return region_rep(r, h, nullptr, pts, opt);
}

std::vector<Multivector> CurvedLayeredScatteringProblem::region_rep(int r, const std::vector<cplx>& h, const std::vector<cplx>* sub,
                                                                    const std::vector<Vec3>& pts, const NearFieldOptions& opt) const {
    if (h.size() != T_->size() || (sub && sub->size() != h.size()))
        throw std::invalid_argument("CurvedLayeredScatteringProblem: Spur aller Flaechen erwartet");
    const std::size_t ix = static_cast<std::size_t>(region_pos_[r]);
    const QuadraticMesh& rm = *region_mesh_[ix];
    const auto& el = region_el_[ix]; const auto& inner = region_inner_[ix];
    std::vector<cplx> Jh; T_->apply_J(h, Jh);
    // Normale ins Gebiet: -n an Flaechen, die das Gebiet umschliessen (Spur J_G h), +n an Flaechen im Gebiet (Spur h)
    std::vector<cplx> w(24 * el.size());
    for (std::size_t l = 0; l < el.size(); ++l) {
        const cplx* u = inner[l] ? &Jh[24 * el[l]] : &h[24 * el[l]];
        const real sg = inner[l] ? -1.0 : 1.0;
        for (int q = 0; q < 24; ++q) w[24 * l + q] = sg * (sub ? u[q] - (*sub)[24 * el[l] + q] : u[q]);
    }
    const bool useH = pts.size() >= opt.hmatrix_min_points;
    auto field = [&](const std::vector<cplx>& hh, cplx kk) {
        return useH ? scattered_field_curved_hmatrix(rm, hh, kk, pts, opt.eps) : scattered_field_curved(rm, hh, kk, pts);
    };
    const Medium& md = g_.region_medium[r];
    if (std::abs(md.chi) == 0) return field(w, md.k(omega_));
    std::vector<Multivector> F(pts.size());                             // chiral: je Helizitaet mit k_pm (wie im Aussenraum)
    for (int s : {+1, -1}) {
        const auto part = field(helicity_part(w, s), md.k(omega_, s));
        const Multivector P = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * s));   // P_s = (1 + s iI)/2
        for (std::size_t i = 0; i < pts.size(); ++i) F[i] = F[i] + P * part[i];
    }
    return F;
}

namespace {
const int kVec[3] = {1, 2, 4}, kBiv[3] = {6, 5, 3}; const real kBs[3] = {1, -1, 1};   // wie exterior_near_field_curved
CVec3 ccross(const CVec3& a, const CVec3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
CVec3 cvec(const Vec3& v) { return {v.x, v.y, v.z}; }
void gauss_legendre(int n, std::vector<real>& x, std::vector<real>& w) {   // auf [-1, 1]
    gauss_legendre01(n, x, w);
    for (std::size_t i = 0; i < x.size(); ++i) { x[i] = 2 * x[i] - 1; w[i] *= 2; }
}
void field_from_multivector(const Multivector& F, const Medium& md, CVec3& E, CVec3& H) {
    const cplx se = std::sqrt(md.eps), sm = std::sqrt(md.mu);
    for (int a = 0; a < 3; ++a) { E[a] = F.c[kVec[a]] / se; H[a] = F.c[kBiv[a]] * kBs[a] / sm; }
}
}  // namespace

std::vector<NearFieldPoint> CurvedLayeredScatteringProblem::near_field_source(const std::vector<cplx>& h, const std::vector<cplx>& b,
                                                                              const IncidentField& inc, int src, const std::vector<Vec3>& pts,
                                                                              const NearFieldOptions& opt, std::vector<int>* region) const {
    if (h.size() != T_->size() || b.size() != T_->size())
        throw std::invalid_argument("CurvedLayeredScatteringProblem::near_field: Spur und rechte Seite aller Flaechen erwartet");
    if (src < 0 || src >= static_cast<int>(region_pos_.size()) || region_pos_[src] < 0)
        throw std::invalid_argument("CurvedLayeredScatteringProblem::near_field: ungueltiges Quellgebiet");
    const std::vector<int> reg = locate(pts);
    std::vector<NearFieldPoint> out(pts.size());
    // zu nah an irgendeiner Flaeche (wie exterior_near_field_curved je Flaeche)
    for (const QuadraticMesh& s : g_.surfaces) {
        real hm = 0; for (real hh : s.flat.hmax) hm += hh; hm /= std::max<std::size_t>(1, s.flat.hmax.size());
        real bmax = 0; for (real bb : s.bulge) bmax = std::max(bmax, bb);
        const real close = std::max(0.02 * hm, 4.0 / 3.0 * bmax);
        const std::vector<real> dist = distance_to_surface(s.flat, pts, close);
        for (std::size_t i = 0; i < pts.size(); ++i) if (dist[i] < close) out[i].too_close = true;
    }
    for (int r = 0; r < static_cast<int>(g_.region_medium.size()); ++r) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < pts.size(); ++i) if (reg[i] == r) idx.push_back(i);
        if (idx.empty()) continue;
        std::vector<Vec3> x(idx.size()); for (std::size_t j = 0; j < idx.size(); ++j) x[j] = pts[idx[j]];
        if (r == 0) {                                                    // Aussenraum: wie exterior_near_field_curved
            const std::vector<cplx> he = exterior_trace(h);
            const auto f = src == 0 ? exterior_near_field_curved(exterior_mesh(), he, exterior_trace(b), exterior_medium(), omega_, inc, x, opt)
                                    : exterior_near_field_curved(exterior_mesh(), he, std::vector<cplx>(he.size()), exterior_medium(), omega_,
                                                                 ZeroField(), x, opt);
            for (std::size_t j = 0; j < idx.size(); ++j) { out[idx[j]].E = f[j].E; out[idx[j]].H = f[j].H; }
            continue;
        }
        const auto F = region_rep(r, h, r == src ? &b : nullptr, x, opt);
        for (std::size_t j = 0; j < idx.size(); ++j) {
            NearFieldPoint& o = out[idx[j]];
            field_from_multivector(F[j], g_.region_medium[r], o.E, o.H);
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

std::vector<NearFieldPoint> CurvedLayeredScatteringProblem::near_field(const std::vector<cplx>& h, const std::vector<cplx>& be, const IncidentField& inc,
                                                                       const std::vector<Vec3>& pts, const NearFieldOptions& opt,
                                                                       std::vector<int>* region) const {
    if (be.size() != 24 * ext_el_.size())
        throw std::invalid_argument("CurvedLayeredScatteringProblem::near_field: Spur der Anregung auf exterior_mesh() erwartet");
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_el_.size(); ++l) for (int q = 0; q < 24; ++q) b[24 * ext_el_[l] + q] = be[24 * l + q];
    return near_field_source(h, b, inc, 0, pts, opt, region);
}

std::vector<NearFieldPoint> CurvedLayeredScatteringProblem::near_field(const std::vector<cplx>& h, const Vec3& d0, const CVec3& p,
                                                                       const std::vector<Vec3>& pts, const NearFieldOptions& opt,
                                                                       std::vector<int>* region) const {
    const Vec3 d = d0 / norm(d0);
    const Medium& ext = exterior_medium();
    const std::vector<cplx> be = project_plane_wave_curved(exterior_mesh(), plane_wave_incidence(ext, omega_, d, p).k, ext.eps, d, p);
    return near_field(h, be, PlaneWaveField(ext, omega_, d, p), pts, opt, region);
}

std::vector<cplx> CurvedLayeredScatteringProblem::dipole_rhs(const Vec3& r0, const CVec3& p, const CVec3& md, int* region) const {
    const int r = locate({r0})[0];
    const Medium& m = g_.region_medium[r];                              // chirales Gebiet seit v0.69 (chiral_dipole_field)
    const std::size_t ix = static_cast<std::size_t>(region_pos_[r]);
    const auto bl = project_point_source_curved(*region_mesh_[ix], DipoleField(m, omega_, r0, p, md), m, r0);
    std::vector<cplx> b(T_->size(), cplx(0));
    const auto& el = region_el_[ix];
    for (std::size_t l = 0; l < el.size(); ++l) for (int q = 0; q < 24; ++q) b[24 * el[l] + q] = bl[24 * l + q];
    if (region) *region = r;
    return b;
}

LayeredResult CurvedLayeredScatteringProblem::solve_dipole(const Vec3& r0, const CVec3& p, const CVec3& md, const SolveOptions& o) const {
    return solve_full(dipole_rhs(r0, p, md), o);
}

std::vector<NearFieldPoint> CurvedLayeredScatteringProblem::dipole_near_field(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p,
                                                                              const CVec3& md, const std::vector<Vec3>& pts,
                                                                              const NearFieldOptions& opt, std::vector<int>* region) const {
    int src = 0; const std::vector<cplx> b = dipole_rhs(r0, p, md, &src);
    return near_field_source(h, b, DipoleField(g_.region_medium[src], omega_, r0, p, md), src, pts, opt, region);
}

DipoleRates curved_dipole_rates(const Multivector& Fs, const Medium& m, bool src_outside, const QuadraticMesh& me, const std::vector<cplx>& he,
                                const Medium& ext, real omega, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta) {
    DipoleRates R;
    CVec3 Es, Hs; field_from_multivector(Fs, m, Es, Hs);
    const cplx pe = std::conj(p[0]) * Es[0] + std::conj(p[1]) * Es[1] + std::conj(p[2]) * Es[2];
    const cplx mh = std::conj(md[0]) * Hs[0] + std::conj(md[1]) * Hs[1] + std::conj(md[2]) * Hs[2];
    real Pf_p = 0, Pf_m = 0;                                            // freier Dipol im Quellmedium (auch chiral, v0.69)
    const real den = free_dipole_im(m, omega, p, md, &Pf_p, &Pf_m);
    R.total = 1 + (std::imag(pe) + std::imag(mh)) / den;
    if (std::abs(ext.chi) > 0) {
        // chiraler Aussenraum (v0.70): je Helizitaet s (wie circular_polarization) der Kanal mit dem Projektor P_sigma, sigma = -s,
        // und k_s = omega (n + s chi) = Medium::k(omega, sigma). Streufeld P_sigma far_field(P_sigma h_s, k_s); im Quellgebiet
        // Aussenraum dazu der freie Dipol im selben Kanal, E_inf = k_s [s (x x a_s) x x + i x x a_s] e^{-i k_s x.r0}/(8 pi) mit
        // a_s = s eta omega p + i omega m (chiral_dipole_field). Entgegengesetzte Helizitaeten sind orthogonal: P = P_+ + P_-,
        // je Kanal sqrt(eps/mu)/2 int |E_inf|^2 dOmega.
        const cplx sea = std::sqrt(ext.eps), eta = std::sqrt(ext.mu) / std::sqrt(ext.eps);
        const real Zw = std::real(std::sqrt(ext.eps / ext.mu));
        std::vector<real> ct, wt; gauss_legendre(ntheta, ct, wt);
        const int nphi = 2 * ntheta;
        real Ps[2] = {0, 0};
        for (int is = 0; is < 2; ++is) {
            const int s = is == 0 ? +1 : -1, sigma = -s;
            const cplx ks = ext.k(omega, sigma);
            const std::vector<cplx> hs = helicity_part(he, sigma);
            const Multivector Pr = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * sigma));
            CVec3 a; for (int c = 0; c < 3; ++c) a[c] = real(s) * eta * omega * p[c] + cplx(0, 1) * omega * md[c];
            real acc = 0;
            CBEM_OMP(omp parallel for schedule(dynamic) reduction(+ : acc))
            for (int i = 0; i < ntheta; ++i) {
                const real st = std::sqrt(std::max(0.0, 1 - ct[i] * ct[i]));
                for (int j = 0; j < nphi; ++j) {
                    const real ph = 2 * pi * (j + 0.5) / nphi, w = wt[i] * 2 * pi / nphi;
                    const Vec3 xh(st * std::cos(ph), st * std::sin(ph), ct[i]); const CVec3 xc = cvec(xh);
                    const Multivector Ff = Pr * far_field_curved(me, hs, ks, xh);
                    CVec3 E; for (int c = 0; c < 3; ++c) E[c] = Ff.c[kVec[c]] / sea;
                    if (src_outside) {
                        const CVec3 xa = ccross(xc, a), xax = ccross(xa, xc);
                        const cplx f = ks * std::exp(-cplx(0, 1) * ks * dot(xh, r0)) / (8 * pi);
                        for (int c = 0; c < 3; ++c) E[c] += f * (real(s) * xax[c] + cplx(0, 1) * xa[c]);
                    }
                    real e2 = 0; for (int c = 0; c < 3; ++c) e2 += std::norm(E[c]);
                    acc += w * e2;
                }
            }
            Ps[is] = 0.5 * Zw * acc;
        }
        const real P0 = 0.5 * omega * den;
        R.radiative = (Ps[0] + Ps[1]) / P0;
        R.nonradiative = R.total - R.radiative;
        R.rad_plus = Ps[0] / P0; R.rad_minus = Ps[1] / P0;
        R.glum = 2 * (Ps[0] - Ps[1]) / (Ps[0] + Ps[1]);
        R.glum_free = 2 * (Pf_p - Pf_m) / (Pf_p + Pf_m);
        return R;
    }
    // Strahlende Rate: Fernfeld im Aussenraum (Dipol im Aussenraum: Dipol + Streufeld)
    const cplx ka = ext.k(omega), sea = std::sqrt(ext.eps);
    std::vector<real> ct, wt; gauss_legendre(ntheta, ct, wt);
    const int nphi = 2 * ntheta;
    real P = 0, Pp = 0, Pm = 0, P0p = 0, P0m = 0;
    const int sp = helicity_projector_sign(+1);
    const Multivector Pplus = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * sp));
    const Multivector Pminus = Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, -0.5 * sp));
    auto split = [&](const CVec3& E, const Vec3& xh, real& a, real& b2) {  // Helizitaetsanteile des transversalen Feldes E
        const CVec3 xc = cvec(xh), xe = ccross(xc, E);
        const Multivector F = Multivector::vector(E) + Multivector::blade(7) * Multivector::vector(xe);
        const Multivector A = Pplus * F, B = Pminus * F; a = 0; b2 = 0;
        for (int c = 0; c < 8; ++c) { a += std::norm(A.c[c]); b2 += std::norm(B.c[c]); }
    };
    const cplx km = std::abs(m.chi) > 0 ? cplx(0) : m.k(omega);      // Fernfeldmuster des freien Dipols nur achiral (g_lum frei)
    CBEM_OMP(omp parallel for schedule(dynamic) reduction(+ : P, Pp, Pm, P0p, P0m))
    for (int i = 0; i < ntheta; ++i) {
        const real st = std::sqrt(std::max(0.0, 1 - ct[i] * ct[i]));
        for (int j = 0; j < nphi; ++j) {
            const real ph = 2 * pi * (j + 0.5) / nphi, w = wt[i] * 2 * pi / nphi;
            const Vec3 xh(st * std::cos(ph), st * std::sin(ph), ct[i]); const CVec3 xc = cvec(xh);
            const Multivector Ff = far_field_curved(me, he, ka, xh);
            CVec3 Et;
            for (int c = 0; c < 3; ++c) Et[c] = Ff.c[kVec[c]] / sea;
            // Fernfeld des freien Dipols (Muster im Quellmedium, fuer g_lum frei und fuer den Dipol im Aussenraum)
            const CVec3 e0 = ccross(ccross(xc, p), xc), em = ccross(xc, md);
            const cplx ex = std::exp(-cplx(0, 1) * km * dot(xh, r0));
            const cplx ph0 = km * km / (4 * pi * m.eps) * ex, phm = -omega * km / (4 * pi) * ex;
            CVec3 E0; for (int c = 0; c < 3; ++c) E0[c] = ph0 * e0[c] + phm * em[c];
            if (src_outside) for (int c = 0; c < 3; ++c) Et[c] += E0[c];
            real a = 0; for (int c = 0; c < 3; ++c) a += std::norm(Et[c]);
            P += w * a;
            real hp, hm2, hp0, hm0; split(Et, xh, hp, hm2); split(E0, xh, hp0, hm0);
            Pp += w * hp; Pm += w * hm2; P0p += w * hp0; P0m += w * hm0;
        }
    }
    const real P0 = 0.5 * omega * den;
    R.radiative = 0.5 * std::real(sea) * P / P0;
    R.nonradiative = R.total - R.radiative;
    R.rad_plus = R.radiative * Pp / (Pp + Pm); R.rad_minus = R.radiative * Pm / (Pp + Pm);
    R.glum = 2 * (Pp - Pm) / (Pp + Pm);
    // frei: achiral aus dem Fernfeldmuster wie dipole_rates; chiral aus den Leistungen je Helizitaet (Kanaele mit k_pm)
    R.glum_free = std::abs(m.chi) > 0 ? 2 * (Pf_p - Pf_m) / (Pf_p + Pf_m) : 2 * (P0p - P0m) / (P0p + P0m);
    return R;
}

DipoleRates CurvedLayeredScatteringProblem::dipole_rates(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta) const {
    const Medium& ext = exterior_medium();
    int src = 0; const std::vector<cplx> b = dipole_rhs(r0, p, md, &src);
    const Medium& m = g_.region_medium[src];
    DipoleRates R;
    const std::size_t ix = static_cast<std::size_t>(region_pos_[src]);
    const QuadraticMesh& rm = *region_mesh_[ix];
    real hm = 0; for (real x : rm.flat.hmax) hm += x; hm /= std::max<std::size_t>(1, rm.flat.hmax.size());
    R.distance = distance_to_surface(rm.flat, {r0}, 10 * hm)[0];
    R.too_close = R.distance < 0.02 * hm;
    // Gesamtrate aus dem Streufeld am Dipolort (Darstellung des Quellgebiets aus Spur minus Dipolspur)
    const Multivector Fs = region_rep(src, h, &b, {r0}, NearFieldOptions{})[0];
    std::vector<cplx> he = exterior_trace(h);
    if (src == 0) { const std::vector<cplx> be = exterior_trace(b); for (std::size_t i = 0; i < he.size(); ++i) he[i] -= be[i]; }
    DipoleRates Rr = curved_dipole_rates(Fs, m, src == 0, exterior_mesh(), he, ext, omega_, r0, p, md, ntheta);
    Rr.distance = R.distance; Rr.too_close = R.too_close;
    return Rr;
}

NearFieldEval CurvedLayeredScatteringProblem::field_evaluator(const std::vector<cplx>& h, const std::vector<cplx>& b,
                                                             std::shared_ptr<const IncidentField> inc, int src, const NearFieldOptions& opt) const {
    if (h.size() != T_->size() || b.size() != T_->size())
        throw std::invalid_argument("CurvedLayeredScatteringProblem::field_evaluator: Spur und rechte Seite aller Flaechen erwartet");
    if (!inc) throw std::invalid_argument("CurvedLayeredScatteringProblem::field_evaluator: kein einfallendes Feld");
    auto hp = std::make_shared<const std::vector<cplx>>(h);
    auto bp = std::make_shared<const std::vector<cplx>>(b);
    return [this, hp, bp, inc, src, opt](const std::vector<Vec3>& pts) { return near_field_source(*hp, *bp, *inc, src, pts, opt); };
}

NearFieldEval CurvedLayeredScatteringProblem::plane_wave_evaluator(const std::vector<cplx>& h, const Vec3& d0, const CVec3& p,
                                                                  const NearFieldOptions& opt) const {
    const Vec3 d = d0 / norm(d0);
    const Medium& ext = exterior_medium();
    const std::vector<cplx> be = project_plane_wave_curved(exterior_mesh(), plane_wave_incidence(ext, omega_, d, p).k, ext.eps, d, p);
    std::vector<cplx> b(T_->size(), cplx(0));
    for (std::size_t l = 0; l < ext_el_.size(); ++l) for (int q = 0; q < 24; ++q) b[24 * ext_el_[l] + q] = be[24 * l + q];
    return field_evaluator(h, b, std::make_shared<PlaneWaveField>(ext, omega_, d, p), 0, opt);
}

NearFieldEval CurvedLayeredScatteringProblem::dipole_field_evaluator(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md,
                                                                    const NearFieldOptions& opt) const {
    int src = 0; const std::vector<cplx> b = dipole_rhs(r0, p, md, &src);
    return field_evaluator(h, b, std::make_shared<DipoleField>(g_.region_medium[src], omega_, r0, p, md), src, opt);
}

Vec3 emitter_force_from_gradient(const FieldGradient& g, const Medium& m, real omega, const CVec3& p, const CVec3& md) {
    real F[3];
    for (int i = 0; i < 3; ++i) {
        cplx s = 0;
        for (int j = 0; j < 3; ++j) s += p[j] * std::conj(g.dE[i][j]) + md[j] * std::conj(g.dH[i][j]);
        F[i] = 0.5 * std::real(s);
    }
    if (std::abs(m.chi) > 0) {                                           // chiral (v0.72): Rueckstoss aus free_dipole_recoil
        const Vec3 Pi = free_dipole_recoil(m, omega, p, md);
        return Vec3(F[0] - Pi.x, F[1] - Pi.y, F[2] - Pi.z);
    }
    const CVec3 mc{std::conj(md[0]), std::conj(md[1]), std::conj(md[2])};
    const CVec3 pxm = ccross(p, mc);
    const real c = std::real(omega * m.k(omega) * m.k(omega) * m.k(omega)) / (12 * pi);
    return Vec3(F[0] - c * std::real(pxm[0]), F[1] - c * std::real(pxm[1]), F[2] - c * std::real(pxm[2]));
}

Vec3 CurvedLayeredScatteringProblem::emitter_force(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, real delta) const {
    int src = 0; const std::vector<cplx> b = dipole_rhs(r0, p, md, &src);
    // Streufeld allein: Quelle ZeroField, Dipolspur im Quellgebiet abgezogen
    const auto g = fields_with_gradients(field_evaluator(h, b, std::make_shared<ZeroField>(), src, NearFieldOptions{}), {r0}, delta);
    return emitter_force_from_gradient(g[0], g_.region_medium[src], omega_, p, md);
}

Vec3 curved_radiated_momentum(const QuadraticMesh& me, const std::vector<cplx>& he, const Medium& ext, real omega, bool src_outside, const Vec3& r0,
                              const CVec3& p, const CVec3& md, int ntheta) {
    const bool chiral = std::abs(ext.chi) > 0;
    const cplx sea = std::sqrt(ext.eps), eta = std::sqrt(ext.mu) / std::sqrt(ext.eps);
    const real Zw = std::real(std::sqrt(ext.eps / ext.mu));
    std::vector<real> ct, wt; gauss_legendre(ntheta, ct, wt);
    const int nphi = 2 * ntheta;
    real Pi[3] = {0, 0, 0};
    // Kanaele: chiral je Helizitaet s mit P_sigma (sigma = -s) und k_s; achiral ein Kanal, freier Dipol als Summe beider s
    const int nch = chiral ? 2 : 1;
    for (int ic = 0; ic < nch; ++ic) {
        const int s = ic == 0 ? +1 : -1, sigma = chiral ? -s : 0;
        const cplx ks = chiral ? ext.k(omega, sigma) : ext.k(omega);
        const std::vector<cplx> hs = chiral ? helicity_part(he, sigma) : he;
        const Multivector Pr = chiral ? Multivector::blade(0, 0.5) + Multivector::blade(7, cplx(0, 0.5 * sigma)) : Multivector::blade(0, 1.0);
        const real kw = std::real(ks) / omega * 0.5 * Zw;               // Impulsstrom je |E_inf|^2: (k_s/omega) sqrt(eps/mu)/2
        real acc[3] = {0, 0, 0};
        CBEM_OMP(omp parallel for schedule(dynamic) reduction(+ : acc[:3]))
        for (int i = 0; i < ntheta; ++i) {
            const real st = std::sqrt(std::max(0.0, 1 - ct[i] * ct[i]));
            for (int j = 0; j < nphi; ++j) {
                const real ph = 2 * pi * (j + 0.5) / nphi, w = wt[i] * 2 * pi / nphi;
                const Vec3 xh(st * std::cos(ph), st * std::sin(ph), ct[i]); const CVec3 xc = cvec(xh);
                const Multivector Ff = Pr * far_field_curved(me, hs, ks, xh);
                CVec3 E; for (int c = 0; c < 3; ++c) E[c] = Ff.c[kVec[c]] / sea;
                if (src_outside)
                    for (int ss : {+1, -1}) {
                        if (chiral && ss != s) continue;
                        CVec3 a; for (int c = 0; c < 3; ++c) a[c] = real(ss) * eta * omega * p[c] + cplx(0, 1) * omega * md[c];
                        const CVec3 xa = ccross(xc, a), xax = ccross(xa, xc);
                        const cplx f = ks * std::exp(-cplx(0, 1) * ks * dot(xh, r0)) / (8 * pi);
                        for (int c = 0; c < 3; ++c) E[c] += f * (real(ss) * xax[c] + cplx(0, 1) * xa[c]);
                    }
                real e2 = 0; for (int c = 0; c < 3; ++c) e2 += std::norm(E[c]);
                acc[0] += w * e2 * xh.x; acc[1] += w * e2 * xh.y; acc[2] += w * e2 * xh.z;
            }
        }
        for (int c = 0; c < 3; ++c) Pi[c] += kw * acc[c];
    }
    return Vec3(Pi[0], Pi[1], Pi[2]);
}

Vec3 CurvedLayeredScatteringProblem::radiated_momentum(const std::vector<cplx>& h, const Vec3& r0, const CVec3& p, const CVec3& md, int ntheta) const {
    int src = 0; const std::vector<cplx> b = dipole_rhs(r0, p, md, &src);
    std::vector<cplx> he = exterior_trace(h);
    if (src == 0) { const std::vector<cplx> be = exterior_trace(b); for (std::size_t i = 0; i < he.size(); ++i) he[i] -= be[i]; }
    return curved_radiated_momentum(exterior_mesh(), he, exterior_medium(), omega_, src == 0, r0, p, md, ntheta);
}

LayeredResult CurvedLayeredScatteringProblem::solve_full(const std::vector<cplx>& b, const SolveOptions& o) const {
    if (b.size() != T_->size()) throw std::invalid_argument("CurvedLayeredScatteringProblem::solve_full: rechte Seite aller Flaechen erwartet");
    LinOp A = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->apply(x, y); };
    LinOp M = [&](const std::vector<cplx>& x, std::vector<cplx>& y) { T_->precondition(x, y); };
    LayeredResult r; const GmresResult gr = gmres(A, b, r.h, &M, o.tol, o.restart, o.max_iter);
    r.iterations = gr.iterations; r.residual = gr.rel_residual;
    return r;
}

int add_thin_coated_body(CurvedLayeredGeometry& g, const QuadraticMesh& surface, const Medium& core, const std::vector<Coating>& coatings,
                         real inner_fraction, int parent) {
    const int r = add_body(g, surface, core, parent);
    g.add_thin_coating(static_cast<int>(g.surfaces.size()) - 1, coatings, inner_fraction);
    return r;
}

void curved_thin_layer_blocks(const QuadraticMesh& m, const std::vector<std::array<real, 9>>& S, const std::vector<std::size_t>& elems,
                              const Medium& in, const Medium& out, const std::vector<Coating>& coatings, real f, real omega,
                              std::vector<std::vector<cplx>>& JG, std::vector<CurvedCoupling>* coup) {
    // Sprungbedingungen erster Ordnung fuer Pasteur-Medien (v0.75; achiral wie v0.73). Stetig ueber die Schicht: E_t, H_t, D_n, B_n.
    // Je Medium E_n = (mu D_n - i chi B_n)/Delta, H_n = (eps B_n + i chi D_n)/Delta (Delta = eps mu - chi^2), B_t = mu H_t - i chi E_t,
    // D_t = eps E_t + i chi H_t. Mit Differenzen Schicht minus verdraengtes Medium, mit d gewichtet und summiert:
    //   [E_t] = grad_G(A_ED D_n + A_EB B_n) - i omega n x (Bt_H H_t + Bt_E E_t),
    //   [H_t] = grad_G(A_HD D_n + A_HB B_n) + i omega n x (Dt_E E_t + Dt_H H_t),
    //   [D_n] = -div_G(Dt_E E_t + Dt_H H_t),   [B_n] = -div_G(Bt_H H_t + Bt_E E_t).
    // Innenseite: delta E_t = -[E_t] usw., delta E_n, delta H_n aus den Beziehungen des Innenmediums.
    if (!(f >= 0.0 && f <= 1.0)) throw std::invalid_argument("curved_thin_layer_blocks: inner_fraction muss in [0, 1] liegen");
    const cplx I1(0, 1);
    struct Rel { cplx eD, eB, hD, hB; };                                // E_n = eD D_n + eB B_n, H_n = hD D_n + hB B_n
    auto rel = [&](const Medium& md) { const cplx De = md.eps * md.mu - md.chi * md.chi; return Rel{md.mu / De, -I1 * md.chi / De, I1 * md.chi / De, md.eps / De}; };
    cplx AED = 0, AEB = 0, AHD = 0, AHB = 0, BtH = 0, BtE = 0, DtE = 0, DtH = 0;
    for (const Coating& c : coatings) {
        if (!(c.thickness >= 0)) throw std::invalid_argument("curved_thin_layer_blocks: negative Schichtdicke");
        const Rel rc = rel(c.medium);
        for (int side = 0; side < 2; ++side) {                          // Anteil innen (verdraengt in) und aussen (verdraengt out)
            const Medium& X = side == 0 ? in : out; const real d = c.thickness * (side == 0 ? f : 1.0 - f);
            const Rel rx = rel(X);
            AED += d * (rc.eD - rx.eD); AEB += d * (rc.eB - rx.eB); AHD += d * (rc.hD - rx.hD); AHB += d * (rc.hB - rx.hB);
            BtH += d * (c.medium.mu - X.mu); BtE += -I1 * d * (c.medium.chi - X.chi);
            DtE += d * (c.medium.eps - X.eps); DtH += I1 * d * (c.medium.chi - X.chi);
        }
    }
    const Rel r1 = rel(in);
    const cplx se2 = std::sqrt(out.eps), sm2 = std::sqrt(out.mu), se1 = std::sqrt(in.eps), sm1 = std::sqrt(in.mu), iw(0, omega);
    const int VEC[3] = {1, 2, 4}, BIV[3] = {6, 5, 3}; const real BS[3] = {1, -1, 1};
    auto cdot = [](const Vec3& n, const CVec3& a) { return n.x * a[0] + n.y * a[1] + n.z * a[2]; };
    auto ncross = [](const Vec3& n, const CVec3& a) { return CVec3{n.y * a[2] - n.z * a[1], n.z * a[0] - n.x * a[2], n.x * a[1] - n.y * a[0]}; };
    // Eingang (cin): Spur e_cin; E = Vektoranteil / sqrt(eps2), H = Bivektoranteil * BS / sqrt(mu2) (konstante Vektoren Eh, Hh)
    // Daraus die konstanten Vektoren fuer psi (n.A): D_n -> AD, B_n -> AB; S_E = A_ED D_n + A_EB B_n -> ASE, S_H -> ASH;
    // tangentiale Groessen psi P V: Delta D_t -> VD, Delta B_t -> VB
    struct Inp { CVec3 ASE, ASH, VD, VB; bool zero; };
    Inp inp[8];
    for (int cin = 0; cin < 8; ++cin) {
        CVec3 Eh{0, 0, 0}, Hh{0, 0, 0}; bool any = false;
        for (int d = 0; d < 3; ++d) {
            if (cin == VEC[d]) { Eh[d] = 1.0 / se2; any = true; }
            if (cin == BIV[d]) { Hh[d] = BS[d] / sm2; any = true; }
        }
        Inp& q = inp[cin]; q.zero = !any;
        for (int d = 0; d < 3; ++d) {
            const cplx AD = out.eps * Eh[d] + I1 * out.chi * Hh[d], AB = out.mu * Hh[d] - I1 * out.chi * Eh[d];
            q.ASE[d] = AED * AD + AEB * AB; q.ASH[d] = AHD * AD + AHB * AB;
            q.VD[d] = DtE * Eh[d] + DtH * Hh[d]; q.VB[d] = BtH * Hh[d] + BtE * Eh[d];
        }
    }
    // Innenseite aus den Spruengen (Werte): delta = -Sprung; Beitrag zur Spur sqrt(eps1)(dE_t + n dE_n), sqrt(mu1)(dH_t + n dH_n)
    auto add_inner = [&](std::vector<cplx>& T, const Vec3& n, const real* psia, real w, int b, int cin,
                         const CVec3& jEt, const CVec3& jHt, cplx jDn, cplx jBn) {
        const cplx dEn = r1.eD * (-jDn) + r1.eB * (-jBn), dHn = r1.hD * (-jDn) + r1.hB * (-jBn);
        const real nr[3] = {n.x, n.y, n.z};
        for (int d = 0; d < 3; ++d) {
            const cplx dv = se1 * (-jEt[d] + nr[d] * dEn), dh = sm1 * (-jHt[d] + nr[d] * dHn);
            for (int a = 0; a < 3; ++a) {
                T[(8 * a + VEC[d]) * 24 + 8 * b + cin] += w * psia[a] * dv;
                T[(8 * a + BIV[d]) * 24 + 8 * b + cin] += w * psia[a] * dh * BS[d];
            }
        }
    };
    const QuadRule r = QuadRule::subdivided(2);
    const real dlu[3] = {-1, 1, 0}, dlv[3] = {-1, 0, 1};               // Ableitungen der baryzentrischen lambda nach u, v
    CBEM_OMP(omp parallel for schedule(dynamic, 8))
    for (long ie = 0; ie < static_cast<long>(elems.size()); ++ie) {
        const std::size_t t = elems[ie];
        // Geometrie als Polynom X = A + B u + C v + D u^2 + E u v + F v^2 (wie CurvedKernelEntries)
        const auto V = m.flat.vertices(t); const auto& M = m.mid[t];
        const Vec3 Bp = V[0] * -3.0 - V[1] + M[0] * 4.0, Cp = V[0] * -3.0 - V[2] + M[2] * 4.0;
        const Vec3 Dp = (V[0] + V[1]) * 2.0 - M[0] * 4.0, Ep = (V[0] - M[0] + M[1] - M[2]) * 4.0, Fp = (V[0] + V[2]) * 2.0 - M[2] * 4.0;
        std::vector<cplx>& G = JG[t];
        for (std::size_t qp = 0; qp < r.w.size(); ++qp) {
            const real u = r.bary[qp][1], v = r.bary[qp][2];
            const real lam[3] = {r.bary[qp][0], u, v};
            const Vec3 Xu = Bp + Dp * (2 * u) + Ep * v, Xv = Cp + Ep * u + Fp * (2 * v);
            const Vec3 Xuu = Dp * 2.0, Xuv = Ep, Xvv = Fp * 2.0;
            const Vec3 c = cross(Xu, Xv); const real J = norm(c); const Vec3 n = c / J;
            auto tang = [&](const Vec3& a) { return a - n * dot(n, a); };
            const Vec3 nu = tang(cross(Xuu, Xv) + cross(Xu, Xuv)) / J, nv = tang(cross(Xuv, Xv) + cross(Xu, Xvv)) / J;
            const real g11 = dot(Xu, Xu), g12 = dot(Xu, Xv), g22 = dot(Xv, Xv), det = g11 * g22 - g12 * g12;
            const real i11 = g22 / det, i12 = -g12 / det, i22 = g11 / det;
            const real w = 0.5 * r.w[qp] * J;
            real psi[3], pu[3], pv[3];
            for (int a = 0; a < 3; ++a) {
                psi[a] = pu[a] = pv[a] = 0;
                for (int k = 0; k < 3; ++k) { psi[a] += S[t][a * 3 + k] * lam[k]; pu[a] += S[t][a * 3 + k] * dlu[k]; pv[a] += S[t][a * 3 + k] * dlv[k]; }
            }
            for (int b = 0; b < 3; ++b)
                for (int cin = 0; cin < 8; ++cin) {
                    const Inp& q = inp[cin];
                    if (q.zero) continue;                                       // Skalar- und Pseudoskalaranteil: keine Schichtwirkung
                    // grad_G psi_b (n.A) aus den Ableitungen nach u, v
                    auto grad = [&](const CVec3& A, CVec3& g) {
                        const cplx fu = pu[b] * cdot(n, A) + psi[b] * cdot(nu, A), fv = pv[b] * cdot(n, A) + psi[b] * cdot(nv, A);
                        const cplx cu = i11 * fu + i12 * fv, cv = i12 * fu + i22 * fv;
                        g = {cu * Xu.x + cv * Xv.x, cu * Xu.y + cv * Xv.y, cu * Xu.z + cv * Xv.z};
                    };
                    // div_G (psi_b P V) = sum g^ij [(V.X_j) psi_i - (n.V)(n_i.X_j) psi]
                    auto divg = [&](const CVec3& Vv) {
                        const cplx na = cdot(n, Vv), aXu = cdot(Xu, Vv), aXv = cdot(Xv, Vv);
                        const cplx du_u = aXu * pu[b] - na * dot(nu, Xu) * psi[b], du_v = aXv * pu[b] - na * dot(nu, Xv) * psi[b];
                        const cplx dv_u = aXu * pv[b] - na * dot(nv, Xu) * psi[b], dv_v = aXv * pv[b] - na * dot(nv, Xv) * psi[b];
                        return i11 * du_u + i12 * (du_v + dv_u) + i22 * dv_v;
                    };
                    CVec3 gE, gH; grad(q.ASE, gE); grad(q.ASH, gH);
                    const CVec3 nB = ncross(n, q.VB), nD = ncross(n, q.VD);
                    CVec3 jEt, jHt;
                    for (int d = 0; d < 3; ++d) { jEt[d] = gE[d] - iw * psi[b] * nB[d]; jHt[d] = gH[d] + iw * psi[b] * nD[d]; }
                    const cplx jDn = -divg(q.VD), jBn = -divg(q.VB);
                    add_inner(G, n, psi, w, b, cin, jEt, jHt, jDn, jBn);
                }
        }
    }
    if (!coup) return;
    // Kantenterme: ∫_tau psi_a grad f = gebrochen + 1/2 ∮ psi_a (f_nb - f_eigen) nu, ebenso div (v.nu); f = S_E, S_H bzw.
    // v = Delta D_t, Delta B_t der Spur. Eigenanteil in JG[t], Nachbaranteil als Kopplung (t, t_nb).
    std::map<std::pair<int, int>, std::vector<std::pair<std::size_t, int>>> edges;
    for (std::size_t t : elems)
        for (int e = 0; e < 3; ++e) {
            const int a = m.flat.T[t][e], b = m.flat.T[t][(e + 1) % 3];
            edges[{std::min(a, b), std::max(a, b)}].emplace_back(t, e);
        }
    for (const auto& kv : edges)                                         // vor der parallelen Schleife pruefen (dort kein throw)
        if (kv.second.size() != 2) throw std::invalid_argument("curved_thin_layer_blocks: Flaeche nicht geschlossen oder nicht konform");
    std::vector<real> gs, gw; gauss_legendre01(6, gs, gw);
    auto frame = [&](std::size_t t, const real* l, Vec3& Xu, Vec3& Xv, Vec3& n) {
        const auto V = m.flat.vertices(t); const auto& M = m.mid[t];
        const Vec3 Bp = V[0] * -3.0 - V[1] + M[0] * 4.0, Cp = V[0] * -3.0 - V[2] + M[2] * 4.0;
        const Vec3 Dp = (V[0] + V[1]) * 2.0 - M[0] * 4.0, Ep = (V[0] - M[0] + M[1] - M[2]) * 4.0, Fp = (V[0] + V[2]) * 2.0 - M[2] * 4.0;
        Xu = Bp + Dp * (2 * l[1]) + Ep * l[2]; Xv = Cp + Ep * l[1] + Fp * (2 * l[2]);
        const Vec3 cc = cross(Xu, Xv); n = cc / norm(cc);
    };
    std::vector<std::size_t> pos(m.size(), 0);
    for (std::size_t i = 0; i < elems.size(); ++i) pos[elems[i]] = i;
    const std::size_t c0 = coup->size();
    coup->resize(c0 + 3 * elems.size());
    CBEM_OMP(omp parallel for schedule(dynamic, 8))
    for (long ie = 0; ie < static_cast<long>(elems.size()); ++ie) {
        const std::size_t t = elems[ie];
        for (int e = 0; e < 3; ++e) {
            const int va = m.flat.T[t][e], vb = m.flat.T[t][(e + 1) % 3];
            const auto& sh = edges.at({std::min(va, vb), std::max(va, vb)});
            const std::size_t tn = sh[0].first == t ? sh[1].first : sh[0].first; const int en = sh[0].first == t ? sh[1].second : sh[0].second;
            CurvedCoupling& C = (*coup)[c0 + 3 * pos[t] + e];
            C.row = t; C.col = tn; C.B.assign(576, cplx(0));
            std::vector<cplx>& G = JG[t];
            for (std::size_t k = 0; k < gs.size(); ++k) {
                const real s = gs[k];
                real l[3] = {0, 0, 0}; l[e] = 1 - s; l[(e + 1) % 3] = s;       // Punkt (1 - s) V_a + s V_b
                real ln[3] = {0, 0, 0};                                         // derselbe Punkt im Nachbarelement
                const int ia = m.flat.T[tn][en] == va ? en : (en + 1) % 3, ib = ia == en ? (en + 1) % 3 : en;
                ln[ia] = 1 - s; ln[ib] = s;
                Vec3 Xu, Xv, n, Xun, Xvn, nn; frame(t, l, Xu, Xv, n); frame(tn, ln, Xun, Xvn, nn);
                const real dl[3] = {e == 0 ? -1.0 : e == 2 ? 1.0 : 0.0, e == 0 ? 1.0 : e == 1 ? -1.0 : 0.0, e == 1 ? 1.0 : e == 2 ? -1.0 : 0.0};
                const Vec3 dX = Xu * dl[1] + Xv * dl[2];                        // dX/ds entlang der Kante (u = lambda_1, v = lambda_2)
                const real len = norm(dX);
                const Vec3 nuv = cross(dX, n) / len;                            // Konormale nach aussen (Umlauf gegen den Uhrzeigersinn)
                const real w = gw[k] * len;
                real psia[3];
                for (int a = 0; a < 3; ++a) { psia[a] = 0; for (int q = 0; q < 3; ++q) psia[a] += S[t][a * 3 + q] * l[q]; }
                for (int side = 0; side < 2; ++side) {                          // 0: eigenes Element (-1/2), 1: Nachbar (+1/2)
                    const std::size_t ts = side == 0 ? t : tn; const real* ls = side == 0 ? l : ln; const Vec3& ns = side == 0 ? n : nn;
                    const real sg = side == 0 ? -0.5 : 0.5;
                    std::vector<cplx>& T = side == 0 ? G : C.B;
                    for (int b = 0; b < 3; ++b) {
                        real psib = 0; for (int q = 0; q < 3; ++q) psib += S[ts][b * 3 + q] * ls[q];
                        for (int cin = 0; cin < 8; ++cin) {
                            const Inp& q = inp[cin];
                            if (q.zero) continue;
                            // Werte der Seite: S_E = psi (n.ASE), S_H = psi (n.ASH), Delta D_t = psi P VD, Delta B_t = psi P VB
                            const cplx SE = psib * cdot(ns, q.ASE), SH = psib * cdot(ns, q.ASH);
                            auto tangv = [&](const CVec3& Vv) { const cplx nv = cdot(ns, Vv); return CVec3{psib * (Vv[0] - nv * ns.x), psib * (Vv[1] - nv * ns.y), psib * (Vv[2] - nv * ns.z)}; };
                            const CVec3 Dt = tangv(q.VD), Bt = tangv(q.VB);
                            const cplx jDn = -sg * cdot(nuv, Dt), jBn = -sg * cdot(nuv, Bt);
                            const CVec3 jEt{sg * SE * nuv.x, sg * SE * nuv.y, sg * SE * nuv.z}, jHt{sg * SH * nuv.x, sg * SH * nuv.y, sg * SH * nuv.z};
                            add_inner(T, n, psia, w, b, cin, jEt, jHt, jDn, jBn);
                        }
                    }
                }
            }
        }
    }
}

double CurvedLayeredScatteringProblem::hmatrix_bytes() const { double b = 0; for (auto& h : hms_) b += h->stats().bytes(); return b; }
double CurvedLayeredScatteringProblem::near_seconds() const { double t = 0; for (auto& e : ents_) t += e->near_seconds(); return t; }

}  // namespace cbem
