"""Nahfeld einer (geschichteten) Kugel nach Mie ausserhalb der aeusseren Flaeche (Bohren-Huffman, Kap. 4; e^{-i omega t}).

Einfall entlang z, E_0 = x (Amplitude 1) im Medium eps2 (mu = 1), omega = k0. Aussen gilt fuer jede geschichtete Kugel dieselbe
Entwicklung mit ihren Koeffizienten a_n, b_n (tools/mie_coated.py):
  E_inc = sum E_n (M_o1n^(1) - i N_e1n^(1)),          H_inc = -(k/omega) sum E_n (M_e1n^(1) + i N_o1n^(1)),
  E_s   = sum E_n (i a_n N_e1n^(3) - b_n M_o1n^(3)),   H_s   =  (k/omega) sum E_n (i b_n N_o1n^(3) + a_n M_e1n^(3)),
  E_n = i^n (2n+1) / (n (n+1)); (3) = spharische Hankelfunktion h_n^(1). H in der Normierung des Kerns (F = sqrt(eps) E + I H,
  ebene Welle H = sqrt(eps) d x E). y-Polarisation durch Drehung um 90 Grad um z; zirkular p = x + i s y (wie
  circular_polarization im Kern).
Innen (homogene Kugel, v0.66; Bohren-Huffman 4.40, 4.52, mu = 1, m = k1/k):
  E_1 = sum E_n (c_n M_o1n^(1) - i d_n N_e1n^(1)),    H_1 = -(k1/omega) sum E_n (d_n M_e1n^(1) + i c_n N_o1n^(1)),
  mit j_n(k1 r) und c_n = [j(x) xh'(x) - h(x) xj'(x)] / [j(mx) xh'(x) - h(x) (mx j(mx))'],
                    d_n = m [j(x) xh'(x) - h(x) xj'(x)] / [m^2 j(mx) xh'(x) - h(x) (mx j(mx))'].
Geschichtete Kugel innen (v0.77): fields_layered_inside, je Schicht C_l psi + D_l chi wie mie_coated.coeffs_layered.
Aufruf: python3 tools/mie_nearfield.py   (Selbsttests: das einfallende Feld aus der Entwicklung ist die ebene Welle; eine Kugel
aus dem Aussenmedium hat innen die ebene Welle)
"""
import os, sys
import numpy as np
from scipy.special import spherical_jn, spherical_yn
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mie_coated as mc


def _pi_tau(nmax, mu):
    pi_ = np.zeros(nmax + 1); tau = np.zeros(nmax + 1); pi_[1] = 1.0
    for n in range(2, nmax + 1): pi_[n] = (2 * n - 1) / (n - 1) * mu * pi_[n - 1] - n / (n - 1) * pi_[n - 2]
    for n in range(1, nmax + 1): tau[n] = n * mu * pi_[n] - (n + 1) * pi_[n - 1]
    return pi_, tau


def _vsh(n, z, dz, rho, th, ph, pin, taun):
    """M_o1n, M_e1n, N_o1n, N_e1n in (r, theta, phi) fuer Radialfunktion z(rho), dz = d(rho z)/d rho / rho."""
    st, cp, sp = np.sin(th), np.cos(ph), np.sin(ph)
    Mo = np.array([0, cp * pin * z, -sp * taun * z]); Me = np.array([0, -sp * pin * z, -cp * taun * z])
    No = np.array([sp * n * (n + 1) * st * pin * z / rho, sp * taun * dz, cp * pin * dz])
    Ne = np.array([cp * n * (n + 1) * st * pin * z / rho, cp * taun * dz, -sp * pin * dz])
    return Mo, Me, No, Ne


def fields_xpol(om, radii, eps, eps2, x, total=True, nmax=None):
    """E, H (kartesisch, komplex) am Punkt x ausserhalb der Kugel fuer x-polarisierten Einfall entlang z."""
    k = om * np.sqrt(eps2)
    nn, a, b = mc.coeffs_layered(om, radii, eps, eps2, nmax)
    r = np.linalg.norm(x); th = np.arccos(np.clip(x[2] / r, -1, 1)); ph = np.arctan2(x[1], x[0]); rho = k * r
    pi_, tau = _pi_tau(len(nn), np.cos(th))
    E = np.zeros(3, complex); H = np.zeros(3, complex)
    for i, n in enumerate(nn):
        En = 1j ** n * (2 * n + 1) / (n * (n + 1))
        j = spherical_jn(n, rho); dj = spherical_jn(n, rho, True); y = spherical_yn(n, rho); dy = spherical_yn(n, rho, True)
        h = j + 1j * y; dh = dj + 1j * dy
        Mo, Me, No, Ne = _vsh(n, h, (h + rho * dh) / rho, rho, th, ph, pi_[n], tau[n])
        E += En * (1j * a[i] * Ne - b[i] * Mo); H += (k / om) * En * (1j * b[i] * No + a[i] * Me)
        if total:
            Mo1, Me1, No1, Ne1 = _vsh(n, j, (j + rho * dj) / rho, rho, th, ph, pi_[n], tau[n])
            E += En * (Mo1 - 1j * Ne1); H += -(k / om) * En * (Me1 + 1j * No1)
    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    R = np.array([[st * cp, ct * cp, -sp], [st * sp, ct * sp, cp], [ct, -st, 0]])   # (r, theta, phi) -> (x, y, z)
    return R @ E, R @ H


def fields_inside_xpol(om, a, eps1, eps2, x, nmax=None):
    """E, H (kartesisch) am Punkt x innerhalb einer homogenen Kugel (Radius a, eps1) fuer x-polarisierten Einfall entlang z."""
    k = om * np.sqrt(complex(eps2)); k1 = om * np.sqrt(complex(eps1)); m = k1 / k; xx = k * a
    if nmax is None: nmax = int(abs(xx) + 4 * abs(xx) ** (1 / 3) + 12)
    n = np.arange(1, nmax + 1)
    j = spherical_jn(n, xx); dj = spherical_jn(n, xx, True); h = j + 1j * spherical_yn(n, xx); dh = dj + 1j * spherical_yn(n, xx, True)
    jm = spherical_jn(n, m * xx); djm = spherical_jn(n, m * xx, True)
    xj_ = j + xx * dj; xh_ = h + xx * dh; mxj_ = jm + m * xx * djm           # Ableitungen von x j(x), x h(x), mx j(mx) nach x bzw. mx
    num = j * xh_ - h * xj_
    c = num / (jm * xh_ - h * mxj_); d = m * num / (m * m * jm * xh_ - h * mxj_)
    r = np.linalg.norm(x); th = np.arccos(np.clip(x[2] / r, -1, 1)) if r > 0 else 0.0; ph = np.arctan2(x[1], x[0]); rho = k1 * r
    pi_, tau = _pi_tau(nmax, np.cos(th))
    E = np.zeros(3, complex); H = np.zeros(3, complex)
    for i, nn in enumerate(n):
        En = 1j ** nn * (2 * nn + 1) / (nn * (nn + 1))
        z = spherical_jn(nn, rho); dz = spherical_jn(nn, rho, True)
        Mo, Me, No, Ne = _vsh(nn, z, (z + rho * dz) / rho, rho, th, ph, pi_[nn], tau[nn])
        E += En * (c[i] * Mo - 1j * d[i] * Ne); H += -(k1 / om) * En * (d[i] * Me + 1j * c[i] * No)
    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    R = np.array([[st * cp, ct * cp, -sp], [st * sp, ct * sp, cp], [ct, -st, 0]])
    return R @ E, R @ H


def fields_inside(om, a, eps1, eps2, x, s=0):
    """wie fields, innerhalb einer homogenen Kugel; s = 0: x-Polarisation, s = +-1: zirkular."""
    Ex, Hx = fields_inside_xpol(om, a, eps1, eps2, x)
    if s == 0: return Ex, Hx
    Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    Ey, Hy = fields_inside_xpol(om, a, eps1, eps2, Rz.T @ x); Ey, Hy = Rz @ Ey, Rz @ Hy
    return Ex + 1j * s * Ey, Hx + 1j * s * Hy


def fields_layered_inside_xpol(om, radii, eps, eps2, x, nmax=None):
    """E, H (kartesisch) am Punkt x innerhalb einer geschichteten Kugel (radii aufsteigend, eps je Schicht, Kern zuerst) fuer
    x-polarisierten Einfall entlang z (v0.77). In Schicht l je Mode die Radialfunktion z = gamma F_l(k_l r) / (k r) mit
    F_l = C_l psi + D_l chi (Riccati-Bessel, Rekursion wie mie_coated.coeffs_layered: TE stetig F und m F', TM stetig m F und F')
    und d(rho z)/d rho / rho = gamma F_l'(k_l r) / (k r); gamma aus dem Anschluss an das Aussenfeld an der aeusseren Flaeche:
    TE (b_n, M-Moden) gamma = [psi(x) - b_n xi(x)] / F_L(b), TM (a_n, N-Moden) gamma = [psi'(x) - a_n xi'(x)] / F_L'(b).
    Fuer eine Schicht ist das fields_inside_xpol."""
    radii = np.asarray(radii, float); eps = np.asarray(eps, complex)
    k = om * np.sqrt(complex(eps2)); xo = k * radii[-1]
    if nmax is None: nmax = int(abs(xo) + 4 * abs(xo) ** (1 / 3) + 12)
    nn, a, b = mc.coeffs_layered(om, radii, eps, eps2, nmax)
    ks = om * np.sqrt(eps); m = np.sqrt(eps / eps2)
    r = np.linalg.norm(x); lay = int(np.searchsorted(radii, r))
    if lay >= len(radii): raise ValueError("Punkt ausserhalb der Kugel")
    CD = {}
    for mode in ("a", "b"):
        C = np.ones(len(nn), complex); D = np.zeros(len(nn), complex); store = [(C, D)]
        for l in range(len(radii) - 1):
            rr = radii[l]; z1 = ks[l] * rr; z2 = ks[l + 1] * rr
            f1 = C * mc._psi(nn, z1) + D * mc._chi(nn, z1); g1 = C * mc._dpsi(nn, z1) + D * mc._dchi(nn, z1)
            if mode == "b": u, v = f1, m[l] * g1; wu, wv = 1.0, m[l + 1]
            else:           u, v = m[l] * f1, g1; wu, wv = m[l + 1], 1.0
            P, Q, dP, dQ = mc._psi(nn, z2), mc._chi(nn, z2), mc._dpsi(nn, z2), mc._dchi(nn, z2)
            det = P * dQ - Q * dP
            C, D = (u / wu * dQ - Q * v / wv) / det, (P * v / wv - dP * u / wu) / det
            store.append((C, D))
        zb = ks[-1] * radii[-1]; CL, DL = store[-1]
        xi = xo * (spherical_jn(nn, xo) + 1j * spherical_yn(nn, xo))
        dxi = (spherical_jn(nn, xo) + 1j * spherical_yn(nn, xo)) + xo * (spherical_jn(nn, xo, True) + 1j * spherical_yn(nn, xo, True))
        if mode == "b": gam = (mc._psi(nn, xo) - b * xi) / (CL * mc._psi(nn, zb) + DL * mc._chi(nn, zb))
        else:           gam = (mc._dpsi(nn, xo) - a * dxi) / (CL * mc._dpsi(nn, zb) + DL * mc._dchi(nn, zb))
        Cl, Dl = store[lay]; arg = ks[lay] * r
        CD[mode] = (gam * (Cl * mc._psi(nn, arg) + Dl * mc._chi(nn, arg)) / (k * r), gam * (Cl * mc._dpsi(nn, arg) + Dl * mc._dchi(nn, arg)) / (k * r))
    th = np.arccos(np.clip(x[2] / r, -1, 1)); ph = np.arctan2(x[1], x[0]); rho = ks[lay] * r
    pi_, tau = _pi_tau(len(nn), np.cos(th))
    E = np.zeros(3, complex); H = np.zeros(3, complex)
    for i, n in enumerate(nn):
        En = 1j ** n * (2 * n + 1) / (n * (n + 1))
        Mo, _, No, _ = _vsh(n, CD["b"][0][i], CD["b"][1][i], rho, th, ph, pi_[n], tau[n])
        _, Me, _, Ne = _vsh(n, CD["a"][0][i], CD["a"][1][i], rho, th, ph, pi_[n], tau[n])
        E += En * (Mo - 1j * Ne); H += -(ks[lay] / om) * En * (Me + 1j * No)
    st, ct, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    R = np.array([[st * cp, ct * cp, -sp], [st * sp, ct * sp, cp], [ct, -st, 0]])
    return R @ E, R @ H


def fields_layered_inside(om, radii, eps, eps2, x, s=0):
    """wie fields, innerhalb einer geschichteten Kugel (Kern und Schalen); s = 0: x-Polarisation, s = +-1: zirkular."""
    Ex, Hx = fields_layered_inside_xpol(om, radii, eps, eps2, x)
    if s == 0: return Ex, Hx
    Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    Ey, Hy = fields_layered_inside_xpol(om, radii, eps, eps2, Rz.T @ x); Ey, Hy = Rz @ Ey, Rz @ Hy
    return Ex + 1j * s * Ey, Hx + 1j * s * Hy


def fields(om, radii, eps, eps2, x, s=0, total=True):
    """s = 0: x-Polarisation; s = +-1: zirkular p = x + i s y."""
    Ex, Hx = fields_xpol(om, radii, eps, eps2, x, total)
    if s == 0: return Ex, Hx
    Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])                   # Drehung um +90 Grad: x -> y
    Ey, Hy = fields_xpol(om, radii, eps, eps2, Rz.T @ x, total); Ey, Hy = Rz @ Ey, Rz @ Hy
    return Ex + 1j * s * Ey, Hx + 1j * s * Hy


if __name__ == "__main__":
    om, eps2 = 0.5, 1.7689; k = om * np.sqrt(eps2)
    x = np.array([0.7, -0.4, 1.3])
    # Selbsttest: Kugel aus dem Aussenmedium -> a_n = b_n = 0, Gesamtfeld = ebene Welle
    E, H = fields(om, [1.0], [eps2], eps2, x, s=+1)
    Ew = np.array([1, 1j, 0]) * np.exp(1j * k * x[2]); Hw = np.sqrt(eps2) * np.cross([0, 0, 1], [1, 1j, 0]) * np.exp(1j * k * x[2])
    print("ebene Welle aus der Entwicklung: |E - E_w| = %.1e, |H - H_w| = %.1e" % (np.linalg.norm(E - Ew), np.linalg.norm(H - Hw)))
    E, H = fields_inside(om, 1.0, eps2, eps2, np.array([0.3, -0.2, 0.5]), s=+1)
    xi = np.array([0.3, -0.2, 0.5])
    Ew = np.array([1, 1j, 0]) * np.exp(1j * k * xi[2]); Hw = np.sqrt(eps2) * np.cross([0, 0, 1], [1, 1j, 0]) * np.exp(1j * k * xi[2])
    print("innen, Kugel aus dem Aussenmedium: |E - E_w| = %.1e, |H - H_w| = %.1e" % (np.linalg.norm(E - Ew), np.linalg.norm(H - Hw)))
    # Stetigkeit von E_t, H_t und eps E_n an der Oberflaeche einer Goldkugel in Wasser
    xs = np.array([0.48, 0.6, 0.64]); xs = xs / np.linalg.norm(xs); nrm = xs
    Ei, Hi = fields_inside(om, 1.0, -11 + 1.2j, eps2, xs * (1 - 1e-9), s=+1); Eo, Ho = fields(om, [1.0], [-11 + 1.2j], eps2, xs * (1 + 1e-9), s=+1)
    t = lambda v: v - nrm * np.dot(nrm, v)
    print("Stetigkeit an der Goldkugel: E_t %.1e, H_t %.1e, eps E_n %.1e" % (np.linalg.norm(t(Ei) - t(Eo)) / np.linalg.norm(Eo),
          np.linalg.norm(t(Hi) - t(Ho)) / np.linalg.norm(Ho), abs((-11 + 1.2j) * np.dot(nrm, Ei) - eps2 * np.dot(nrm, Eo)) / np.linalg.norm(Eo)))
    # geschichtete Kugel innen (v0.77): eine Schicht wie fields_inside; Goldkern mit Glasschale bis 1,2: Stetigkeit an beiden Flaechen
    xi = np.array([0.3, -0.2, 0.5])
    E1, H1 = fields_inside(om, 1.0, -11 + 1.2j, eps2, xi, s=+1); E2, H2 = fields_layered_inside(om, [1.0], [-11 + 1.2j], eps2, xi, s=+1)
    print("geschichtet innen, eine Schicht gegen fields_inside: E %.1e, H %.1e" % (np.linalg.norm(E1 - E2) / np.linalg.norm(E1), np.linalg.norm(H1 - H2) / np.linalg.norm(H1)))
    rad, ep = [1.0, 1.2], [-11 + 1.2j, 2.25]
    for R0, fin, fout in ((1.0, lambda p: fields_layered_inside(om, rad, ep, eps2, p, s=+1), lambda p: fields_layered_inside(om, rad, ep, eps2, p, s=+1)),
                          (1.2, lambda p: fields_layered_inside(om, rad, ep, eps2, p, s=+1), lambda p: fields(om, rad, ep, eps2, p, s=+1))):
        Ei, Hi = fin(xs * R0 * (1 - 1e-9)); Eo, Ho = fout(xs * R0 * (1 + 1e-9))
        print("Goldkern mit Glasschale, Stetigkeit bei r = %.1f: E_t %.1e, H_t %.1e" % (R0, np.linalg.norm(t(Ei) - t(Eo)) / np.linalg.norm(Eo),
              np.linalg.norm(t(Hi) - t(Ho)) / np.linalg.norm(Ho)))
    E, H = fields(1.0, [1.0], [-2 + 0.3j], 1.0, np.array([0.0, 0.0, 1.5]), s=+1)
    print("Goldaehnliche Kugel, Punkt (0, 0, 1.5): |E|^2 =", np.sum(abs(E) ** 2) / 2)
