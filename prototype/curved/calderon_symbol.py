"""Hauptsymbol von T_1 und Vorkonditionierer vom Calderon-Typ (Messung nach v0.80; prototype/curved/calderon_precond.cpp).

Ebene Flaeche, Normale n = e3, Tangentialfrequenz in Richtung xi (Winkel th): Symbol des Cauchy-Operators E = -i xi n
(Linksmultiplikation, E^2 = 1), T_1 = 1/2 (1 + E) + 1/2 (1 - E) J mit J = transmission_map(n, innen, aussen).
  1. J vertauscht NICHT mit E (relativ 0,84): E wirkt durch Linksmultiplikation, J ist nur unter Drehungen (Sandwich) invariant.
  2. Beste Naeherung der Inversen der Form X + E Y bzw. X + E Y + E Z E mit drehinvarianten X, Y, Z (Kommutante der Drehungen
     um n, Dimension 24): kein exaktes Inverses (Rest Gold 0,78 bzw. 0,35).
  3. Spektren von T M fuer einfache Kandidaten: bei Re eps < 0 bleibt stets ein Eigenwert mit negativem Realteil (Gold -2,27 fuer
     M = 1/2 (1 + E) + 1/2 (1 - E) J^-1), waehrend der lokale Vorkonditionierer 2 (1 + J)^-1 vier Werte rechts der Null hat.
Aufruf (nach dem Bau mit Python-Anbindung): PYTHONPATH=build/python python3 prototype/curved/calderon_symbol.py
"""
import numpy as np, cliffordbem as cb
B = [cb.Multivector.blade(b, 1.0) for b in range(8)]
def L(mv): return np.array(mv.left_matrix())
def vec(x): return float(x[0])*B[1] + float(x[1])*B[2] + float(x[2])*B[4]
n=(0,0,1.0)
def rot(th):
    c_, s_ = float(np.cos(th/2)), float(np.sin(th/2)); R = c_*B[0] - s_*B[3]; Rt = c_*B[0] + s_*B[3]
    M = np.zeros((8,8),complex)
    for c in range(8): M[:,c] = np.array((R*B[c])*Rt).ravel() if False else np.array(((R*B[c])*Rt).c)
    return M
ths = np.linspace(0, 2*np.pi, 16, endpoint=False); Rs=[rot(t) for t in ths]
basis=[]
for i in range(8):
    for j in range(8):
        Eij=np.zeros((8,8),complex); Eij[i,j]=1
        basis.append((sum(R@Eij@np.linalg.inv(R) for R in Rs)/len(Rs)).ravel())
U,s,Vh=np.linalg.svd(np.array(basis).T, full_matrices=False); r=(s>1e-10).sum(); Q=U[:,:r]
def Ehat(th): return -1j*L(vec((np.cos(th),np.sin(th),0))*vec(n))
print("--- beste Inverse X + E Y; Spektrum 2(1+J)^-1 T und T Mc")
for eps_in in (-11+1.2j, 2.25, -2.3+0.2j):
    J = np.array(cb.transmission_map(n, cb.Medium(eps=eps_in), cb.Medium(eps=1.0)))
    A=0.5*(np.eye(8)+J); Bm=0.5*(np.eye(8)-J)
    T=lambda th: A + Ehat(th)@Bm
    th0=0.3; T0=T(th0); E0=Ehat(th0)
    cols=[(T0@Q[:,k].reshape(8,8)).ravel() for k in range(r)]+[(T0@E0@Q[:,k].reshape(8,8)).ravel() for k in range(r)]
    c=np.linalg.lstsq(np.array(cols).T, np.eye(8).ravel(), rcond=None)[0]
    X=sum(c[k]*Q[:,k].reshape(8,8) for k in range(r)); Y=sum(c[r+k]*Q[:,k].reshape(8,8) for k in range(r))
    errs=[np.linalg.norm(T(t)@(X+Ehat(t)@Y)-np.eye(8)) for t in (0.3,1.1,2.5)]
    ev=np.linalg.eigvals(np.linalg.solve(A, T(0.3)))
    # einfache Formel aus der Herleitung
    Ji=np.linalg.inv(J); Mc=0.5*((np.eye(8)+Ji) - Ehat(0.3)@(Ji-np.eye(8)))
    print(f"eps {eps_in}: dim {r}, Rest X+EY {np.round(errs,3)}; ev 2(1+J)^-1 T {np.round(np.sort_complex(ev),3)}; ev T Mc {np.round(np.sort_complex(np.linalg.eigvals(T(0.3)@Mc)),3)}")
print("--- zwei E: M = X + E Y + E Z E")
for eps_in in (-11+1.2j, 2.25, -2.3+0.2j):
    J = np.array(cb.transmission_map(n, cb.Medium(eps=eps_in), cb.Medium(eps=1.0)))
    A=0.5*(np.eye(8)+J); Bm=0.5*(np.eye(8)-J)
    T=lambda th: A + Ehat(th)@Bm
    th0=0.3; T0=T(th0); E0=Ehat(th0)
    cols=[(T0@Q[:,k].reshape(8,8)).ravel() for k in range(r)]+[(T0@E0@Q[:,k].reshape(8,8)).ravel() for k in range(r)]+[(T0@E0@Q[:,k].reshape(8,8)@E0).ravel() for k in range(r)]
    c=np.linalg.lstsq(np.array(cols).T, np.eye(8).ravel(), rcond=None)[0]
    X=sum(c[k]*Q[:,k].reshape(8,8) for k in range(r)); Y=sum(c[r+k]*Q[:,k].reshape(8,8) for k in range(r)); Z=sum(c[2*r+k]*Q[:,k].reshape(8,8) for k in range(r))
    errs=[np.linalg.norm(T(t)@(X+Ehat(t)@Y+Ehat(t)@Z@Ehat(t))-np.eye(8)) for t in (0.3,1.1,2.5)]
    print(f"eps {eps_in}: Rest X+EY+EZE {np.round(errs,4)}")
print("--- Spektren von T M")
I=np.eye(8)
for eps_in in (-11+1.2j, 2.25, -2.3+0.2j, -30+1j):
    J = np.array(cb.transmission_map(n, cb.Medium(eps=eps_in), cb.Medium(eps=1.0))); Ji=np.linalg.inv(J)
    E=Ehat(0.3); P=0.5*(I+E); Qm=0.5*(I-E)
    T=P+Qm@J
    cands={"lokal 2(1+J)^-1":2*np.linalg.inv(I+J), "P+(1-E)J^-1/2 (Mb)":P+Qm@Ji, "P+J^-1(1-E)/2 (Ma)":P+Ji@Qm,
           "Ma, lokal":(P+Ji@Qm)@(2*np.linalg.inv(I+J)) , "(P+QJ^-1) inv local":2*np.linalg.inv(I+J)@(P+Qm@Ji)}
    print(f"eps {eps_in}:")
    for k,M in cands.items():
        ev=np.linalg.eigvals(T@M); print(f"   {k:22s} {np.round(np.sort_complex(ev),2)}")
