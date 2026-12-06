#!/usr/bin/env python3
r"""Revision adversarial de la cota inicial (cota_inicial_david.py / seccion_cota_inicial.tex).
Codigo propio (no importa el script revisado, salvo reproducir con el MISMO parche de Sage la base
usada por la reduccion, y comparar con la base que realmente obtiene reduccion_lll_corregida.py).
Comprueba:
  A. base usada por la cota == base usada por la reduccion (mismo parche de reduccion_lll_corregida.py)
  B. lambda* rehecho con 12 duplicaciones y constantes de Silverman PESIMISTAS (Lc-20, Uc+5)
  C. periodos reales: tau reducido, Im tau <= Y, |u_i| <= omega/2, termino 3pi|u|^2/(|w1|^2 Im tau) <= Theta
  D. cota superior |u(P)| <= sqrt2 xi^{-1/2} contra integracion numerica en puntos enteros grandes
  E. puntos enteros conocidos: coeficientes n_i y N, contra N_small
  F. desigualdad final con variantes adversariales (h alternativo, constante de Stroeker-Tzanakis 1994,
     C multiplicada por factores) y margen: mayor log10(factor sobre C) con d <= 300
  G. constantes c2, c5 de Sage usadas por la reduccion frente a lambda*, sqrt2 e^{U/2}
Uso: sage -python revision_cota.py salida.txt"""
import sys, io, contextlib, inspect, textwrap
from sage.all import (EllipticCurve, ZZ, QQ, RealField, RealIntervalField, ComplexField, PolynomialRing,
                      matrix, identity_matrix, gcd, lcm, floor, ceil, sqrt, log, pi, exp, numerical_integral)
import sage.schemes.elliptic_curves.ell_rational_field as erf

RIF = RealIntervalField(600); RF = RealField(200)
OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ---------- A. parche identico al de reduccion_lll_corregida.py, detenido tras guardar _DBG
PB = 3000; RB = RealField(PB)
src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       (".elliptic_logarithm()", f".elliptic_logarithm(precision={PB})"),
       ("period_lattice().basis()", f"period_lattice().basis(prec={PB})"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PB})"),
       (".height()", f".height(precision={PB})"),
       ("H_q = R(10)**bound", "H_q = R(10)**bound; _DBG.update(bound=bound, c2=c2, c5=c5, logs=list(mw_base_log), w1=w1, base=list(mw_base)); raise _Stop()")]
for a, b in rep:
    assert a in src, a
    src = src.replace(a, b)
src = src.replace("def integral_points(", "def ip_red(", 1)
class _Stop(Exception): pass
ns = dict(erf.__dict__); ns["R"] = RB; ns["C"] = ComplexField(PB); ns["_DBG"] = {}; ns["_Stop"] = _Stop
exec(compile(src, "ip_red", "exec"), ns)
def datos_reduccion(E):
    ns["_DBG"].clear()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ns["ip_red"](E, mw_base=E.gens(proof=True), both_signs=False, verbose=True)
    except _Stop:
        return dict(ns["_DBG"])
    raise RuntimeError

# base del script revisado (su parche, copiado literalmente)
src2 = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
for a, b in [("(mu + 2.14)", "(mu + R('2.14'))"),
             ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PB})"),
             ("mw_base, U = self.lll_reduce(mw_base,M)", "mw_base, U = self.lll_reduce(mw_base,M); raise _Stop2(mw_base)")]:
    src2 = src2.replace(a, b)
src2 = src2.replace("def integral_points(", "def base_usada(", 1)
class _Stop2(Exception): pass
ns2 = dict(erf.__dict__); ns2["R"] = RB; ns2["C"] = ComplexField(PB); ns2["_Stop2"] = _Stop2
exec(compile(src2, "base_usada", "exec"), ns2)
def base_cota(E):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ns2["base_usada"](E, mw_base=E.gens(proof=True))
    except _Stop2 as s:
        return list(s.args[0])

# ---------- curvas
Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(("(3,2)", f"D={D}", Rx(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6): casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(("(4,3)", f"D={D4},D'={D3}", Rx(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120): casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))

def hQ(q):
    q = QQ(q); return RIF(max(abs(q.numerator()), abs(q.denominator()), 1)).log()
def hproj(v):
    d = lcm([QQ(t).denominator() for t in v]); w = [ZZ(QQ(t)*d) for t in v]
    return RIF(max(abs(t) for t in w) // gcd(w)).log()
def hoo(q): return RIF(max(abs(QQ(q)), 1)).log()

def C_julsgaard(k):   # forma publicada citada por Julsgaard (= Smart, Tzanakis)
    return RIF('2.9') * RIF(10)**(6*k+6) * RIF(4)**(2*k*k) * RIF(k+1)**(2*k*k + 9*k + RIF('12.3'))
def C_ST94(k):        # Stroeker-Tzanakis 1994 (preprint de David), con r = k-1: 2e7r+15 (sqrt2 e)^{2(r+1)^2}(r+2)^{4r^2+18r+14}
    r = k-1; e = RIF(1).exp()
    return 2*RIF(10)**(7*r+15) * (RIF(2).sqrt()*e)**(2*(r+1)**2) * RIF(r+2)**(4*r*r+18*r+14)

def dmin(lam, U, g, r, hh, logV, Ck, extra=RIF(0)):
    """menor d con lam*10^{2d} > G(d log 10); comprueba la hipotesis de monotonia. extra = log10 de factor sobre C"""
    k = r+1; e = RIF(1).exp()
    L0 = RIF(max((e*hh).upper(), logV.upper())) + RIF(2*g*r).log()
    assert L0.lower() > RIF(k+2).upper()/2
    C = Ck * RIF(10)**extra
    def G(t):
        lB = L0 + t
        return U + 2*(RIF(2).sqrt()*g).log() + 2*C*(lB+1)*(lB.log()+hh+1)**(k+1)*logV**k
    d = 1
    while not (RIF(lam)*RIF(10)**(2*d) > G(d*RIF(10).log())): d += 1
    return d

def margen(lam, U, g, r, hh, logV, Ck):
    """mayor x (entero) tal que con C*10^x aun d <= 300"""
    lo, hi = 0, 2000
    while hi - lo > 1:
        mid = (lo+hi)//2
        if dmin(lam, U, g, r, hh, logV, Ck, RIF(mid)) <= 300: lo = mid
        else: hi = mid
    return lo

from sage.all import elliptic_j, CC, ComplexField as CF
_q0 = RealField(300)(-pi*sqrt(3)).exp()
_c0 = elliptic_j(CF(300)(0, sqrt(3)/2)).real() - 1/_q0
say(f"c0 = j(i sqrt3/2) - 1/q0 = {float(_c0):.6f} (independiente, elliptic_j de Sage) < 2079: {_c0 < 2079}")
res = []
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    a2, a4, a6 = B, A*Cc, A*A*E0
    E = EllipticCurve([0, a2, 0, a4, a6])
    say(f"\n=== {par} {dd}  [a2,a4,a6]=[{a2},{a4},{a6}]")
    # A
    DB = datos_reduccion(E); base = list(DB['base']); bc = base_cota(E)
    sameA = (bc == base)
    r = len(base); T = E.torsion_points(); g = E.torsion_subgroup().exponent() if len(T) > 1 else 1
    say(f"  A. base de la cota == base de la reduccion: {sameA}  {[tuple(P.xy()) for P in base]}")
    assert sameA
    assert all(P.is_on_identity_component() for P in base)
    # B. Silverman (Sage norm.) y lambda* pesimista
    Delta = E.discriminant(); j = E.j_invariant(); b2 = E.b2()
    mu = hQ(Delta)/12 + hoo(j)/12 + hoo(QQ(b2)/12)/2 + RIF(2 if b2 != 0 else 1).log()/2
    U = 2*(mu + RIF('1.07')); L = 2*(-hQ(j)/24 - mu - RIF('0.973'))
    Up, Lp = U + 5, L - 20 - hQ(j)        # pesimistas (cubre p.ej. una lectura -h(j)/2 en la cota inferior)
    n = 12
    def hh_int(Q):
        R_ = Q
        for _ in range(n): R_ = 2*R_
        hx = hQ(R_[0]); return RIF((hx + Lp).lower(), (hx + Up).upper()) / RIF(4)**n
    Mi = matrix(RIF, r, r)
    for i in range(r):
        Mi[i, i] = hh_int(base[i])
    for i in range(r):
        for k_ in range(i+1, r):
            Mi[i, k_] = Mi[k_, i] = (hh_int(base[i]+base[k_]) - Mi[i, i] - Mi[k_, k_]) / 2
    M0 = matrix(QQ, r, r, lambda i, k_: Mi[i, k_].center().exact_rational())
    rho = QQ(RIF(sum((Mi[i, k_].absolute_diameter()/2 + abs(Mi[i, k_].center().exact_rational() - M0[i, k_]))**2
                     for i in range(r) for k_ in range(r))).sqrt().upper().exact_rational())
    lamnum = min(M0.change_ring(RF).charpoly().roots(multiplicities=False))
    lam = QQ(floor(lamnum*QQ(0.995)*10**8))/10**8 - rho
    Amat = M0 - (lam + rho)*identity_matrix(QQ, r)
    # Cholesky/LDL exacta: todos los pivotes > 0
    piv_ok = all(Amat[:i, :i].det() > 0 for i in range(1, r+1))
    assert piv_ok and lam > 0
    Msage = E.height_pairing_matrix(base, precision=600)
    inbox = all(Mi[i, k_].lower() <= Msage[i, k_] <= Mi[i, k_].upper() for i in range(r) for k_ in range(r))
    say(f"  B. lambda* pesimista (n=12, Lc-20-h(j), Uc+5) = {float(lam):.6f} (lambda_min numerico {float(lamnum):.6f}); rho={float(rho):.2e}; Sage en caja: {inbox}")
    # C. periodos
    Lat = E.period_lattice()
    w1, w2 = Lat.basis(prec=300)            # w1 real
    om = abs(RF(w1.real())) if abs(w1.imag()) < 1e-50 else None
    assert om is not None
    # reduccion propia de la base (algoritmo de Gauss/Lagrange para reticulos en C)
    W1, W2 = w1, w2
    if (W2/W1).imag() < 0: W2 = -W2
    while True:
        if abs(W2) < abs(W1): W1, W2 = W2, -W1
        m = ((W2/W1).real()).round(); W2 = W2 - m*W1
        if abs(W2) >= abs(W1): break
    tau = W2/W1
    # llevar tau al dominio fundamental (reduced_basis ya da |tau|>=1, |Re|<=1/2)
    assert abs(tau.real()) <= 0.5 + 1e-30 and abs(tau) >= 1 - 1e-30, tau
    absW1 = abs(W1)
    Y = RIF(abs(j) + 2079).log()/(2*RIF.pi())
    us = [abs(RF(P.elliptic_logarithm(precision=300).real())) for P in base]
    us_c = [min(u % om, om - (u % om)) for u in us]
    third_true = max(3*RF(pi)*u**2/(absW1**2*tau.imag()) for u in us_c + [om])
    Theta = 12*RIF.pi()*(RIF(1)/4 + Y**2)/(RIF(3).sqrt()/2)
    say(f"  C. omega={float(om):.6f}, |w1|={float(absW1):.6f}, tau={complex(tau)}, Im tau={float(tau.imag()):.4f} <= Y={float(Y.upper()):.4f}: {tau.imag() <= Y.upper()}; "
        f"max_i |u_i|/omega={float(max(us_c)/om):.4f}; tercer termino real max={float(third_true):.3f} <= Theta={float(Theta.upper()):.3f}: {third_true <= Theta.upper()}")
    assert tau.imag() <= Y.upper() and third_true <= Theta.upper() and max(us_c) <= om/2
    # D. cota |u(P)| <= sqrt2 xi^{-1/2} para xi > X1, numerica, y E: puntos conocidos
    X1 = 2*(abs(a2)+abs(a4)+abs(a6)) + 1
    pts = E.integral_points(both_signs=False)
    Hb = E.height_pairing_matrix(base, precision=300); Hbi = Hb.inverse()
    Ns = []; worstD = 0
    for P in pts:
        if not P.is_on_identity_component(): continue
        v = matrix(RealField(300), 1, r, [E.height_pairing_matrix([P, Q], precision=300)[0, 1] for Q in base]) * Hbi
        nn = [ZZ(t.round()) for t in v.list()]
        Q = P - sum((nn[i]*base[i] for i in range(r)), E(0))
        assert Q in T, ("coeficientes", P)
        N = max(abs(t) for t in nn); Ns.append((ZZ(P[0]), N))
        if P[0] > X1:
            uP = abs(RF(P.elliptic_logarithm(precision=300).real())); uP = min(uP % om, om - uP % om)
            ratio = uP / (RF(2).sqrt()*RF(P[0])**(-0.5)); worstD = max(worstD, ratio)
    Nsmall = floor(((RIF(X1).log() + U)/RIF(lam)).sqrt().upper())
    maxN_small = max([N for (xi, N) in Ns if xi <= X1] + [0])
    say(f"  D/E. X1={X1}; {len(Ns)} puntos enteros en E^0; max N con xi<=X1: {maxN_small} <= N_small={Nsmall}: {maxN_small <= Nsmall}; "
        f"max N total: {max(N for _, N in Ns)}; max |u|/(sqrt2 xi^-1/2) en xi>X1: {float(worstD):.3e}")
    assert maxN_small <= Nsmall and worstD <= 1
    # F. desigualdad final y variantes
    g2 = E.c4()/12; g3 = E.c6()/216
    h_std = RIF(max(1, hproj([1, g2, g3]).upper(), hQ(j).upper()))
    h_alt = RIF(max(1, hproj([1, g2, g3, j]).upper()))                     # lectura h(1:g2:g3:j)
    h_sum = RIF(max(1, (hproj([1, g2, g3]) + hQ(j)).upper()))             # cota de esa lectura
    hgam = max((3*Mi[i, i]).upper() for i in range(r))                  # ĥ_D <= 3 ĥ_Sage (factor 2 de holgura)
    logV = RIF(max(Theta.upper(), hgam, h_sum.upper()))
    k = r+1
    d0 = dmin(lam, U, g, r, h_std, RIF(max(Theta.upper(), hgam, h_std.upper())), C_julsgaard(k))
    d1 = dmin(lam, Up, g, r, h_sum, logV, C_julsgaard(k))
    d2 = dmin(lam, Up, g, r, h_sum, logV, C_ST94(k))
    m1 = margen(lam, Up, g, r, h_sum, logV, C_julsgaard(k))
    say(f"  F. h={float(h_std.upper()):.3f}, h(1:g2:g3:j)={float(h_alt.upper()):.3f}, h(1:g2:g3)+h(j)={float(h_sum.upper()):.3f}; "
        f"d (enunciado) = {d0}; d (h_sum, U+5, hD<=3hhat) = {d1}; d (idem con C de Stroeker-Tzanakis 94, 10^{float(C_ST94(k).log10().upper()):.1f} vs 10^{float(C_julsgaard(k).log10().upper()):.1f}) = {d2}; "
        f"C puede multiplicarse por 10^{m1} y aun d<=300")
    # G. c2, c5 de Sage usadas por la reduccion
    c2 = RF(DB['c2']); c5 = RF(DB['c5'])
    our5 = (RIF(2).sqrt()*(U/2).exp()).upper()
    say(f"  G. reduccion: c2_Sage={float(c2):.6f} vs lambda* certificado {float(lam):.6f} (c2 >= lambda*: {c2 >= lam}); "
        f"c5_Sage={float(c5):.4e} vs sqrt2 e^(U/2)={float(our5):.4e} (c5_Sage >= nuestra: {c5 >= our5}); cota inicial de Sage 10^{DB['bound']}")
    res.append((par, dd, r, float(lam), d0, d1, d2, m1, maxN_small, Nsmall, sameA, bool(c5 >= our5)))

say("\nRESUMEN: par D r lambda* d_enunciado d_pesimista d_ST94 margen_log10C maxN(xi<=X1) Nsmall base_igual c5Sage>=nuestra")
for t in res: say("  " + " ".join(str(z) for z in t))
say(f"max d_enunciado={max(t[4] for t in res)}, max d_pesimista={max(t[5] for t in res)}, max d_ST94={max(t[6] for t in res)}, min margen log10 C = {min(t[7] for t in res)}")
if len(sys.argv) > 1: open(sys.argv[1], "w").write("\n".join(OUT) + "\n")
