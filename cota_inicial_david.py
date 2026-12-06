#!/usr/bin/env python3
r"""Cota inicial N0 para los puntos enteros de las 20 curvas del Teorema B, SIN las constantes
c2, c5, c10 de Sage. Ingredientes:
  * Silverman, Math. Comp. 55 (1990) 723-743, Theorem 1.1 (p. 725): para un modelo de Weierstrass
    con coeficientes enteros,  -h(j)/24 - mu(E) - 0.973 <= hS(P) - h(x(P))/2 <= mu(E) + 1.07,
    mu(E) = h(Delta)/12 + h_oo(j)/12 + h_oo(b2/12)/2 + log(2*)/2,  2* = 2 si b2 != 0, 1 si b2 = 0,
    con hS = altura canonica de Silverman = (1/2)*hhat, donde hhat(P) = lim h(x(2^n P))/4^n
    (normalizacion de Sage/PARI, comprobada numericamente abajo).
  * David, Mem. SMF 62 (1995), Theoreme 2.1, en la forma transcrita por Julsgaard
    (julsgaard-erdos677.tex, "David's lower bound"), con D = 1, k = r+1, E = e.
Toda la aritmetica numerica es de intervalos (RealIntervalField, 1000 bits); las alturas de los
multiplos 2^n Q se calculan con aritmetica racional exacta.
Uso: cota_inicial_david.py [salida]"""
import sys, io, contextlib, inspect, textwrap
from sage.all import (EllipticCurve, ZZ, QQ, RealField, RealIntervalField, ComplexField, PolynomialRing,
                      matrix, identity_matrix, oo, gcd, lcm, sqrt, floor, ceil, prod)
import sage.schemes.elliptic_curves.ell_rational_field as erf

PREC = 1000
RIF = RealIntervalField(PREC)
OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)

# ---------------------------------------------------------------- base usada por la reduccion
# Misma parcheo que reduccion_lll_corregida.py (3000 bits), pero detenido justo despues del
# preprocesado y de la reduccion LLL de la base: devuelve la base de E(Q) cap E^0(R) realmente usada.
PB = 3000; RB = RealField(PB)
src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PB})"),
       ("mw_base, U = self.lll_reduce(mw_base,M)", "mw_base, U = self.lll_reduce(mw_base,M); raise _Stop(mw_base)")]
for a, b in rep:
    assert a in src, a
    src = src.replace(a, b)
src = src.replace("def integral_points(", "def base_usada(", 1)
class _Stop(Exception): pass
ns = dict(erf.__dict__); ns["R"] = RB; ns["C"] = ComplexField(PB); ns["_Stop"] = _Stop
exec(compile(src, "base_usada", "exec"), ns)
def base_usada(E, gens):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ns["base_usada"](E, mw_base=gens)
    except _Stop as s:
        return list(s.args[0])
    raise RuntimeError("no se alcanzo la base")

# ---------------------------------------------------------------- curvas (identicas a reduccion_lll_corregida.py)
Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(("(3,2)", f"D={D}", Rx(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6): casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(("(4,3)", f"D={D4},D'={D3}", Rx(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120): casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))

# ---------------------------------------------------------------- utilidades
def hQ(q):
    """altura de Weil absoluta de un racional, como intervalo"""
    q = QQ(q)
    return RIF(max(abs(q.numerator()), abs(q.denominator()))).log()
def hproj(v):
    """altura de (v0:v1:...) con v_i racionales, v no nulo"""
    d = lcm([QQ(t).denominator() for t in v]); w = [ZZ(QQ(t)*d) for t in v]
    g = gcd(w); return RIF(max(abs(t) for t in w) // g).log()
def hoo(q):
    return RIF(max(abs(QQ(q)), 1)).log()
def on_E0_exact(E, P):
    # P = (xi, eta) real; E^0(R) = {xi >= e1} u {O}, e1 = mayor raiz real de f.
    if P.is_zero(): return True
    a = E.a_invariants(); RQ = PolynomialRing(QQ, 't'); t = RQ.gen()
    f = t**3 + a[1]*t**2 + a[3]*t + a[4]
    g = f(t + P[0])                      # raices de f mayores que xi(P)  <->  raices de g en (0, oo)
    return _no_roots_above(g)
def _no_roots_above(g):
    # numero de raices reales de g en (0, +oo) por Sturm (exacto)
    RQ = g.parent(); seq = [g, g.derivative()]
    while seq[-1] != 0 and seq[-1].degree() > 0:
        r = -(seq[-2] % seq[-1]); seq.append(r)
    seq = [s for s in seq if s != 0]
    def var(vals):
        vals = [v for v in vals if v != 0]; return sum(1 for i in range(len(vals)-1) if (vals[i] > 0) != (vals[i+1] > 0))
    at0 = var([s(0) for s in seq]); atinf = var([s.leading_coefficient() for s in seq])
    # raices en (0, oo); g(0) = f(xi) = eta^2 >= 0; si g(0)=0 (punto de 2-torsion) la raiz 0 no cuenta
    return at0 - atinf == 0

def hhat_interval(E, Q, n, Lc, Uc):
    """hhat(Q) en [ (h(2^n Q)+Lc)/4^n , (h(2^n Q)+Uc)/4^n ],  Lc <= hhat - h <= Uc (Silverman, en normalizacion de Sage)."""
    R = Q
    for _ in range(n): R = 2*R
    hx = hQ(R[0]); f = RIF(4)**n
    return RIF((hx + Lc).lower(), (hx + Uc).upper()) / f, hx / f

def j_tau0_c0():
    """c0 >= sum_{m>=0} c(m) q0^m, q0 = exp(-pi*sqrt(3)), j = 1/q + sum c(m) q^m (c(m) >= 0)."""
    q = (-RIF.pi()*RIF(3).sqrt()).exp(); Mt = 200
    s = RIF(0)
    for m in range(1, Mt+1): s += sum(dv**3 for dv in ZZ(m).divisors()) * q**m
    tail = RIF(Mt+1)**4 * q**(Mt+1) / (1 - RIF(2)*q)          # sum_{m>Mt} m^4 q^m, cota holgada
    E4 = 1 + 240*RIF(s.lower(), (s + tail).upper())
    P = RIF(1)
    for m in range(1, Mt+1): P *= (1 - q**m)**(-24)
    Pt = (24 * q**(Mt+1) / (1 - q)**2).exp()
    invD = RIF(P.lower(), (P*Pt).upper()) / q
    j0 = E4**3 * invD
    return j0, j0 - 1/q, q

def C_david(k):
    return RIF('2.9') * RIF(10)**(6*k+6) * RIF(4)**(2*k*k) * RIF(k+1)**(2*k*k + 9*k + RIF('12.3'))

def lam_min_cert(Mint):
    """cota inferior racional lam* con  M - lam* I  semidefinida positiva para toda M en la caja Mint"""
    r = Mint.nrows()
    Mmid = matrix(QQ, r, r, lambda i, j: QQ(Mint[i, j].center().exact_rational()))
    rad = sum((Mint[i, j].absolute_diameter()/2 + abs(Mint[i, j].center().exact_rational() - Mmid[i, j]))**2
              for i in range(r) for j in range(r)).sqrt()
    rho = QQ(RIF(rad).upper().exact_rational())               # >= norma de Frobenius de M - Mmid
    lam_num = min(Mmid.change_ring(RealField(200)).charpoly().roots(multiplicities=False))
    for frac in (QQ(99)/100, QQ(9)/10, QQ(1)/2, QQ(1)/10):
        lam = QQ(floor(lam_num * frac * 10**8)) / 10**8 - rho
        if lam <= 0: continue
        A = Mmid - (lam + rho) * identity_matrix(QQ, r)
        if all(A[:i, :i].det() > 0 for i in range(1, r+1)):
            return lam, rho, lam_num
    return None, rho, lam_num

j0, c0, q0 = j_tau0_c0()
say(f"q0 = exp(-pi*sqrt3) en {q0.str(style='brackets', no_sci=False)[:40]}...; j(i*sqrt(3)/2) < {RealField(53)(j0.upper())}; c0 = j(i*sqrt3/2) - 1/q0 < {RealField(53)(c0.upper())}")
e_ = RIF(1).exp()
res = []
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    a2, a4, a6 = B, A*Cc, A*A*E0
    E = EllipticCurve([0, a2, 0, a4, a6])
    say(f"\n=== {par} {dd}: modelo [a2,a4,a6] = [{a2},{a4},{a6}]  (eta^2 = xi^3 + a2 xi^2 + a4 xi + a6)")
    gens = E.gens(proof=True)
    base = base_usada(E, gens)
    r = len(base); T = E.torsion_points(); tors = E.torsion_subgroup()
    g = tors.exponent() if len(T) > 1 else 1
    say(f"  r = {r}, |T| = {len(T)}, g = {g}; generadores {[tuple(P.xy()) for P in gens]}; base usada {[tuple(P.xy()) for P in base]}")
    # --- comprobacion exacta: base subset E^0, y <base> + T0 = E(Q) cap E^0(R)
    assert all(on_E0_exact(E, P) for P in base)
    assert all(on_E0_exact(E, P) == P.is_on_identity_component() for P in list(base) + list(gens) + list(T))  # control cruzado con Sage
    T0 = [t for t in T if on_E0_exact(E, t)]
    eidx = 1 if (all(on_E0_exact(E, P) for P in gens) and len(T0) == len(T)) else 2
    Hg = E.height_pairing_matrix(gens, precision=300); Hbg = matrix(RealField(300), r, r, lambda i, k: (E.height_pairing_matrix([base[i], gens[k]], precision=300)[0, 1]))
    Cm = (Hbg * Hg.inverse()).apply_map(lambda z: ZZ(z.round()))
    for i in range(r):
        D_ = base[i] - sum((Cm[i, k]*gens[k] for k in range(r)), E(0))
        assert D_ in T, "coordenadas de la base no verificadas"
    iota = abs(Cm.det())
    assert iota * (len(T) // len(T0)) == eidx, (iota, len(T), len(T0), eidx)
    say(f"  comprobado exactamente: base en E^0(R); base = C*gens + torsion con |det C| = {iota}; [E(Q):E(Q)∩E^0] = {eidx}; |T∩E^0| = {len(T0)}  =>  E(Q)∩E^0(R) = <base> + (T∩E^0)")
    # --- Silverman (normalizacion de Sage: hhat = 2 hS)
    Delta = E.discriminant(); j = E.j_invariant(); b2 = E.b2()
    twostar = 2 if b2 != 0 else 1
    mu = hQ(Delta)/12 + hoo(j)/12 + hoo(QQ(b2)/12)/2 + RIF(twostar).log()/2
    Uc = 2*(mu + RIF('1.07'))                         # hhat - h(xi) <= Uc
    Lc = 2*(-hQ(j)/24 - mu - RIF('0.973'))            # hhat - h(xi) >= Lc
    say(f"  Silverman: mu(E) <= {RealField(53)(mu.upper())};  {RealField(53)(Lc.lower())} <= hhat - h(xi) <= {RealField(53)(Uc.upper())}")
    # --- matriz de alturas certificada
    pts = {}
    for i in range(r):
        pts[(i, i)] = base[i]
        for k in range(i+1, r): pts[(i, k)] = base[i] + base[k]
    for n in (8, 10, 12):
        hh = {key: hhat_interval(E, Q, n, Lc, Uc)[0] for key, Q in pts.items()}
        Mint = matrix(RIF, r, r)
        for i in range(r):
            Mint[i, i] = hh[(i, i)]
            for k in range(i+1, r):
                Mint[i, k] = Mint[k, i] = (hh[(i, k)] - hh[(i, i)] - hh[(k, k)]) / 2
        lam, rho, lam_num = lam_min_cert(Mint)
        if lam is not None: break
    assert lam is not None
    Msage = E.height_pairing_matrix(base, precision=PREC)
    ok = all(Mint[i, k].contains_exact(Msage[i, k]) if hasattr(Mint[i, k], 'contains_exact') else (Mint[i, k].lower() <= Msage[i, k] <= Mint[i, k].upper()) for i in range(r) for k in range(r))
    say(f"  matriz de alturas: n = {n} duplicaciones, radio Frobenius <= {float(rho):.3e}; lambda_min(centro) = {float(lam_num):.6f}; "
        f"cota certificada lambda* = {float(lam):.6f}; la matriz de Sage (1000 bits) cae en la caja: {ok}")
    # comprobacion de normalizacion con multiplos: h(xi(mP))/m^2 -> P.height()
    P1 = base[0]; hs = P1.height(precision=PREC)
    seq = []
    for m in (1, 2, 4, 8, 16, 32):
        Q = m*P1; seq.append(float(hQ(Q[0]).center()/m**2))
    say(f"  normalizacion: h(xi(mP1))/m^2, m=1..32: {[round(s, 6) for s in seq]}  vs  P1.height() = {float(hs):.6f}; "
        f"hhat(3P1)/hhat(P1) = {float((3*P1).height(precision=PREC)/hs):.6f}")
    # --- cota superior para psi y umbral X1
    X1 = 2*(abs(a2) + abs(a4) + abs(a6)) + 1
    # f(t) >= t^3/2 para t >= X1 >= 1  =>  |u(P)| = int_xi^oo dt/(2 sqrt f) <= sqrt(2) xi^{-1/2}
    Nsmall_sq = (RIF(X1).log() + Uc) / RIF(lam)
    Nsmall = floor(Nsmall_sq.upper().sqrt())
    # --- David
    g2 = E.c4()/12; g3 = E.c6()/216
    RQ = PolynomialRing(QQ, 'X'); X = RQ.gen()
    assert 4*((X - QQ(a2)/3)**3 + a2*(X - QQ(a2)/3)**2 + a4*(X - QQ(a2)/3) + a6) == 4*X**3 - g2*X - g3
    hD = RIF(max(RIF(1).upper(), hproj([1, g2, g3]).upper(), hQ(j).upper()))
    absj = RIF(abs(j))
    Y = (absj + c0).log() / (2*RIF.pi())                       # Im tau <= Y
    Y = RIF(max(Y.upper(), (RIF(3).sqrt()/2).upper()))
    third = 3*RIF.pi() * 4*(RIF(1)/4 + Y**2) / (RIF(3).sqrt()/2)   # >= 3 pi |u_i|^2/(|w1|^2 Im tau), |u_i| <= w
    hgam = RIF(max((RIF(3)/2*Mint[i, i]).upper() for i in range(r)))
    logV = RIF(max(third.upper(), hgam.upper(), hD.upper()))
    k = r + 1
    Ck = C_david(k)
    L0 = RIF(max((e_*hD).upper(), logV.upper())) + (RIF(2*g*r)).log()
    const = Uc + 2*(RIF(2).sqrt()*g).log()
    def G(t):   # cota superior de lambda* N^2 si N = e^t >= 1 y xi > X1
        lB = L0 + t
        return const + 2*Ck*(lB + 1)*((lB).log() + hD + 1)**(k+1) * logV**k
    assert (L0.lower() > RIF(k+2).upper()/2)    # => G(t) e^{-2t} decreciente
    d = 1
    while not (RIF(lam) * RIF(10)**(2*d) > G(d*RIF(10).log())): d += 1
    # verificacion de que d es minimo con esa prueba (no se usa en la logica)
    say(f"  X1 = {X1}; puntos enteros de E^0 con xi <= X1 tienen N <= {Nsmall}")
    say(f"  David: k = {k}, h = {float(hD.upper()):.4f}, |j| = {float(absj.center()):.4e}, Im tau <= Y = {float(Y.upper()):.4f}, "
        f"3pi|u|^2/(|w1|^2 Im tau) <= {float(third.upper()):.3f}, (3/2) max hhat(P_i) <= {float(hgam.upper()):.4f}, log V = {float(logV.upper()):.3f}, "
        f"C = 10^{float(Ck.log10().upper()):.2f}, log B <= {float(L0.upper()):.3f} + log N")
    say(f"  RESULTADO: todo punto entero P = sum n_i P_i + T en E^0(R) tiene N = max|n_i| < N0 = 10^{d}  (y N0 > {Nsmall})")
    assert Nsmall < ZZ(10)**d and d < 300
    res.append((par, dd, r, g, float(lam), float(logV.upper()), d))

say("\nRESUMEN  (par, D, rango, g, lambda*, log V, exponente d con N < 10^d)")
for t in res: say(f"  {t[0]} {t[1]:12s} r={t[2]} g={t[3]} lambda*={t[4]:.6f} logV={t[5]:.2f}  N0=10^{t[6]}")
say(f"max d = {max(t[6] for t in res)} < 300: {max(t[6] for t in res) < 300}")
if len(sys.argv) > 1: open(sys.argv[1], "w").write("\n".join(OUT) + "\n")
