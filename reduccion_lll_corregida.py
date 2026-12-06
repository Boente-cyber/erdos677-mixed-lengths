#!/usr/bin/env python3
"""Reduccion LLL correcta para el Teorema B (adoptada de la revision independiente v2, revision_v2/v5).
Uso: reduccion_lll_corregida.py salida [PREC] [START]
Revision v2: reduccion LLL rehecha con el lema correcto (de Weger; Smart, Lemma VI.?; Cohen 2.3.17):
para todo vector no nulo del reticulo, ||v||^2 >= min_i ||b_i*||^2 (Gram-Schmidt EXACTO en Q), y
el lema de reduccion solo se aplica si ese minimo supera Q+T^2; si no, se aumenta C (x10) y se repite.
Se toman de la version de alta precision (3000 bits) del codigo de Sage SOLO: la base usada, c2, c5,
la cota inicial 10^b, los logaritmos elipticos |psi_i| y w1 (es decir, se acepta la cota inicial de
Sage basada en formas lineales de logaritmos elipticos; no se audita).
Torsion: si P = sum n_i P_i + T, con g = exponente de E(Q)_tors, g*psi(P) = sum (g n_i) psi_i (mod w1),
asi que se aplica el lema a la forma homogenea con |x_i|<=gH y |Lambda|<=g c5 exp(-c2 N^2/2).
|x_0| <= (sum |x_i| |psi_i| + |Lambda|)/w1 se acota explicitamente (no se supone |psi_i|<=w1/2).
Tras la reduccion se enumeran EXACTAMENTE en Q todos los sum n_i P_i + T con |n_i| <= H_final."""
import sys, io, contextlib, inspect, textwrap
from sage.all import EllipticCurve, ZZ, QQ, RealField, ComplexField, PolynomialRing, matrix, identity_matrix, ceil, sqrt, log, exp
import sage.schemes.elliptic_curves.ell_rational_field as erf
PREC = int(sys.argv[2]) if len(sys.argv) > 2 else 3000; RF = RealField(PREC)
START = int(sys.argv[3]) if len(sys.argv) > 3 else 0
CONST = __import__('json').load(open(sys.argv[4])) if len(sys.argv) > 4 else None   # constantes propias (cota_inicial/constantes_propias.json)   # exponente decimal minimo de la cota inicial (prueba de robustez)
src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       (".elliptic_logarithm()", f".elliptic_logarithm(precision={PREC})"),
       ("period_lattice().basis()", f"period_lattice().basis(prec={PREC})"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PREC})"),
       (".height()", f".height(precision={PREC})"),
       ("x_bound = (ht_diff_bnd+max_eig*H_q**2).exp()", "x_bound = (R(ht_diff_bnd)+max_eig*H_q**2).exp()"),
       ("H_q = R(10)**bound", "H_q = R(10)**bound; _DBG.update(bound=bound, c2=c2, c5=c5, logs=list(mw_base_log), w1=w1, base=list(mw_base))"),
       ("b2_12 = b2/12", "b2_12 = b2/12; _DBG['H']=H_q")]
for a, b in rep:
    assert a in src, a
    src = src.replace(a, b)
src = src.replace("def integral_points(", "def integral_points_hp(", 1)
ns = dict(erf.__dict__); ns["R"] = RF; ns["C"] = ComplexField(PREC); ns["_DBG"] = {}
exec(compile(src, "integral_points_hp", "exec"), ns)
ip_hp = ns["integral_points_hp"]; DBG = ns["_DBG"]

def reduce_once(H, r, g, logs, w1, c2, c5):
    X0 = g*H; n = r+1
    X00 = ((r*X0*max(logs)) / w1).floor() + 1            # cota de |x_0|
    T = RF(r*X0 + X00 + 1) / 2                           # |error de redondeo| <= (sum|x_i|+|x_0|)/2
    Q = r*X0**2
    k = 0
    while True:
        Cc = ZZ(10)**(k) * ZZ(X0)**n * 10
        Mx = identity_matrix(ZZ, n)
        for i in range(r): Mx[i, r] = (Cc*logs[i]).round()
        Mx[r, r] = (Cc*w1).round()
        L = Mx.LLL()
        G, _ = L.change_ring(QQ).gram_schmidt()
        d2 = min(G.row(i)*G.row(i) for i in range(n))     # cota inferior exacta de d(L,0)^2
        if d2 > Q + T**2: break
        k += 1
    low = (RF(d2 - Q).sqrt() - T) / Cc
    Hn = (2/c2 * (g*c5/low).log()).sqrt().floor()
    return max(Hn, ZZ(0)), k

Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(("(3,2)", f"D={D}", Rx(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6): casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(("(4,3)", f"D={D4},D'={D3}", Rx(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120): casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))

def exact_enum(E, base, H):
    T = E.torsion_points(); xs = set(); r = len(base)
    mults = [[k*P for k in range(-H, H+1)] for P in base]
    def rec(i, S):
        if i == r:
            for t in T:
                Qp = S + t
                if not Qp.is_zero() and Qp[0].is_integral(): xs.add(ZZ(Qp[0]))
            return
        for Pk in mults[i]: rec(i+1, S + Pk)
    rec(0, E(0)); return xs

out = []
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*Cc, A*A*E0])
    DBG.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        pts = ip_hp(E, mw_base=E.gens(proof=True), both_signs=False, verbose=True)
    sage_x = {ZZ(P[0]) for P in pts}
    r = len(DBG['base']); g = E.torsion_subgroup().exponent() if E.torsion_order() > 1 else 1
    logs = [RF(t) for t in DBG['logs']]; w1 = RF(DBG['w1'])
    H = (ZZ(10)**START if CONST else max(ZZ(10)**DBG['bound'], ZZ(10)**START)); hist = [H]; ks = []
    while True:
        if CONST:
            cc = CONST[f"{par} {dd}"]
            c2u = RF(cc['lam']) - RF('1e-6')                       # lambda* certificada (redondeo a la baja)
            c5u = RF(2).sqrt() * (RF(cc['U']) + RF('1e-6')).exp().sqrt()  # sqrt(2) e^{U/2} (redondeo al alza)
        else:
            c2u, c5u = RF(DBG['c2']), RF(DBG['c5'])
        Hn, k = reduce_once(H, r, g, logs, w1, c2u, c5u)
        ks.append(k); hist.append(Hn)
        if Hn >= H or Hn <= 1 or RF(Hn)/RF(H) > 0.95: H = min(H, Hn); break
        H = Hn
    ratio = max(l/w1 for l in logs)
    ex = exact_enum(E, DBG['base'], H)
    nuevos = sorted(ex - sage_x)
    out.append(f"{par} {dd}: rango={r} g={g} max|psi_i|/w1={float(ratio):.3f} cotas={hist} (aumentos de C: {ks}); H Sage-3000b={DBG['H']}; "
               f"H corregida={H}; enumeracion exacta con H corregida: {len(ex)} x, nuevos respecto a Sage: {nuevos}")
    print(out[-1], flush=True)
open(sys.argv[1], "w").write("\n".join(out) + "\n")
