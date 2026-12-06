#!/usr/bin/env python3
"""Revision v2 (punto 2). Copia propia del parche de alta precision, con:
  * ademas R=RealField(PREC), tambien C=ComplexField(PREC) (raices complejas e1,e2 si disc<0);
  * se exportan la base de MW realmente usada (tras point_preprocessing y lll_reduce), la cota
    final H, e1,e2,e3 y los intervalos de busqueda directa;
  * se compara x1=ceil(2 max|e_i| - b2/12) y los extremos de los intervalos a 53 bits y a PREC bits;
  * se ENUMERAN DE FORMA EXACTA (aritmetica en Q, sin reales) todos los sum n_i P_i + T con |n_i|<=H en
    la base usada, y se comparan las x enteras con las de Sage (que para rango>=2 o H>10 enumera en
    coma flotante con prec = 2 log2(x_bound) bits).
Uso: sage-python v3_... PREC salida"""
import sys, io, contextlib, inspect, textwrap, itertools
from sage.all import EllipticCurve, ZZ, QQ, RealField, ComplexField, PolynomialRing
import sage.schemes.elliptic_curves.ell_rational_field as erf
PREC = int(sys.argv[1])
src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       (".elliptic_logarithm()", f".elliptic_logarithm(precision={PREC})"),
       ("period_lattice().basis()", f"period_lattice().basis(prec={PREC})"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PREC})"),
       (".height()", f".height(precision={PREC})"),
       ("x_bound = (ht_diff_bnd+max_eig*H_q**2).exp()", "x_bound = (R(ht_diff_bnd)+max_eig*H_q**2).exp()"),
       ("M = U.transpose()*M*U", "M = U.transpose()*M*U; _DBG['base'] = list(mw_base)"),
       ("b2_12 = b2/12", "b2_12 = b2/12; _DBG.update(H=H_q, e=(e1,e2,e3), b2=b2, disc=disc)"),
       ("x_int_points3 = integral_points_with_bounded_mw_coeffs(", "_DBG['xb']=x_bound; x_int_points3 = integral_points_with_bounded_mw_coeffs("),
       ]
for a, b in rep:
    assert a in src, a
    src = src.replace(a, b)
src = src.replace("def integral_points(", "def integral_points_hp(", 1)
ns = dict(erf.__dict__); ns["R"] = RealField(PREC); ns["C"] = ComplexField(PREC); ns["_DBG"] = {}
exec(compile(src, "integral_points_hp", "exec"), ns)
ip_hp = ns["integral_points_hp"]; DBG = ns["_DBG"]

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
                Q = S + t
                if not Q.is_zero() and Q[0].is_integral(): xs.add(ZZ(Q[0]))
            return
        for Pk in mults[i]: rec(i+1, S + Pk)
    rec(0, E(0)); return xs

def interval_ends(E, prec):
    RRp = RealField(prec); CCp = ComplexField(prec)
    pol = PolynomialRing(QQ, 'x')([-E.c6()/216, -E.c4()/12, 0, 4]); b2_12 = E.b2()/12
    if E.discriminant() > 0:
        e1, e2, e3 = pol.roots(RRp, multiplicities=False)
        eggs = ((e1-b2_12).ceil(), (e2-b2_12).floor())
    else:
        rts = pol.roots(CCp, multiplicities=False); e3 = pol.roots(RRp, multiplicities=False)[0]
        rts.remove(e3); e1, e2 = rts; eggs = None
    return eggs, (e3-b2_12).ceil(), (2*max(abs(e1), abs(e2), abs(e3)) - b2_12).ceil()

out = [f"PREC={PREC}"]; allok = True
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*Cc, A*A*E0])
    G = E.gens(proof=True)
    DBG.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        pts = ip_hp(E, mw_base=G, both_signs=False, verbose=True)
    sage_x = sorted(ZZ(P[0]) for P in pts)
    H = ZZ(DBG['H']); base = DBG['base']
    ex = exact_enum(E, base, H)
    i53 = interval_ends(E, 53); iH = interval_ends(E, PREC)
    # puntos de busqueda directa (exacta, sobre los intervalos de alta precision)
    direct = set()
    if iH[0] is not None: direct |= set(E.integral_x_coords_in_interval(*iH[0]))
    direct |= set(E.integral_x_coords_in_interval(iH[1], iH[2]))
    union = ex | direct
    # cierre por torsion como hace Sage
    T = E.torsion_points(); add = set()
    for xx in union:
        P = E.lift_x(xx)
        for t in T:
            Q = P + t
            if not Q.is_zero() and Q[0].is_integral(): add.add(ZZ(Q[0]))
    union |= add
    ok = sorted(union) == sage_x and i53 == iH
    allok &= ok
    xsA = sorted({X//A for X in union if X % A == 0})
    out.append(f"{par} {dd}: A={A} rango={len(G)} H={H} base_usada={[tuple(P.xy()) for P in base]} base==gens:{[tuple(P.xy()) for P in base]==[tuple(P.xy()) for P in G]}"
               f"\n   intervalos 53b={i53} {PREC}b={iH} iguales={i53==iH}; x_bound={RealField(53)(DBG['xb']):.3e}"
               f"\n   enumeracion exacta |n_i|<=H: {len(ex)} x; union con busqueda directa = Sage: {sorted(union)==sage_x}; x=X/A: {xsA}")
    print(out[-1], flush=True)
out.append("TODO OK" if allok else "DISCREPANCIA"); print(out[-1])
open(sys.argv[2], "w").write("\n".join(out) + "\n")
