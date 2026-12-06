#!/usr/bin/env python3
"""Revision v2: registra, en la version de alta precision, cada iteracion de la reduccion LLL de
integral_points: H antes/despues, d(L,0)^2 estimado, T^2+Q, y si se activa la rama
'if d_L_0 < T**2+Q: d_L_0 = 10*(T**2*Q)' (en la que el lema de reduccion NO es aplicable y Sage
sustituye d(L,0)^2 por un valor arbitrario). Tambien la cota inicial 10^bound."""
import sys, io, contextlib, inspect, textwrap
from sage.all import EllipticCurve, ZZ, RealField, ComplexField, PolynomialRing
import sage.schemes.elliptic_curves.ell_rational_field as erf
PREC = int(sys.argv[1])
src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       (".elliptic_logarithm()", f".elliptic_logarithm(precision={PREC})"),
       ("period_lattice().basis()", f"period_lattice().basis(prec={PREC})"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PREC})"),
       (".height()", f".height(precision={PREC})"),
       ("x_bound = (ht_diff_bnd+max_eig*H_q**2).exp()", "x_bound = (R(ht_diff_bnd)+max_eig*H_q**2).exp()"),
       ("H_q = R(10)**bound", "H_q = R(10)**bound; _DBG['log'].append(('cota inicial 10^', int(bound)))"),
       ("        if d_L_0 < R(T**2+Q):\n            d_L_0 = 10*(T**2*Q)",
        "        _fb = bool(d_L_0 < R(T**2+Q))\n        _DBG['log'].append(('iter', int(H_q.ceil()) if hasattr(H_q,'ceil') else H_q, 'dL0^2>T^2+Q' if not _fb else 'FALLBACK', float(RealField(53)(d_L_0).log(10)), float(RealField(53)(T**2+Q).log(10))))\n        if _fb:\n            d_L_0 = 10*(T**2*Q)"),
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
nfb = 0
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*Cc, A*A*E0])
    DBG.clear(); DBG['log'] = []
    with contextlib.redirect_stdout(io.StringIO()):
        ip_hp(E, mw_base=E.gens(proof=True), both_signs=False, verbose=True)
    nfb += sum(1 for t in DBG['log'] if 'FALLBACK' in t)
    print(par, dd, DBG['log'], flush=True)
print("iteraciones con FALLBACK:", nfb)
