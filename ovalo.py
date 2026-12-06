#!/usr/bin/env python3
"""Comprobacion independiente (sin integral_points) de los puntos enteros del ovalo acotado
(componente E(R) \\ E^0(R)) de los 20 modelos: enumeracion de todos los enteros xi en [e3, e2]."""
from sage.all import ZZ, QQ, PolynomialRing, RealField, EllipticCurve, floor, ceil
Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(("(3,2)", f"D={D}", Rx(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6): casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(("(4,3)", f"D={D4},D'={D3}", Rx(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120): casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))
RQ = PolynomialRing(QQ, 't'); t = RQ.gen()
for par, dd, f in casos:
    A, B, Cc, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    a2, a4, a6 = B, A*Cc, A*A*E0
    F = t**3 + a2*t**2 + a4*t + a6
    E = EllipticCurve([0, a2, 0, a4, a6])
    rts = sorted(F.roots(RealField(200), multiplicities=False))
    if len(rts) < 3:
        print(par, dd, "una componente real: sin ovalo"); continue
    e3, e2 = rts[0], rts[1]
    xs = [xi for xi in range(ceil(e3), floor(e2) + 1) if F(xi) >= 0 and ZZ(F(xi)).is_square()]
    sage_egg = sorted({ZZ(P[0]) for P in E.integral_points() if not P.is_on_identity_component()})
    print(par, dd, f"ovalo xi en [{float(e3):.2f},{float(e2):.2f}] ({floor(e2)-ceil(e3)+1} enteros): {xs}; integral_points de Sage: {sage_egg}; coinciden: {xs == sage_egg}")
