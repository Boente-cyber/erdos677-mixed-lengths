#!/usr/bin/env python3
"""Caso (6,3): D3*V(V+4)(V+6) = D6*(u^3-u), V=a^2+5a (a=n+1), u=m+2.
Cubicas planas de genero 1 con el punto racional (V,u)=(0,0). Se calcula un modelo de
Weierstrass (EllipticCurve_from_cubic), su rango y torsion. Si el rango es 0, la curva tiene
un numero finito de puntos racionales y se pueden listar todos."""
from sage.all import QQ, PolynomialRing, EllipticCurve_from_cubic
R = PolynomialRing(QQ, ['V', 'u', 'z']); V, u, z = R.gens()
for D6 in (12, 24, 60, 120):
    for D3 in (1, 2):
        F = D3*V*(V+4*z)*(V+6*z) - D6*(u**3 - u*z**2)
        phi = EllipticCurve_from_cubic(F, [0, 0, 1], morphism=True)
        E = phi.codomain()
        Em = E.minimal_model()
        r = Em.rank(proof=True, only_use_mwrank=True)
        print(f"D6={D6} D3={D3}: minimal {Em.a_invariants()} N={Em.conductor()} rank={r} torsion={Em.torsion_order()}", flush=True)
        if r == 0:
            inv = phi.inverse()
            pts = []
            for P in E.torsion_points():
                try: pts.append(inv(P))
                except Exception: pts.append(("img no definida", P))
            print("    puntos racionales de la cubica:", pts)
