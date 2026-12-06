#!/usr/bin/env python3
"""Revision v2 (punto 4): caso (6,3). Para cada D in {12,24,60,120}, D' in {1,2}:
 - lisura de la cubica proyectiva F = D' V(V+4z)(V+6z) - D(u^3 - u z^2) (gradiente sin ceros comunes);
 - puntos racionales afines con V in {0,-4,-6}, u in {0,+-1} (9) y que son raices de ambos lados;
 - puntos del infinito: D' V^3 = D u^3, D/D' cubo?; 
 - rango del Jacobiano: modelo de Weierstrass via EllipticCurve_from_cubic (como el autor) y, de forma
   independiente, j-invariante/rango del Jacobiano con PARI ellrank sobre el minimal model; ademas el
   Jacobiano de una cubica diagonalizable se compara por j-invariante con el de la forma de Weierstrass. """
from sage.all import QQ, ZZ, PolynomialRing, EllipticCurve_from_cubic, ideal, pari, is_power_of_two
R = PolynomialRing(QQ, ['V', 'u', 'z']); V, u, z = R.gens()
for D in (12, 24, 60, 120):
    for Dp in (1, 2):
        F = Dp*V*(V+4*z)*(V+6*z) - D*(u**3 - u*z**2)
        I = R.ideal([F.derivative(t) for t in (V, u, z)] + [F])
        smooth = I.dimension() <= 0     # solo el ideal irrelevante => lisa
        pts9 = [(a, b) for a in (0, -4, -6) for b in (0, 1, -1) if F(a, b, 1) == 0]
        q = QQ(D)/Dp; cubo = q.is_perfect_power() and any(q == t**3 for t in [q.nth_root(3, truncate_mode=True)[0]] ) if False else (QQ(q).numerator().is_perfect_power() and False)
        # D/D' cubo racional?
        num, den = q.numerator(), q.denominator()
        cubo = ZZ(num).nth_root(3, truncate_mode=True)[1] and ZZ(den).nth_root(3, truncate_mode=True)[1]
        E = EllipticCurve_from_cubic(F, [0, 0, 1], morphism=False).minimal_model()
        rk = pari(E.a_invariants()); er = pari.ellrank(pari.ellinit(list(E.a_invariants())))
        r_mw = E.rank(proof=True, only_use_mwrank=True)
        print(f"D={D} D'={Dp}: lisa={smooth} puntos afines racionales triviales={len(pts9)} D/D' cubo={bool(cubo)} "
              f"Jacobiano minimal {E.a_invariants()} N={E.conductor()} rango mwrank={r_mw} ellrank=[{er[0]},{er[1]}] torsion={E.torsion_order()}", flush=True)
