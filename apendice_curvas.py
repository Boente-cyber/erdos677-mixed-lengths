#!/usr/bin/env python3
"""Datos del apendice computacional (Teorema B): para cada una de las 20 ecuaciones
y^2 = A x^3 + B x^2 + C x + E del Teorema B, el modelo entero Y^2 = X^3 + B X^2 + AC X + A^2 E,
su modelo minimal, conductor, torsion, rango (mwrank, certificado), generadores,
indice de saturacion (sin cota de primos), puntos enteros, y la cota de reduccion
que imprime integral_points(verbose=True). Salida: texto + JSON."""
import sys, json, io, contextlib, re, platform
from sage.all import EllipticCurve, ZZ, PolynomialRing, version, pari
R = PolynomialRing(ZZ, 'x'); x = R.gen()
V = x
casos = []
for D in (1, 2):
    casos.append(("(3,2)", f"D={D}", R(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6):
    casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2):
        casos.append(("(4,3)", f"D={D4},D'={D3}", R(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120):
    casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6):
        casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))
out = []; txt = []
txt.append(f"Sage {version()} | PARI {pari.version()} | Python {platform.python_version()}")
for par, dd, f in casos:
    A, B, C, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    Ew = EllipticCurve([0, B, 0, A*C, A*A*E0])
    Em = Ew.minimal_model()
    r = Ew.rank(proof=True, only_use_mwrank=True)
    G = Ew.gens(proof=True)
    sat = Ew.saturation(G, max_prime=-1)  # (puntos, indice, regulador)
    tors = Ew.torsion_order()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        pts = Ew.integral_points(mw_base=list(sat[0]), both_signs=False, verbose=True)
    vb = buf.getvalue()
    bounds = re.findall(r"(?i)(?:bound|reduced bound|starting search).*", vb)
    Xs = sorted(ZZ(P[0]) for P in pts)
    xs = sorted({X//A for X in Xs if X % A == 0})
    rec = dict(par=par, D=dd, f=str(f), weierstrass=[int(c) for c in Ew.a_invariants()],
               minimal=[int(c) for c in Em.a_invariants()], conductor=int(Ew.conductor()),
               torsion=int(tors), rank=int(r), generators=[[str(c) for c in P.xy()] for P in sat[0]],
               saturation_index=int(sat[1]), regulator=float(sat[2]),
               integral_X=[int(t) for t in Xs], valid_x=[int(t) for t in xs], verbose_bounds=bounds)
    out.append(rec)
    txt.append(f"\n{par} {dd}: y^2 = {f}\n  Weierstrass {rec['weierstrass']}  minimal {rec['minimal']}  N={rec['conductor']}"
               f"  torsion={tors}  rank={r}  sat.index={sat[1]}\n  generators {rec['generators']}\n"
               f"  integral X (y>=0): {rec['integral_X']}\n  x=X/A integral: {xs}\n  bounds: " + " | ".join(bounds[-4:]))
open(sys.argv[1] + ".json", "w").write(json.dumps(out, indent=1))
open(sys.argv[1] + ".txt", "w").write("\n".join(txt) + "\n")
print("\n".join(txt))
