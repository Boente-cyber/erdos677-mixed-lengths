#!/usr/bin/env python3
"""Revision v2 (punto 3): contrasta la tabla del apendice (leida del .tex) y la Tabla 1 con calculos propios:
modelo entero, generadores en la curva, torsion, saturacion (max_prime=-1), rango (mwrank), x listados =
{X/A : X entero de punto entero, X = 0 mod A} (puntos enteros recalculados por Sage y contrastados con el JSON),
modelo minimal, conductor, etiqueta Cremona, numero de modelos distintos y clases de isomorfia."""
import re, json
from sage.all import EllipticCurve, ZZ, PolynomialRing, CremonaDatabase
tex = open('/mnt/project-files/erdos/677/articulo/erdos677_longitudes_distintas_v2.tex').read()
js = json.load(open('/mnt/project-files/erdos/677/salidas/apendice_curvas.json'))
app = tex[tex.index(r'\begin{longtable}'):tex.index(r'\end{longtable}')]
rows = [l for l in app.splitlines() if l.startswith('(')]
t1 = tex[tex.index(r'\begin{tabular}{llllc}'):tex.index(r'\end{tabular}')]
rows1 = [l for l in t1.splitlines() if l.startswith('(')]
Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(Rx(4//D)*x*(x+1)*(x+2) + 1)
for D in (2, 6): casos.append(D*(4*x+5)*(4*x**2-4+D))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(Rx(D4//D3)*x*(x+1)*(x+2) + 1)
for D in (12, 24, 60, 120): casos.append(D*(4*V*(V+4)*(V+6) + D))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(D6*(D4*V*(V+4)*(V+6) + D6))
assert len(rows) == 20 == len(rows1)
models = set(); classes = set(); allok = True
for i, (row, row1, f, rec) in enumerate(zip(rows, rows1, casos, js)):
    c = [s.strip() for s in row.rstrip('\\').split('&')]
    A, B, C, E0 = [ZZ(f[j]) for j in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*C, A*A*E0])
    a2, a4, a6 = [ZZ(t) for t in re.findall(r'-?\d+', c[2])]
    okmodel = (a2, a4, a6) == (E.a2(), E.a4(), E.a6())
    T = int(c[3]); okT = T == E.torsion_order()
    gens = [tuple(ZZ(t) for t in re.findall(r'-?\d+', g)) for g in c[4].replace(r'\footnotesize', '').split(';')]
    pts = [E(g) for g in gens]               # falla si no estan en la curva
    r = E.rank(proof=True, only_use_mwrank=True)
    sat = E.saturation(pts, max_prime=-1)
    okgen = len(pts) == r and sat[1] == 1 and abs(E.regulator_of_points(pts)) > 1e-10
    H = int(c[5]); xs = [ZZ(t) for t in re.findall(r'-?\d+', c[6])]
    ip = sorted(ZZ(P[0]) for P in E.integral_points(mw_base=pts))
    okjson = ip == sorted(rec['integral_X'])
    xsc = sorted({X//A for X in ip if X % A == 0})
    okx = xs == xsc
    # Tabla 1
    d1 = [s.strip() for s in row1.rstrip('\\').split('&')]
    Em = E.minimal_model(); mm = [ZZ(t) for t in re.findall(r'-?\d+', d1[2])]
    okmin = mm == list(Em.a_invariants())
    N = int(re.findall(r'\d+', d1[3])[0]); okN = N == Em.conductor()
    lab = re.findall(r'\(([0-9a-z]+)\)', d1[3])
    try: clab = CremonaDatabase().elliptic_curve_from_ainvs(Em.a_invariants()).label() if Em.conductor() < 500000 else None
    except Exception: clab = None
    oklab = (lab[0] == clab) if lab else True
    okr1 = int(d1[4]) == r
    models.add(tuple(E.a_invariants())); classes.add(tuple(Em.a_invariants()))
    ok = all([okmodel, okT, okgen, okjson, okx, okmin, okN, oklab, okr1]); allok &= ok
    print(f"{c[0]} {c[1]}: modelo {okmodel} torsion {okT} gens(en curva, r={r}, sat={sat[1]}) {okgen} JSON {okjson} x {okx} | T1: minimal {okmin} N {okN} etiqueta {lab} vs {clab} {oklab} rango {okr1}" + ("" if ok else f"  <-- {xs} vs {xsc}"))
print("modelos distintos:", len(models), " clases (minimal model):", len(classes))
print("TODO OK" if allok else "DISCREPANCIA")
