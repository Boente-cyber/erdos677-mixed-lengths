#!/usr/bin/env python3
"""Control del error numerico en integral_points de Sage.
Sage (ell_rational_field.integral_points; algoritmo de Cohen, GTM 239, sec. 8.7, basado en
Petho-Zimmer-Gebel-Herrmann) usa la constante de modulo R = RealField() (53 bits) para periodos,
logaritmos elipticos, cota inicial y reduccion LLL. En la reduccion se redondea c*log(P_i) con
c ~ 10*H^n, de cientos de digitos: con 53 bits esos enteros no son fiables.
Este script recompila EL MISMO codigo fuente de integral_points con:
  R = RealField(PREC); literales 2.14 -> R('2.14'); elliptic_logarithm, base de periodos,
  matriz de alturas y alturas a PREC bits.
y compara cota reducida y puntos enteros con la ejecucion por defecto.
Uso: puntos_enteros_alta_precision.py PREC salida"""
import sys, io, contextlib, re, inspect, textwrap
from sage.all import EllipticCurve, ZZ, RealField, PolynomialRing
import sage.schemes.elliptic_curves.ell_rational_field as erf
PREC = int(sys.argv[1])

src = textwrap.dedent(inspect.getsource(erf.EllipticCurve_rational_field.integral_points))
rep = [("(mu + 2.14)", "(mu + R('2.14'))"),
       (".elliptic_logarithm()", f".elliptic_logarithm(precision={PREC})"),
       ("period_lattice().basis()", f"period_lattice().basis(prec={PREC})"),
       ("height_pairing_matrix(mw_base)", f"height_pairing_matrix(mw_base, precision={PREC})"),
       (".height()", f".height(precision={PREC})"),
       ("x_bound = (ht_diff_bnd+max_eig*H_q**2).exp()", "x_bound = (R(ht_diff_bnd)+max_eig*H_q**2).exp()")]
for a, b in rep:
    assert a in src, a
    src = src.replace(a, b)
src = src.replace("def integral_points(", "def integral_points_hp(", 1)
ns = dict(erf.__dict__); ns["R"] = RealField(PREC)
exec(compile(src, "integral_points_hp", "exec"), ns)
integral_points_hp = ns["integral_points_hp"]

Rx = PolynomialRing(ZZ, 'x'); x = Rx.gen(); V = x
casos = []
for D in (1, 2): casos.append(("(3,2)", f"D={D}", Rx(4//D)*x*(x+1)*(x+2) + 1))
for D in (2, 6): casos.append(("(4,2)", f"D={D}", D*(4*x+5)*(4*x**2-4+D)))
for D4 in (2, 6):
    for D3 in (1, 2): casos.append(("(4,3)", f"D={D4},D'={D3}", Rx(D4//D3)*x*(x+1)*(x+2) + 1))
for D in (12, 24, 60, 120): casos.append(("(6,2)", f"D={D}", D*(4*V*(V+4)*(V+6) + D)))
for D6 in (12, 24, 60, 120):
    for D4 in (2, 6): casos.append(("(6,4)", f"D={D6},D'={D4}", D6*(D4*V*(V+4)*(V+6) + D6)))

def run(fun, E):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        pts = fun(E, mw_base=E.gens(proof=True), both_signs=False, verbose=True)
    cb = re.findall(r"coefficient bound (\d+)", buf.getvalue())
    return sorted(ZZ(P[0]) for P in pts), int(cb[0])

ok = True; out = [f"PREC = {PREC} bits"]
for par, dd, f in casos:
    A, B, C, E0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*C, A*A*E0])
    p53, c53 = run(erf.EllipticCurve_rational_field.integral_points, E)
    pH, cH = run(integral_points_hp, E)
    good = (p53 == pH); ok &= good
    out.append(f"{par} {dd}: cota de coeficientes 53 bits = {c53}, {PREC} bits = {cH}; puntos enteros identicos: {good} ({len(pH)})")
    print(out[-1], flush=True)
out.append("TODO OK" if ok else "DISCREPANCIA"); print(out[-1])
open(sys.argv[2], "w").write("\n".join(out) + "\n")
