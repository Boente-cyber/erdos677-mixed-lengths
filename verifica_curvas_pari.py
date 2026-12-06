#!/usr/bin/env python3
"""Comprobacion independiente (PARI/GP via cypari2) de las curvas de genero1.py:
(1) cotas de rango con ellrank (descenso 2) y comparacion con el rango de Sage;
(2) busqueda directa de x enteros con f(x) cuadrado, |x| <= B, que debe
    coincidir con la lista obtenida por integral_points."""
import cypari2, sys
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
B = int(sys.argv[1]) if len(sys.argv) > 1 else 10**6
# (etiqueta, coeficientes [A,B,C,D0] de f = A x^3 + B x^2 + C x + D0, lista de Sage)
casos = []
def add(et, f, lista): casos.append((et, f, lista))
import re
txt = open(sys.argv[2]).read().splitlines()
cur = None
for line in txt:
    m = re.search(r"(?:Y|Z|W)\^2 = (.*?)(?:  \(|$)", line)
    if m: cur = (line.strip(), m.group(1)); continue
    m = re.search(r"x validos \[(.*)\]", line)
    if m and cur:
        lista = [int(t) for t in m.group(1).split(",") if t.strip()]
        casos.append((cur[0], cur[1], lista)); cur = None
ok = True
for et, fs, lista in casos:
    f = pari(fs.replace("^", "^"))
    A, Bc, C, D0 = [int(pari.polcoef(f, i)) for i in (3, 2, 1, 0)]
    E = pari.ellinit([0, Bc, 0, A*C, A*A*D0])
    rk = pari.ellrank(E)   # [r_min, r_max, ...]
    rmin, rmax = int(rk[0]), int(rk[1])
    # busqueda directa
    enc = []
    for xv in range(-B, B+1):
        v = A*xv**3 + Bc*xv**2 + C*xv + D0
        if v >= 0:
            r = int(pari.sqrtint(v))
            if r*r == v: enc.append(xv)
    coincide = (enc == sorted(lista)) or (set(lista) >= set(enc) and max(abs(t) for t in lista) <= B)
    ok &= coincide and rmin == rmax
    print(f"{et}\n   ellrank: [{rmin},{rmax}]  busqueda |x|<={B}: {enc}  Sage: {lista}  coincide: {coincide}", flush=True)
print("TODO OK" if ok else "HAY DISCREPANCIAS")
