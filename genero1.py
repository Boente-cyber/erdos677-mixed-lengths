#!/usr/bin/env python3
"""Resolucion completa de M(n,k)=M(m,l), m>=n+k, para (k,l) en
{(3,2),(4,2),(4,3),(6,2),(6,4)} reduciendo a puntos enteros de curvas
elipticas (Sage, integral_points con proof=True).
Notacion: a=n+1, P_k(n)=(n+1)...(n+k), D_k(n)=P_k(n)/M(n,k).
  P3(n)=a(a+1)(a+2)
  P4(n)=Z^2-1,            Z=a^2+3a+1   (4Z+5=(2a+3)^2)
  P6(n)=V(V+4)(V+6),      V=a^2+5a     (4V+25=(2a+5)^2)
  P2(m)=(Y^2-1)/4,        Y=2m+3
Cada solucion cumple una de las ecuaciones con D en el conjunto finito
de valores de D_k (calculado por periodicidad); al final se comprueba
la igualdad real de los mcm, de modo que no se pierde ni se inventa nada."""
from sage.all import EllipticCurve, ZZ, QQ, PolynomialRing, is_square, isqrt, lcm, prod
import itertools, sys

R = PolynomialRing(ZZ, 'x'); x = R.gen()

def M(n, k):
    r = ZZ(1)
    for i in range(n+1, n+k+1): r = lcm(r, i)
    return r
def P(n, k): return prod(ZZ(i) for i in range(n+1, n+k+1))
def Dset(k):
    per = lcm(list(range(1, k))) if k > 1 else 1
    return sorted({P(n, k)//M(n, k) for n in range(0, 2*per+k)})

LOG = []
def log(*a):
    s = " ".join(str(t) for t in a); print(s, flush=True); LOG.append(s)

def enteros_cuadrado(f):
    """Todos los x en Z con f(x) cuadrado (f cubico en Z[x], sin raices repetidas).
    y^2=A x^3+B x^2+C x+D0 -> (X,Y)=(A x, A y): Y^2=X^3+B X^2+AC X+A^2 D0."""
    A, B, C, D0 = [ZZ(f[i]) for i in (3, 2, 1, 0)]
    E = EllipticCurve([0, B, 0, A*C, A*A*D0])
    r = E.rank(proof=True)
    pts = E.integral_points(both_signs=False)
    sol = sorted({ZZ(P[0])//A for P in pts if ZZ(P[0]) % A == 0})
    # comprobacion directa
    sol = [t for t in sol if f(t) >= 0 and is_square(f(t))]
    log(f"   curva {E.a_invariants()}  conductor {E.conductor()}  rango {r}  "
        f"#pts enteros {len(pts)}  x validos {sol}")
    return sol

def raiz(v):
    return isqrt(v) if v >= 0 and is_square(v) else None

soluciones = []
def registra(n, k, m, l):
    if n >= 0 and m >= 0:
        ok = (M(n, k) == M(m, l))
        if ok and m >= n + k:
            soluciones.append((n, k, m, l, M(n, k)))
            log(f"   ** SOLUCION M({n},{k}) = M({m},{l}) = {M(n,k)}")
        elif ok:
            log(f"   (igualdad con bloques no disjuntos/orden distinto: M({n},{k})=M({m},{l}); descartada)")

def a_de_Z(Z):   # Z=a^2+3a+1
    s = raiz(4*Z+5); return [] if s is None else [(e*s-3)//2 for e in (1, -1) if (e*s-3) % 2 == 0]
def a_de_V(V):   # V=a^2+5a
    s = raiz(4*V+25); return [] if s is None else [(e*s-5)//2 for e in (1, -1) if (e*s-5) % 2 == 0]
def m_de_Y(Y):   # Y=2m+3 -> (m+1)(m+2)=(Y^2-1)/4
    return [(e*Y-3)//2 for e in (1, -1) if (e*Y-3) % 2 == 0]

# (3,2): P3(n)/D = P2(m)  <=>  Y^2 = (4/D) a(a+1)(a+2) + 1
log("== (k,l)=(3,2)  D_3 en", Dset(3))
for D in Dset(3):
    f = R(4//D) * x*(x+1)*(x+2) + 1
    log(f" D={D}: Y^2 = {f}")
    for a in enteros_cuadrado(f):
        Y = isqrt(f(a))
        for m in m_de_Y(Y): registra(a-1, 3, m, 2)

# (4,2): (Z^2-1)/D = (Y^2-1)/4, 4Z+5=s^2  =>  (D s Y)^2 = D(4Z+5)(4Z^2-4+D)
log("== (k,l)=(4,2)  D_4 en", Dset(4))
for D in Dset(4):
    f = D*(4*x+5)*(4*x**2-4+D)
    log(f" D={D}: W^2 = {f}  (Z=a^2+3a+1)")
    for Z in enteros_cuadrado(f):
        t = 4*(Z**2-1)
        if t % D: continue
        Y = raiz(t//D + 1)
        if Y is None: continue
        for a in a_de_Z(Z):
            for m in m_de_Y(Y): registra(a-1, 4, m, 2)

# (4,3): (Z^2-1)/D4 = P3(m)/D3  =>  Z^2 = c t(t+1)(t+2)+1, c=D4/D3, t=m+1
log("== (k,l)=(4,3)")
for D4 in Dset(4):
    for D3 in Dset(3):
        c = QQ(D4)/D3
        if c.denominator() != 1: continue  # D3 | D4 siempre aqui
        f = R(c)*x*(x+1)*(x+2) + 1
        log(f" D4={D4}, D3={D3}: Z^2 = {f}")
        for t in enteros_cuadrado(f):
            Z = isqrt(f(t))
            for a in a_de_Z(Z) + a_de_Z(-Z):
                registra(a-1, 4, t-1, 3)

# (6,2): V(V+4)(V+6)/D = (Y^2-1)/4  =>  (D Y)^2 = D(4V(V+4)(V+6)+D)
log("== (k,l)=(6,2)  D_6 en", Dset(6))
for D in Dset(6):
    f = D*(4*x*(x+4)*(x+6) + D)
    log(f" D={D}: W^2 = {f}  (V=a^2+5a)")
    for V in enteros_cuadrado(f):
        Y = raiz((4*V*(V+4)*(V+6) + D)//D) if (4*V*(V+4)*(V+6)) % D == 0 else None
        if Y is None: continue
        for a in a_de_V(V):
            for m in m_de_Y(Y): registra(a-1, 6, m, 2)

# (6,4): V(V+4)(V+6)/D6 = (Z^2-1)/D4  =>  (D6 Z)^2 = D6(D4 V(V+4)(V+6) + D6)
log("== (k,l)=(6,4)")
for D6 in Dset(6):
    for D4 in Dset(4):
        f = D6*(D4*x*(x+4)*(x+6) + D6)
        log(f" D6={D6}, D4={D4}: W^2 = {f}")
        for V in enteros_cuadrado(f):
            num = D4*V*(V+4)*(V+6)
            if num % D6: continue
            Z = raiz(num//D6 + 1)
            if Z is None: continue
            for a in a_de_V(V):
                for b in a_de_Z(Z) + a_de_Z(-Z):
                    registra(a-1, 6, b-1, 4)

log("== RESUMEN:", sorted(set(soluciones)))
open(sys.argv[1] if len(sys.argv) > 1 else "salida_genero1.txt", "w").write("\n".join(LOG) + "\n")
