#!/usr/bin/env python3
"""Revision v2, comprobacion independiente del Teorema A para l <= LMAX.
Metodo distinto del script del autor: M(n,k) se calcula como P_k(n) // D_k(n), con D_k(n)
obtenido de la formula de valuaciones (Lema F2) sobre potencias de primos q=p^e<k, sin usar lcm.
Cota: m^(l-k) * k! < (l-1)! * L_k, con L_k calculado por factorizacion (prod p^floor(log_p k)).
Para cada m se comparan M(m,l) con todos los M(n,k), 0<=n<=m-k (diccionario valor->n minimo).
Ademas se verifica en el rango (n<=2000) que P//D coincide con math.lcm."""
import sys, math
LMAX = int(sys.argv[1]); LMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 3
def primes(N): return [p for p in range(2, N+1) if all(p % d for d in range(2, int(p**0.5)+1))]
def L(k):
    r = 1
    for p in primes(k):
        q = p
        while q*p <= k: q *= p
        r *= q
    return r
def ppows(k):  # (p, q=p^e) with q < k
    out = []
    for p in primes(k):
        q = p
        while q < k: out.append((p, q)); q *= p
    return out
def Dk(n, k, pp):
    d = 1
    for p, q in pp:
        c = (n+k)//q - n//q
        if c > 1: d *= p**(c-1)
    return d
def M(n, k, pp):
    P = 1
    for i in range(n+1, n+k+1): P *= i
    D = Dk(n, k, pp); assert P % D == 0
    return P // D
for k in range(2, 20):
    pp = ppows(k)
    for n in range(0, 2001):
        assert M(n, k, pp) == math.lcm(*range(n+1, n+k+1)), (n, k)
    assert L(k) == math.lcm(*range(1, k+1))
tot = 0
for l in range(LMIN, LMAX+1):
    ppl = ppows(l); F = math.factorial(l-1)
    for k in range(2, l):
        ppk = ppows(k); num = F*L(k); den = math.factorial(k)
        # m maximo: mayor m con m^(l-k)*k! < num ; buscado de forma independiente por raiz entera
        e = l-k
        mmax = int(round((num/den)**(1.0/e))) + 2
        while mmax**e*den >= num: mmax -= 1
        assert (mmax+1)**e*den >= num
        seen = {}
        cnt = 0
        for m in range(k, mmax+1):
            n = m-k
            seen.setdefault(M(n, k, ppk), n)
            v = M(m, l, ppl)
            if v in seen:
                print("SOLUCION", k, l, seen[v], m); sys.exit(1)
            cnt += 1
        tot += cnt
        print(f"({k},{l}) m in [{k},{mmax}] ({cnt} valores) sin soluciones", flush=True)
print(f"OK l en [{LMIN},{LMAX}], total m por par: {tot}")
