#!/usr/bin/env python3
"""Teorema A (v2). Si 2<=k<l y M(n,k)=M(m,l), m>=n+k, entonces
      m^(l-k) < (l-1)! * L_k / k!,   L_k = mcm(1..k).
Prueba: D_l(m) | (l-1)!  =>  M(m,l) >= P_l(m)/(l-1)! > m^l/(l-1)!;
        D_k(n) >= k!/L_k  =>  M(n,k) <= P_k(n) L_k/k! <= m^k L_k/k!.
(v_p(D_k(n)) = sum_e (#{i: p^e | n+i} - [algun i]) >= sum_e (floor(k/p^e) - [p^e<=k]) = v_p(k!) - v_p(L_k).)
Recorrido exhaustivo con aritmetica entera. Uso: l_mayor_k_v2.py LMAX [LMIN]"""
import sys
from math import lcm, factorial
LMAX = int(sys.argv[1]); LMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 3
# comprobacion empirica de D_k(n) >= k!/L_k (y que divide a D_k(n))
for k in range(2, 13):
    Lk = lcm(*range(1, k+1)); Dmin = factorial(k)//Lk
    for n in range(0, 3000):
        P = 1; M = 1
        for i in range(n+1, n+k+1): P *= i; M = lcm(M, i)
        assert (P//M) % Dmin == 0, (k, n)
tot_m = 0
for l in range(LMIN, LMAX+1):
    F = factorial(l-1)
    for k in range(2, l):
        Lk = lcm(*range(1, k+1))
        # m^(l-k) * k! < F * Lk
        num, den = F*Lk, factorial(k)
        m = k; vals = set(); count = 0
        while m**(l-k) * den < num:
            vals.add(lcm(*range(m-k+1, m+1)))           # M(m-k,k): todos los n<=m-k
            if lcm(*range(m+1, m+l+1)) in vals:
                # comprobar m>=n+k: vals solo contiene n<=m-k, luego siempre se cumple
                print("SOLUCION", k, l, m); sys.exit(1)
            m += 1; count += 1
        tot_m += count
        print(f"(k,l)=({k},{l})  m < {m}  sin soluciones", flush=True)
print(f"OK: ninguna solucion para 2<=k<l, {LMIN}<=l<={LMAX}; valores de m examinados (por par): {tot_m}")
