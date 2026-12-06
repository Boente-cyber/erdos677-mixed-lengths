#!/usr/bin/env python3
"""Caso l>k: M(n,k)=M(m,l), m>=n+k, 2<=k<l<=L.
Lema: D_l(m)=P_l(m)/M(m,l) divide (l-1)!  (pues a*binom(a+l-1,l-1) | lcm(a..a+l-1)).
Entonces P_l(m)/(l-1)! <= M(m,l) = M(n,k) <= P_k(n) <= P_k(m-k),
y como P_l(m) > m^l y P_k(m-k) <= m^k, se obtiene m^(l-k) < (l-1)!.
Recorrido exhaustivo de m < mmax = menor entero con mmax^(l-k) >= (l-1)!."""
import sys
from math import lcm, prod, factorial
L=int(sys.argv[1])
def M(n,k):
    r=1
    for i in range(n+1,n+k+1): r=lcm(r,i)
    return r
def P(n,k): return prod(range(n+1,n+k+1))
# comprobacion del lema D_l | (l-1)! en un periodo completo
for l in range(2,L+1):
    per=lcm(*range(1,l)) if l>1 else 1
    assert all((factorial(l-1)*M(m,l))%P(m,l)==0 for m in range(0,per+l)), l
tot=0
for k in range(2,L):
    for l in range(k+1,L+1):
        F=factorial(l-1)
        mmax=1
        while mmax**(l-k) < F: mmax+=1
        # m < mmax ; n <= m-k
        vals={}
        for n in range(0,max(0,mmax-k)):
            vals.setdefault(M(n,k),[]).append(n)
        sols=[(n,m) for m in range(k,mmax) for n in vals.get(M(m,l),[]) if m>=n+k]
        tot+=1
        print(f"(k,l)=({k},{l}): m < {mmax}; soluciones: {sols}",flush=True)
print(f"pares comprobados: {tot}")
