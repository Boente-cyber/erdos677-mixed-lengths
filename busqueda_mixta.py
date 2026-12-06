#!/usr/bin/env python3
"""Busqueda exhaustiva de M(n,k)=M(m,l), m>=n+k, con k,l en 2..L.
M(n,k)=lcm(n+1..n+k). Recorre n<=N para la longitud k (lado 'izquierdo')
e invierte M(.,l) por raices enteras usando que M(m,l)=P_l(m)/g con
g | (l-1)! (Farhi). Uso: busqueda_mixta.py L N"""
import sys, math
from math import lcm, gcd

def iroot(x,l):
    if x<2: return x
    r=int(round(x**(1.0/l))) if x<10**300 else 1<<((x.bit_length()+l-1)//l)
    while True:
        y=((l-1)*r + x//r**(l-1))//l
        if y>=r: break
        r=y
    while r**l>x: r-=1
    while (r+1)**l<=x: r+=1
    return r

def M(n,k):
    r=1
    for i in range(n+1,n+k+1): r=lcm(r,i)
    return r
def P(m,l):
    r=1
    for i in range(m+1,m+l+1): r*=i
    return r
def divisors(x):
    return [d for d in range(1,x+1) if x%d==0]

L=int(sys.argv[1]); N=int(sys.argv[2])
G={l:divisors(math.factorial(l-1)) for l in range(2,L+1)}  # D_l | (l-1)!  (no siempre divide mcm(1..l-1))
found=set()
for k in range(2,L+1):
    for l in range(2,L+1):
        if l==k: continue
        for n in range(0,N+1):
            V=M(n,k)
            for g in G[l]:
                # P_l(m)=g*V ; m+ (l+1)/2 approx (gV)^(1/l)
                r=iroot(g*V,l)
                c=r-(l+1)//2
                for m in range(max(0,c-2),c+3):
                    if m>=n+k and M(m,l)==V:
                        if (n,k,m,l) not in found:
                            found.add((n,k,m,l)); print(f"M({n},{k}) = M({m},{l}) = {V}",flush=True)
print("fin L=%d N=%d"%(L,N))
