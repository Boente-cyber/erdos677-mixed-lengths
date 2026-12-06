# Revisor: comprobacion independiente de F1, F2, valores de D_k, identidades, Teorema A
from math import gcd, factorial, prod
from functools import reduce
def lcmL(xs): return reduce(lambda u,v: u*v//gcd(u,v), xs, 1)
def M(n,k): return lcmL(range(n+1,n+k+1))
def P(n,k): return prod(range(n+1,n+k+1))
def vp(x,p):
    e=0
    while x%p==0: x//=p; e+=1
    return e
print("F1/F2: D_k | (k-1)!, periodo | lcm(1..k-1), comprobado en n<=20000 (directo, sin usar periodicidad)")
for k in range(2,11):
    per=lcmL(range(1,k))
    D=[P(n,k)//M(n,k) for n in range(0,20000)]
    assert all(P(n,k)%M(n,k)==0 for n in range(0,2000))
    f1=all(factorial(k-1)%d==0 for d in D)
    f2=all(D[n]==D[n+per] for n in range(len(D)-per))
    vals=sorted(set(D))
    dl=[d for d in vals if per%d]  # valores que NO dividen lcm(1..k-1)
    print(f" k={k}: F1 {f1}  periodo|{per}: {f2}  valores D_k={vals}  valores que no dividen lcm(1..k-1)={dl}")
# identidades
import sympy as sp
a=sp.symbols('a')
Z=a**2+3*a+1; V=a**2+5*a
print("P4=Z^2-1:", sp.expand(P4:=a*(a+1)*(a+2)*(a+3))==sp.expand(Z**2-1), " 4Z+5=(2a+3)^2:", sp.expand(4*Z+5-(2*a+3)**2)==0)
print("P6=V(V+4)(V+6):", sp.expand(a*(a+1)*(a+2)*(a+3)*(a+4)*(a+5)-V*(V+4)*(V+6))==0, " 4V+25=(2a+5)^2:", sp.expand(4*V+25-(2*a+5)**2)==0)
# Teorema A: comprobacion numerica de la cadena de desigualdades en todo m<=60, n<=m-k, 2<=k<l<=9
bad=0
for k in range(2,9):
  for l in range(k+1,10):
    for m in range(k,60):
      for n in range(0,m-k+1):
        if not (M(n,k)<=P(n,k)<=m**k and m**l<P(m,l) and P(m,l)<=factorial(l-1)*M(m,l)): bad+=1
print("Teorema A, desigualdades violadas (m<60):",bad)
