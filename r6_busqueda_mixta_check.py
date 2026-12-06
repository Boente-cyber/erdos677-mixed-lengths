# Revisor: (a) comprueba que busqueda_mixta.py usa g | lcm(1..l-1), lo cual NO contiene todos los D_l;
# (b) comprueba la ventana de m usada alli; (c) repite la busqueda con TODOS los divisores de (l-1)!
#     para los pares l<k con l>=5 (los afectados), k<=8, n<=N.  uso: r6 N
import sys, gmpy2
from gmpy2 import mpz, lcm, iroot
from math import factorial, prod
from functools import reduce
N=int(sys.argv[1])
def M(n,k):
    r=mpz(n+1)
    for i in range(n+2,n+k+1): r=lcm(r,i)
    return r
def P(m,l): return prod(range(m+1,m+l+1))
def divs(x): return [d for d in range(1,x+1) if x%d==0]
# (a)
for l in range(2,9):
    L=reduce(lambda u,v:u*v//gmpy2.gcd(u,v),range(1,l),1)
    Dl=sorted({int(P(m,l)//M(m,l)) for m in range(0,2*int(L)+l)})
    falt=[d for d in Dl if L%d]
    nfal=sum(1 for m in range(0,int(L)) if L%(P(m,l)//M(m,l)))
    print(f"l={l}: lcm(1..l-1)={L}  D_l={Dl}  no cubiertos por busqueda_mixta={falt}  fraccion de m afectados={nfal}/{L}")
# (b) ventana: m en [c-2,c+2], c=floor((P_l(m))^(1/l)) - (l+1)//2
bad=[(l,m) for l in range(2,9) for m in range(0,200000) if not (int(iroot(mpz(P(m,l)),l)[0])-(l+1)//2-2 <= m <= int(iroot(mpz(P(m,l)),l)[0])-(l+1)//2+2)]
print("ventana de busqueda_mixta: fallos (l<=8, m<2e5):",bad[:10],len(bad))
# (c)
for k in range(6,9):
    for l in range(5,k):
        ds=divs(factorial(l-1)); hits=[]
        for n in range(0,N+1):
            X=M(n,k)
            for d in ds:
                r=int(iroot(d*X,l)[0]); c=r-(l+1)//2
                for m in range(max(0,c-3),c+4):
                    if m>=n+k and P(m,l)==d*X and M(m,l)==X: hits.append((n,m))
        print(f"(k,l)=({k},{l}) n<={N}, todos los divisores de (l-1)!: soluciones={hits}",flush=True)
