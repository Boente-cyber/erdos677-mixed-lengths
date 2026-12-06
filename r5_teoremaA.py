# Revisor: comprobacion independiente del Teorema A (l>k): para 2<=k<l<=11 recorre todo m con m^(l-k) < (l-1)!
# (con margen: hasta mmax+2) y todo n<=m-k, buscando M(n,k)=M(m,l).
import gmpy2
from gmpy2 import mpz, lcm
from math import factorial
def M(n,k):
    r=mpz(n+1)
    for i in range(n+2,n+k+1): r=lcm(r,i)
    return r
tot=0
for k in range(2,11):
    for l in range(k+1,12):
        F=factorial(l-1)
        # mmax = menor entero con mmax^(l-k) >= F (busqueda binaria entera)
        lo,hi=0,F+1
        while lo<hi:
            mid=(lo+hi)//2
            if mid**(l-k)>=F: hi=mid
            else: lo=mid+1
        mmax=lo; top=mmax+2   # margen de 2 por encima de la cota
        tabla={}
        for n in range(0,top-k+1): tabla.setdefault(M(n,k),[]).append(n)
        sols=[(n,m) for m in range(k,top+1) for n in tabla.get(M(m,l),[]) if n+k<=m]
        tot+=1
        print(f"(k,l)=({k},{l}) m<= {top} (cota: m<{mmax}) soluciones={sols}",flush=True)
print("pares:",tot)
