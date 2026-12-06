# Revisor: extension de la busqueda directa de (6,2) y (6,4) mas alla del limite u128, con gmpy2.
# d recorre los divisores de (l-1)! (l=2: {1}; l=4: {1,2,3,6}). uso: r4b_k6.py N0 N1
import sys, gmpy2
from gmpy2 import mpz, lcm, is_square, isqrt
N0,N1=int(sys.argv[1]),int(sys.argv[2])
def M(n,k):
    r=mpz(n+1)
    for i in range(n+2,n+k+1): r=lcm(r,i)
    return r
for n in range(N0,N1+1):
    X=M(n,6)
    T=4*X+1
    if is_square(T):
        Y=isqrt(T); m=(Y-3)//2
        if Y%2==1 and m>=0 and M(int(m),2)==X: print(("SOL" if m>=n+6 else "(no disjunta)"),f"M({n},6)=M({m},2)={X}",flush=True)
    for d in (1,2,3,6):
        T=d*X+1
        if is_square(T):
            Z=isqrt(T); s2=4*Z+5
            if is_square(s2):
                s=isqrt(s2)
                if s%2==1 and s>=5:
                    b=(s-3)//2; m=b-1
                    if M(int(m),4)==X: print(("SOL" if m>=n+6 else "(no disjunta)"),f"M({n},6)=M({m},4)={X}",flush=True)
print(f"fin k=6 l=2,4 n en [{N0},{N1}]",file=sys.stderr)
