# Revisor: reduccion y resolucion independientes de (3,2), (4,2), (6,2).
# - D recorre TODOS los divisores de (k-1)! (solo usa F1; no depende de la lista de valores de D_k).
# - Modelos propios:
#   (3,2): x=a+1=n+2, P3=x^3-x, c=4/D:  (cY)^2=(cx)^3 - c^2 (cx) + c^2      [solo si D|4]
#          si D no divide 4: D Y^2 = 4(x^3-x)+D -> (4D Y)^2 *D ... se usa U=4D x, V=4D^2 Y: V^2=U^3-16D^2 U+16D^4
#   (4,2): s=2a+3, Z=(s^2-5)/4, X=s^2:  V^2 = U^3 - 10 D U^2 + D(9D+4D^2) U, U=D s^2, V=2 D^2 s Y
#   (6,2): U=4DV, V'=4D^2 Y:  V'^2 = U(U+16D)(U+24D) + 16 D^4
# - Resolucion: modelo minimal + isomorfismo explicito + S_integral_points (S = primos de la escala u),
#   se devuelven al modelo propio y se filtra integralidad. Algoritmo distinto de integral_points.
from sage.all import EllipticCurve, ZZ, QQ, prime_divisors, factorial, divisors, lcm, prod, isqrt, is_square
import time
def M(n,k): return lcm(list(range(n+1,n+k+1)))
def enteros(E):
    Em=E.minimal_model(); phi=E.isomorphism_to(Em); u=ZZ(phi.u) if hasattr(phi,'u') else ZZ(phi.tuple()[0])
    u=ZZ(phi.tuple()[0]); S=prime_divisors(u.numerator()*u.denominator())
    pts=Em.S_integral_points(S, both_signs=True) if S else Em.integral_points(both_signs=True)
    if not S:
        # sin escala no trivial: comprobacion cruzada adicional via S_integral_points con S=[2]
        pts=Em.S_integral_points([ZZ(2)], both_signs=True)
    psi=Em.isomorphism_to(E)
    out=set()
    for P in pts:
        Q=psi(P)
        if Q[0] in ZZ and Q[1] in ZZ: out.add((ZZ(Q[0]),ZZ(Q[1])))
    return sorted(out), S, Em.rank()
sols=[]
def registra(n,k,m,l,tag):
    if n>=0 and m>=0 and M(n,k)==M(m,l):
        disj = m>=n+k
        print(f"     {'SOLUCION' if disj else 'igualdad no disjunta'} M({n},{k})=M({m},{l})={M(n,k)}  [{tag}]",flush=True)
        if disj: sols.append((n,k,m,l))
t0=time.time()
print("== (3,2)")
for D in divisors(factorial(2)):
    E=EllipticCurve([0,0,0,-16*D**2,16*D**4]); P,S,r=enteros(E)
    xs=[]
    for U,V in P:
        if U%(4*D)==0 and V%(4*D*D)==0:
            x=U//(4*D); Y=V//(4*D*D); xs.append(x)
            if Y>0 and (Y-3)%2==0: registra(x-2,3,(Y-3)//2,2,f"D={D}")
    print(f"  D={D} E={E.a_invariants()} S={S} rango={r} #pts={len(P)} x=n+2 candidatos={sorted(set(xs))}")
print("== (4,2)")
for D in divisors(factorial(3)):
    if D==4: continue
    E=EllipticCurve([0,-10*D,0,D*(9*D+4*D*D),0]); P,S,r=enteros(E)
    ss=[]
    for U,V in P:
        if U%D==0 and is_square(U//D):
            s=isqrt(U//D)
            if s==0: continue
            if V%(2*D*D*s)==0:
                Y=abs(V//(2*D*D*s)); ss.append(s)
                if s%2==1 and Y%2==1 and Y>=3: registra((s-3)//2-1,4,(Y-3)//2,2,f"D={D}")
    print(f"  D={D} E={E.a_invariants()} S={S} rango={r} #pts={len(P)} s=2a+3 candidatos={sorted(set(ss))}")
print("== (6,2)")
for D in divisors(factorial(5)):
    E=EllipticCurve([0,40*D,0,384*D*D,16*D**4])  # U(U+16D)(U+24D)+16D^4
    if E.discriminant()==0: print("  D",D,"singular"); continue
    try:
        P,S,r=enteros(E)
    except Exception as e:
        print(f"  D={D} FALLO {e}"); continue
    Vs=[]
    for U,W in P:
        if U%(4*D)==0 and W%(4*D*D)==0:
            V=U//(4*D); Y=abs(W//(4*D*D)); Vs.append(V)
            if is_square(4*V+25):
                s=isqrt(4*V+25)
                if s%2==1 and Y%2==1 and Y>=3: registra((s-5)//2-1,6,(Y-3)//2,2,f"D={D}")
    print(f"  D={D} E={E.a_invariants()} S={S} rango={r} #pts={len(P)} V candidatos={sorted(set(Vs))}  [{time.time()-t0:.0f}s]",flush=True)
print("RESUMEN soluciones disjuntas:",sorted(set(sols)))
