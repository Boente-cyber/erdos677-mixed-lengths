# Revisor: rigor de integral_points en las 22 curvas de salida_genero1.txt
# Para cada curva: rango mwrank (certain), ellrank PARI (r1,r2,s,#puntos), rango analitico (numerico),
# saturacion completa (max_prime=-1) de la base, indice de saturacion, cota de indice,
# integral_points recomputados con base saturada explicita, y comparacion con la lista del borrador.
import re, sys, time
from sage.all import EllipticCurve, ZZ, QQ, pari
txt=open('/mnt/project-files/erdos/677/salidas/salida_genero1.txt').read().splitlines()
curvas=[]
for i,l in enumerate(txt):
    m=re.search(r"curva \((.*?)\)\s+conductor (\d+)\s+rango (\d+)\s+#pts enteros (\d+)\s+x validos \[(.*)\]",l)
    if m:
        ai=[ZZ(t) for t in m.group(1).split(',')]
        eq=txt[i-1].strip()
        curvas.append((eq,ai,int(m.group(2)),int(m.group(3)),int(m.group(4))))
print("curvas (calculos) encontradas:",len(curvas), " modelos distintos:",len({tuple(c[1]) for c in curvas}), " clases de isomorfismo:",len({EllipticCurve(c[1]).minimal_model().a_invariants() for c in curvas}))
todo_ok=True
for eq,ai,cond,rk,npts in curvas:
    t0=time.time()
    E=EllipticCurve(ai)
    Em=E.minimal_model()
    try: lab=Em.cremona_label()
    except Exception: lab='(no en BD)'
    C=E.mwrank_curve(verbose=False); C.two_descent(verbose=False,second_limit=15)
    r_mw=C.rank(); cert=C.certain()
    # base desde mwrank SIN usar la BD de Cremona, luego saturacion completa
    G=[E(g) for g in C.gens()]
    Gs,idx,reg=E.saturation(G,max_prime=-1,verbose=False)
    # PARI
    er=pari(E).ellrank()
    r1,r2,s,L=int(er[0]),int(er[1]),int(er[2]),er[3]
    # rango analitico numerico + signo funcional
    ar=E.analytic_rank(algorithm='pari')
    w=E.root_number()
    tors=E.torsion_order()
    # gens via ruta por defecto (la que usa integral_points)
    Gd=E.gens()
    _,idxd,_=E.saturation(Gd,max_prime=-1)
    P1=sorted(P[0] for P in E.integral_points(mw_base=Gs))
    P2=sorted(P[0] for P in E.integral_points())
    ok = (r_mw==rk and cert and idx==1 and idxd==1 and P1==P2 and len(P1)==npts and len(Gs)==r_mw and r1==r2==r_mw)
    todo_ok &= ok
    print(f"{eq}\n  a={ai} N={cond} min={Em.a_invariants()} etiqueta={lab} tors={tors}\n"
          f"  mwrank rango={r_mw} certain={cert} | PARI ellrank r1={r1} r2={r2} s={s} #puntos={len(L)} | rango analitico={ar} w={w}\n"
          f"  base={[(P[0],P[1]) for P in Gs]} indice_saturacion(mwrank-gens)={idx} indice(gens por defecto)={idxd} reg={reg:.6f}\n"
          f"  #pts enteros (base saturada)={len(P1)} (por defecto)={len(P2)} borrador={npts}  OK={ok}  [{time.time()-t0:.1f}s]",flush=True)
print("TODO OK" if todo_ok else "HAY PROBLEMAS")
