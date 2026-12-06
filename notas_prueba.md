# Erdős #677, variante de longitudes distintas: notas de prueba (borrador interno)

Notación. M(n,k)=mcm(n+1,…,n+k); P_k(n)=(n+1)…(n+k); D_k(n)=P_k(n)/M(n,k) ∈ Z.
Problema: soluciones de M(n,k)=M(m,l) con m ≥ n+k, k,l ≥ 2, k≠l.

## Hechos usados
(F1) D_k(n) | (k−1)!, porque a·C(a+k−1,k−1) = P_k(n)/(k−1)! divide mcm(a,…,a+k−1) (a=n+1) [Farhi; Hong–Yang].
(F2) D_k(n) es periódica en n con período que divide mcm(1,…,k−1) [Hong–Yang 2008; Farhi–Kane 2009].
     Valores: D_3∈{1,2}, D_4∈{2,6}, D_6∈{12,24,60,120} (calculados en un período completo).

## Teorema A (l > k)
Si l>k y M(n,k)=M(m,l) con m≥n+k, entonces m^(l−k) < (l−1)!.
Prueba: M(n,k) ≤ P_k(n) ≤ m^k (pues n+i ≤ n+k ≤ m) y M(m,l) = P_l(m)/D_l(m) ≥ P_l(m)/(l−1)! > m^l/(l−1)!.
Cómputo exhaustivo (scripts/l_mayor_k.py): ninguna solución para 2 ≤ k < l ≤ 10 y hasta l ≤ 11.
k=2 es trivial para todo l: (n+1)(n+2) < (m+1)(m+2) ≤ M(m,l).

## Teorema B (l < k, género 1)
Para (k,l) ∈ {(3,2),(4,2),(4,3),(6,2),(6,4)} las únicas soluciones con m≥n+k son
  M(4,3)=M(13,2)=210,  M(153,3)=M(1363,2)=1861860,
  M(3,4)=M(19,2)=420,  M(8,4)=M(43,2)=1980,
  M(1,6)=M(19,2)=420,
y no hay ninguna para (4,3) ni (6,4).
Reducción (a=n+1):
  P_3 = a(a+1)(a+2);  P_4 = Z²−1, Z=a²+3a+1, 4Z+5=(2a+3)²;  P_6 = V(V+4)(V+6), V=a²+5a, 4V+25=(2a+5)²;
  P_2(m) = (Y²−1)/4, Y=2m+3.
  (3,2): Y² = (4/D_3)·a(a+1)(a+2)+1                           [cúbica en a]
  (4,2): (Z²−1)/D_4=(Y²−1)/4 y s²=4Z+5 ⇒ (D_4·s·Y)² = D_4(4Z+5)(4Z²−4+D_4)   [cúbica en Z]
  (4,3): Z² = (D_4/D_3)·t(t+1)(t+2)+1, t=m+1                   [cúbica en t]
  (6,2): (D_6·Y)² = D_6(4V(V+4)(V+6)+D_6)                      [cúbica en V]
  (6,4): (D_6·Z)² = D_6(D_4·V(V+4)(V+6)+D_6)                    [cúbica en V]
Cada y²=A x³+Bx²+Cx+D0 se lleva a Y²=X³+BX²+ACX+A²D0 con (X,Y)=(Ax,Ay); los puntos enteros
del modelo original van a puntos enteros del nuevo. Se calculan todos con Sage integral_points
(proof=True), 20 ecuaciones (17 clases de isomorfía), rangos 1–3, y se filtran: x≡0 mod A, condiciones de cuadrado (s, 2a+5),
paridad, y finalmente igualdad real de los mcm y m ≥ n+k.
Verificación cruzada: ellrank de PARI da cota superior = inferior en las 20 ecuaciones (17 clases de isomorfía); búsqueda
directa |x| ≤ 3·10^5 reproduce exactamente las listas (salidas/salida_verifica_pari.txt).

## Pendiente / abierto
(5,2),(5,4): género 2 (y² = (4/D)P_5 + 1, Z² = cP_5 + 1). (6,3): cúbica plana de género 1 sin
modelo de Weierstrass que preserve integralidad. (5,3),(6,5), k ≥ 7: género alto.
Búsqueda corregida (D sobre todos los divisores de (l−1)!): k,l ≤ 8, n ≤ 2·10^5, solo las 7 soluciones conocidas, incluidas M(2,5)=M(19,2) y M(0,7)=M(19,2) (salidas/busqueda_mixta_L8_N2e5.txt). La salida de 4·10^5 es OBSOLETA (fallo detectado por el revisor).
