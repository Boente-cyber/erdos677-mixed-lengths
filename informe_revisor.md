# Erdős #677 (longitudes distintas): informe del revisor adversarial

Objeto revisado: `notas_prueba.md`, `scripts/{genero1,l_mayor_k,verifica_curvas_pari,busqueda_mixta}.py` y `salidas/`.
Todos mis scripts y salidas están en este directorio. No he modificado ningún original.

| script propio | qué hace | salida |
|---|---|---|
| `r1_hechos.py` | F1, F2 y valores de D_k (k ≤ 10, n < 20000, por cálculo directo), identidades P_4 y P_6, desigualdades del Teorema A | `r1_hechos.out` |
| `r2_reduccion_independiente.py` | Reducción propia de (3,2), (4,2) y (6,2) con D en **todos** los divisores de (k−1)!; modelo minimal, isomorfismo explícito y `S_integral_points` | `r2_reduccion_independiente.out` |
| `r3_rigor_curvas.py` | Para cada curva de `salida_genero1.txt`: rango con mwrank (`certain`), `ellrank` de PARI (r1, r2, s, nº de puntos), rango analítico, saturación completa (`max_prime=-1`) y `integral_points` recalculado con la base saturada | `r3_rigor_curvas.out` |
| `r4_busqueda.c` | Búsqueda directa en C (u128) que invierte M(m,l) con d recorriendo todos los divisores de (l−1)! | `r4_k3l2.out`, `r4_k4_a.out`, `r4_k4_b_k6.out` |
| `r4b_k6.py` | Extiende (6,2) y (6,4) con gmpy2 | `r4b_k6.out` |
| `r5_teoremaA.py` | Comprobación independiente del Teorema A para 2 ≤ k < l ≤ 11, con margen de +2 sobre la cota | `r5_teoremaA.out` |
| `r6_busqueda_mixta_check.py` | Prueba un fallo de `busqueda_mixta.py` y repite los pares afectados | `r6_*.out` |

## Veredicto por afirmación

### (F1) D_k(n) | (k−1)!: **correcta**
a·C(a+k−1, k−1) = P_k(n)/(k−1)!, y por Farhi esto divide mcm(a,…,a+k−1). Por tanto M = (P/(k−1)!)·q y D·q = (k−1)!.
Verificado numéricamente para k ≤ 10 y n < 20000 (`r1_hechos.out`: "F1 True" en todos los casos).

### (F2) Periodicidad y valores de D_3, D_4, D_6: **correcta**
Prueba directa: v_p(D) = Σ_{e≥1} (#{i : p^e | n+i} − [ese conjunto no es vacío]). Si p^e ≥ k, el término es 0. Si p^e < k, depende solo de n mod p^e. Luego el período divide mcm(1..k−1).

Valores obtenidos: D_3 ∈ {1,2}, D_4 ∈ {2,6}, D_6 ∈ {12,24,60,120}. Coinciden con las notas.

Observación importante para lo que sigue: **D_k no divide necesariamente mcm(1..k−1)**. Ejemplos: D_5 ∈ {2,4,6,8,12,24} con mcm(1..4) = 12, y D_6 = 120 con mcm(1..5) = 60. Lo que es periódico módulo mcm(1..k−1) es la función, no sus valores.

### Teorema A (l > k ⇒ m^(l−k) < (l−1)!): **correcto**
- M(n,k) ≤ P_k(n) ≤ m^k, porque n+i ≤ n+k ≤ m.
- P_l(m) > m^l, incluido m = 0 (aunque m = 0 queda excluido por m ≥ n+k ≥ 2).
- M(m,l) ≥ P_l(m)/(l−1)! por F1.
- Casos borde: n = 0 y m = n+k no causan problema. No hay violaciones numéricas con m < 60 (`r1_hechos.out`).
- El caso trivial k = 2 es correcto, porque M(m,l) ≥ mcm(m+1, m+2) = (m+1)(m+2).
- Mi comprobación independiente para k < l ≤ 11, con margen de +2, da 45 pares y ninguna solución (`r5_teoremaA.out`).
- Detalle menor: las notas dicen "L=11 en curso", pero `salida_l_mayor_k_L11.txt` ya existe y está completa.

### Tarea 5, cobertura de `l_mayor_k.py`: **correcta, exacta**
mmax es el menor entero con mmax^(l−k) ≥ (l−1)!, así que los m permitidos son exactamente k ≤ m ≤ mmax−1. Para n el bucle recorre 0 ≤ n ≤ mmax−k−1, que es max(m)−k, y luego filtra con m ≥ n+k. No sobra ni falta ningún par (n,m).

### Identidades: **correctas** (comprobadas con sympy)
- P_4 = Z² − 1 con Z = a²+3a+1, y 4Z+5 = (2a+3)².
- P_6 = V(V+4)(V+6) con V = a²+5a, y 4V+25 = (2a+5)².

### Las cinco reducciones a cúbicas: **correctas** (dan condiciones necesarias sin perder casos)
- **(3,2):** Y² = (4/D)P_3 + 1 con D | 4. Y = 2m+3 > 0. Los dos signos de Y se tratan en `m_de_Y`.
- **(4,2):** al multiplicar D·Y² = 4Z² − 4 + D por D·s² se obtiene (D·s·Y)² = D(4Z+5)(4Z²−4+D). La cúbica no es singular para D ∈ {2,6}. El filtrado posterior (D | 4(Z²−1), Y cuadrado, s cuadrado) es correcto.
- **(4,3):** c = D_4/D_3 es entero en los cuatro casos. Se tratan los dos signos de Z con `a_de_Z(Z) + a_de_Z(-Z)`. t = m+1.
- **(6,2) y (6,4):** cúbicas en V que no usan la condición 4V+25 = □. Eso es correcto, porque la condición solo se usa como filtro posterior.
- El cambio (X,Y) = (Ax, Ay) lleva y² = Ax³+Bx²+Cx+D0 a Y² = X³+BX²+ACX+A²D0. Es correcto, y los puntos enteros se conservan.
- En cada lado se usa el conjunto de D que le corresponde: D_k en el lado n y D_l en el lado m, como en (4,3) y (6,4).
- Al final se comprueba la igualdad real de los mcm, así que no se pueden colar soluciones falsas.
- La reducción para (6,2) y (6,4) no aprovecha la información de s, pero eso es una pérdida de eficiencia, no de corrección.

### Teorema B (lista de soluciones): **correcto**, sin laguna de fondo

**Reimplementación independiente (tarea 2), `r2_reduccion_independiente.out`.** Usa modelos propios:
- (3,2): x = n+2, P_3 = x³ − x, curva v² = u³ − 16D²u + 16D⁴.
- (4,2): variable s = 2a+3 y X = s², curva V² = U³ − 10D·U² + D(9D+4D²)U, con U = D·s².
- (6,2): curva U(U+16D)(U+24D) + 16D⁴.

En los tres casos D recorre todos los divisores de (k−1)!, no solo los valores de D_k. Las curvas se resuelven con modelo minimal, isomorfismo y `S_integral_points`, que es otro algoritmo.

Resultado: las mismas 5 soluciones disjuntas. Las listas de candidatos coinciden con las del borrador:
- (3,2): a ∈ {−2,−1,0,1,5} y {−2,−1,0,2,3,154}.
- (6,2): con D = 12, 24, 60, 120 se obtienen exactamente las mismas listas de V.
- (4,2): mis s = 11 y s = 21 corresponden a Z = 29 y Z = 109.

Los divisores extra (D = 1, 3, 4, 5, …) no dan ninguna solución nueva.

### Rigor de `integral_points` (tarea 3)
`integral_points(mw_base='auto')` llama a `E.gens()`. Este usa mwrank con `proof=True` (flag global activo) y `sat_bound=1000`, es decir, solo satura hasta p ≤ 1000 si la cota del índice es mayor. Puede tomar los generadores de la base de datos de Cremona si la curva está en ella.

La corrección del resultado depende de tres cosas: (i) que la base sea completa, (ii) que esté saturada, y (iii) el cálculo numérico de logaritmos elípticos y LLL, que no se hace con aritmética de intervalos. El punto (iii) es la práctica estándar (igual que en Magma) y es una advertencia menor.

Resultados en `r3_rigor_curvas.out`, para **todas** las curvas:
- mwrank: `certain=True`, sin contribución de Sha[2]. El rango coincide con el de las notas.
- PARI `ellrank`: r1 = r2 y el **número de puntos independientes devueltos es igual a r2**, con s = 0.
- El rango analítico numérico y el signo de la ecuación funcional son coherentes.
- **Índice de saturación = 1 con `max_prime=-1`**, tanto para la base de mwrank como para la base por defecto.
- Recalculando `integral_points` con la base saturada explícita salen exactamente el mismo número de puntos que en el borrador.

No queda ninguna hipótesis sin demostrar (ni GRH, ni finitud de Sha, ni BSD): el rango queda establecido por un 2-descenso con certificado más puntos explícitos.

Defectos menores en la documentación de esta parte:
1. **"22 curvas" es falso.** Hay 20 cálculos, 19 modelos distintos y 17 clases de isomorfía (r3, primera línea). Es una errata.
2. **`verifica_curvas_pari.py` es más débil de lo que dicen las notas:**
   - Solo exige r1 = r2. Según la documentación de PARI y el comentario en el código de Sage, r1 puede apoyarse en paridad, es decir, en la finitud de Sha, si no se encuentran puntos. Aquí no afecta, porque nº de puntos = r2 en todas las curvas, pero el script no lo comprueba.
   - Las curvas y las listas las saca leyendo la salida de Sage. No las reconstruye de forma independiente.
   - La búsqueda |x| ≤ 3·10⁵ solo sirve de control.
   - La condición `coincide` contiene una disyunción redundante.

### Búsqueda de soluciones que se escapen (tarea 4): **no aparece ninguna**
`r4_busqueda.c` invierte M(m,l) con d recorriendo todos los divisores de (l−1)!, de modo que solo se apoya en F1. Alcance:

| (k,l) | n hasta | soluciones disjuntas encontradas |
|---|---|---|
| (3,2) | 10¹⁰ | M(4,3)=M(13,2) y M(153,3)=M(1363,2) |
| (4,2) | 3·10⁹ | M(3,4)=M(19,2) y M(8,4)=M(43,2) |
| (4,3) | 3·10⁹ | ninguna |
| (6,2) | 1,5·10⁸ (C hasta 3·10⁶, luego gmpy2) | M(1,6)=M(19,2) |
| (6,4) | 1,5·10⁸ | ninguna |

Además aparecen solo las igualdades no disjuntas ya conocidas.

### `busqueda_mixta.py` y la afirmación "Solo cota de búsqueda: n ≤ 4·10⁵, k,l ≤ 8": **ERROR**
El script solo prueba g | mcm(1..l−1), y el docstring lo atribuye por error a Farhi–Kane y Hong–Yang. Pero D_l puede no dividir mcm(1..l−1). Proporción de residuos de m que el script **no cubre** (`r6_busqueda_mixta_check.out`):

| l | m no cubiertos | proporción |
|---|---|---|
| 5 | 3/12 | 25 % |
| 6 | 30/60 | 50 % |
| 7 | 50/60 | ≈ 83 % |
| 8 | 420/420 | 100 % (ningún valor de D_8 divide 420) |

La ventana de m es correcta: 0 fallos para l ≤ 8 y m < 2·10⁵. Por tanto la cota de búsqueda declarada no vale para ningún par con l ≥ 5 en el lado m.

Para l > k esto no tiene consecuencias, porque el Teorema A lo cubre hasta l ≤ 11. Para l < k afecta a (6,5), (7,5), (7,6), (8,5), (8,6) y (8,7). He repetido esos seis pares con todos los divisores de (l−1)! hasta n ≤ 10⁵ y no hay soluciones (`r6_busqueda_mixta_check_N1e5.out`). Entre 10⁵ y 4·10⁵ siguen sin comprobar.

**Gravedad: media** para la sección "Pendiente / abierto". **Nula** para los Teoremas A y B, que no usan este script. Los pares con l ≤ 4 en el lado m, incluidos (5,2), (5,4) y (6,3), no se ven afectados.

## Resumen
- Teorema A, Teorema B, F1, F2, las identidades y las cinco reducciones: correctos. Los he reproducido de forma independiente, con otros modelos y otro algoritmo (`S_integral_points`). Rango y saturación están demostrados sin hipótesis.
- Error: la cota de búsqueda de `busqueda_mixta.py` no es válida para l ≥ 5 (gravedad media, solo en la parte "abierta").
- Erratas y debilidades menores:
  - "22 curvas" (son 20 cálculos y 17 clases de isomorfía).
  - "L=11 en curso" está desfasado.
  - `verifica_curvas_pari.py` no comprueba el número de puntos y no es independiente de Sage.
  - Advertencia genérica: los cálculos numéricos de `integral_points` no están certificados con intervalos.
