# Erdős #677 (longitudes distintas), versión 2: informe del revisor adversarial

Objeto: `articulo/erdos677_longitudes_distintas_v2.tex`, `scripts/{l_mayor_k_v2,puntos_enteros_alta_precision,apendice_curvas,caso_63}.py` y sus salidas. No he modificado ningún archivo existente. Mis scripts y salidas están en este directorio.

| script propio | qué hace | salida |
|---|---|---|
| `v1_teoremaA_python.py` | Teorema A para l ≤ 16 con otro método: M = P_k/D_k, con D_k calculado por la fórmula de valuaciones (sin `lcm`), y m_max por raíz entera | `v1_teoremaA_python_L16.out` |
| `v2_teoremaA.c` | Teorema A para 3 ≤ l ≤ 19 en C: huellas de M mod dos primos de unos 61 bits, ordenación y cruce con la condición n ≤ m−k | `v2_teoremaA_c.out` |
| (script del autor, reejecutado) | `puntos_enteros_alta_precision.py 3000` | `reejecucion_alta_precision_autor.{txt,log}` |
| `v3_precision_y_enumeracion_exacta.py` | Copia del parche con C = ComplexField(3000). Exporta la base que se usa de verdad, H, e_i e intervalos. Enumera **exactamente en Q** todos los Σn_iP_i+T con \|n_i\| ≤ H | `v3_precision_y_enumeracion_exacta.out` |
| `v4_rama_lll.py` | Registra cada iteración de la reducción LLL de Sage y si se entra en la rama `d_L_0 = 10*(T**2*Q)` | `v4_rama_lll.out` |
| `v5_reduccion_correcta.py` | Rehace la reducción LLL con el lema correcto y vuelve a enumerar exactamente con las cotas corregidas | `v5_reduccion_correcta.out` |
| `v6_apendice.py` | Contrasta el apéndice y la Tabla 1, leídos del .tex, con cálculo propio | `v6_apendice.out` |
| `v7_busqueda_abiertos.c` | Búsqueda directa propia para (5,2), (5,3), (5,4) hasta n ≤ 3·10⁷ y (6,3) hasta n ≤ 2,5·10⁶ | `v7_busqueda_abiertos_full.out` |
| `v8_caso63.py` | Caso (6,3): lisura, 9 puntos, cubos, rangos (mwrank y ellrank) | `v8_caso63.out` |

---

## 1. Lema F3, nueva cota del Teorema A y `l_mayor_k_v2.py`: **correcto**

**Prueba del Lema F3.** Es correcta. Para p^e ≤ k hay al menos ⌊k/p^e⌋ ≥ 1 múltiplos, así que el término e-ésimo de F2 es ≥ ⌊k/p^e⌋ − 1. Para p^e > k el término es ≥ 0 = ⌊k/p^e⌋. Sumando se obtiene v_p(k!) − #{e : p^e ≤ k} = v_p(k!) − v_p(L_k). La igualdad en n = 0 también es correcta. Por tanto la divisibilidad (y no solo la desigualdad) queda probada.

**Teorema A.** La prueba es correcta:
- P_k(n) ≤ m^k, y la desigualdad es estricta para k ≥ 2.
- M(m,l) ≥ P_l(m)/(l−1)! > m^l/(l−1)!.
- De ahí m^(l−k) < (l−1)!L_k/k!, y para l = k+1 queda m < L_k.

Casos borde: m ≥ n+k ≥ k ≥ 2, y n = 0 está incluido. El comentario sobre (10,11) también es correcto (10! = 3628800, L_10 = 2520). El argumento para k = 2 es correcto.

**Script del autor.** Revisado:
- Recorre exactamente k ≤ m con m^(l−k)·k! < (l−1)!·L_k. La condición es entera y exacta.
- En el paso m añade M(m−k,k), así que el conjunto contiene M(n,k) para 0 ≤ n ≤ m−k cuando se prueba M(m,l).
- No falta ni sobra ningún par.
- Las cotas "m < X" de las salidas coinciden con las mías.

**Comprobación independiente.**
- En Python (l ≤ 16) y en C (l ≤ 19): no hay ninguna coincidencia con n ≤ m−k.
- Los recuentos coinciden: 1 150 724 para l ≤ 16; 1 874 602 para l ≤ 17; 24 524 770 para l ∈ {18,19}.
- Mi programa en C examina 3 valores de m de más, por redondeo logarítmico en la frontera de (2,3), (11,12) y (15,16). Es un superconjunto, así que no afecta al resultado.
- Las únicas coincidencias de huella corresponden a bloques solapados.

Sin objeciones.

## 2. Control de precisión: **la precisión queda bien tratada, pero aparece una laguna de rigor (grave para la afirmación de rigor, no para el resultado)**

### 2a. Lo que sigue a 53 bits tras el parche (todo inocuo aquí)

| cantidad | precisión tras el parche | efecto |
|---|---|---|
| `C = ComplexField()` (e1, e2 complejos si disc < 0) | 53 bits | Solo fija el extremo x1 de la búsqueda directa. He comparado todos los intervalos a 53 y 3000 bits y son **idénticos** en los 20 casos (`v3`). |
| `CPS_height_bound` / `silverman_height_bound` | 53 bits | Solo determina x_bound, que fija la precisión de la enumeración final. No es un filtro. |
| `integral_points_with_bounded_mw_coeffs` | RealField(2·log₂ x_bound) | **No es aritmética exacta.** Para rango ≥ 2 o H > 10 suma los puntos en coma flotante y redondea x. El artículo dice "enumerated with exact arithmetic over Q": es falso para 16 de las 20 ecuaciones. |

Todo lo demás pasa realmente a 3000 bits, porque `R` se busca en los globales del `exec`:
- raíces e_i si disc > 0;
- π, e y la constante 2.14;
- periodos, logaritmos elípticos y alturas (de los puntos y de la curva);
- la matriz de alturas y sus autovalores, y `lll_reduce`;
- las constantes c1 a c10, la cota inicial y la reducción.

Nota menor: en esta versión de Sage `elliptic_logarithm` usa por defecto 100 bits, no 53.

**Resultado.** He reejecutado el script del autor y la salida es idéntica a `salidas/salida_alta_precision.txt`, incluido 22 → 23 en los dos casos con A = 2. Mi enumeración **exacta en Q** con la H de 3000 bits, en la base que usa realmente el algoritmo, más la búsqueda directa y el cierre por torsión, reproduce exactamente los puntos de Sage en los 20 casos (`v3`).

### 2b. Laguna nueva y más seria: la reducción LLL de Sage no es un argumento válido

No es un problema de precisión. Está en el código, idéntico en `integral_points` y en `S_integral_points`:

1. **Lema mal aplicado.** Sage calcula `c1_LLL = max ||b1||/||b_i*||` sin elevar al cuadrado y toma d(L,0)² ≥ ||b1||²/c1_LLL = ||b1||·min||b_i*||. La cota válida (Cohen, Cor. 2.3.17; de Weger) es min||b_i*||². La de Sage es mayor o igual, es decir, demasiado optimista.
2. **Rama inventada.** Si d_L_0 < T²+Q, el lema no es aplicable. Sage no aumenta c: sustituye `d_L_0 = 10*(T**2*Q)`, un valor arbitrario, y sigue reduciendo. `v4_rama_lll.out` muestra que esto ocurre **en todas las iteraciones de las 15 ecuaciones de rango ≥ 2**: 50 iteraciones, incluida la primera, que baja de 10³⁸ o 10⁵⁸. Así que **las cotas H de esas 15 ecuaciones, que son las que da el apéndice, no están demostradas**. En las 5 de rango 1 no se entra en la rama, pero sigue aplicando el error 1.
3. **T supone |ψ_i| ≤ ω₁/2.** Con `T = (1 + 3/2·r·H)/2` se da por hecho que los logaritmos están en [−ω₁/2, ω₁/2]. Sin embargo |ψ_i|/ω₁ llega a 0,83 (por ejemplo en (6,4) con D = 120, D' = 6).
4. **La torsión no entra en el retículo.** Solo se usa ω₁, sin tratar ψ(T). Afecta a las curvas con torsión 2 y 3.

**Corrección (`v5`).** Tomo de Sage, a 3000 bits, solo c2, c5, la cota inicial, los ψ_i y ω₁. Después:
- uso d(L,0)² ≥ min||b_i*||² con Gram–Schmidt exacto en Q;
- exijo d² > Q+T², aumentando C por factores de 10 cuando no se cumple;
- acoto |x₀| explícitamente;
- trato la torsión multiplicando por su exponente g.

Las cotas corregidas son:

| caso | H Sage (3000 bits) | H corregida |
|---|---|---|
| (3,2) D=1 | 10 | 9 |
| (3,2) D=2 y (4,3) D=2, D'=1 | 23 | 22 |
| (4,2) D=2 | 7 | **9** |
| (4,2) D=6 | 7 | **8** |
| (4,3) D=2, D'=2 | 19 | 18 |
| (4,3) D=6, D'=1 | 7 | **8** |
| (4,3) D=6, D'=2 | 4 | 3 |
| (6,2) D=12 | 6 | 6 |
| (6,2) D=24 | 7 | **8** |
| (6,2) D=60 | 7 | **8** |
| (6,2) D=120 | 9 | **11** |
| (6,4) D=12, D'=2 | 7 | **8** |
| (6,4) D=12, D'=6 | 6 | **7** |
| (6,4) D=24, D'=2 | 10 | **12** |
| (6,4) D=24, D'=6 | 7 | **9** |
| (6,4) D=60, D'=2 | 9 | **11** |
| (6,4) D=60, D'=6 | 7 | 7 |
| (6,4) D=120, D'=2 | 8 | **9** |
| (6,4) D=120, D'=6 | 9 | **10** |

**Con las cotas corregidas, la enumeración exacta en Q no da ningún punto entero nuevo en los 20 casos.** El Teorema B se mantiene.

**Residuo no auditado.** Mi corrección acepta la cota inicial de Sage: las constantes c1 a c10 de Cohen §8.7, la normalización de alturas y la desigualdad |ψ(P)| ≤ c5·exp(−c2N²/2) para x grande. No he verificado esas constantes contra la fuente.

**Lo que hay que cambiar en el texto.** La frase "No hypothesis … is used" y la descripción del método dan por bueno un código que no aplica correctamente el lema de reducción. Hay que:
- describir una reducción correcta (como `v5`, o con Magma/PARI) y usar sus cotas;
- reescribir "exact arithmetic over Q";
- matizar la comprobación (i): `S_integral_points` comparte este mismo código defectuoso, así que no es independiente respecto de este fallo.

**Gravedad.** Alta para el rigor declarado del texto. Nula para la lista de soluciones, dado `v5` y aceptando la cota inicial de Sage.

## 3. Apéndice: **correcto en los datos; dos imprecisiones (leves)**

`v6_apendice.out`, leyendo la tabla directamente del .tex. En las 20 filas:
- el modelo [a2,a4,a6] es el correcto;
- |T| es correcto;
- los generadores están en la curva, su número es r y la saturación con `max_prime=-1` da índice 1;
- los puntos enteros recalculados coinciden con el JSON;
- **los x listados son exactamente {ξ/A : ξ ≡ 0 mod A}**;
- en la Tabla 1, el modelo minimal, el conductor, las etiquetas presentes y el rango son correctos;
- hay 19 modelos distintos y 17 clases.

Imprecisiones:
- **H no es "the reduced bound … in this basis".** La cota se refiere a la base interna tras `point_preprocessing` (subgrupo de E⁰(ℝ), con 2P si el generador está en el óvalo) y `lll_reduce`. Coincide con la base listada solo en 3 de los 20 casos (`v3`). Además, en 15 casos H no está demostrada (punto 2b); las cotas correctas están en `v5`.
- **Pie de la Tabla 1.** Dice "Labels are given when the curve is in Cremona's database". Faltan etiquetas porque el entorno solo tiene la base reducida (conductor ≤ 9999). Las curvas de conductor 17525, 26200, 36252, 44100 y 232425 están dentro del rango de las tablas completas de Cremona (N < 500 000), así que tienen etiqueta; solo 2838600 queda fuera. Es una errata leve.

## 4. Caso (6,3): **correcto**, con dos matices de redacción

Lo comprobado (`v8_caso63.out`):
- Las 8 cúbicas proyectivas son lisas.
- Tienen exactamente los 9 puntos afines indicados.
- D/D' ∈ {6, 12, 24, 30, 60, 120} nunca es un cubo, así que de los tres puntos del infinito D'V³ = Du³ solo uno es real y ninguno es racional.
- Las ranks son 3, 3, 1, 3, 4, 4, 4, 4 (mwrank seguro y `ellrank` [r,r]), dentro del rango 1–4 que da el texto, como en `salida_caso_63.txt`.
- Las identidades W = 3V+10 y (W−10)(W+2)(W+8) son correctas.
- Mi búsqueda directa (`v7`) confirma "ninguna" hasta n ≤ 2,5·10⁶, y solo M(2,5) = M(19,2) para (5,·) hasta 3·10⁷.
- He comprobado con Singular el "higher genus" de (5,3) y (6,5) en las muestras: géneros 4 y 10.

Matices:
- "do not map to (S-)integral points" debería ser "need not map".
- La referencia [st] (Acta Arith. 1994) trata modelos de Weierstrass. Para cúbicas generales lo apropiado es Stroeker–Tzanakis, *Computing all integer solutions of a genus 1 equation*, Math. Comp. 72 (2003).

## 5. Lectura del texto v2

**(a) Gravedad media-alta.** La sección 4 afirma:
- que la enumeración final es exacta en Q;
- que "every real quantity" se calcula a 3000 bits (quedan las del punto 2a, inocuas);
- implícitamente, que la reducción de Sage es válida.

Ver los puntos 2a y 2b.

**(b) Gravedad media.** "Every computational claim was checked by an independent re-implementation" es exagerado:
- la reejecución a 3000 bits es el mismo código;
- la comprobación (i) comparte la rutina de reducción;
- el programa C de las búsquedas de la sección 5 no está en `scripts/`.

**(c) Errata, leve.** En la sección 5, para (5,4) la ecuación debe ser Z² = (D'/D)P₅ + 1 con la convención D ∈ 𝒟_k (lado n) y D' ∈ 𝒟_l. El texto pone D/D'. En (4,3) la convención es correcta porque allí Z está en el lado n.

**(d) Leve.** El resumen habla de "twenty elliptic curves". Son 20 ecuaciones, 19 modelos y 17 clases, como dice la sección 4.

**(e) Leve.** El apéndice dice "the reduced bound H … in this basis" (ver el punto 3).

**(f) Comprobado sin problemas.** Valores de las 7 soluciones y de los ejemplos solapados, conteos de m, L₁₇ = L₁₈ = 12252240, la cifra 3628800, las cotas 22 → 23 y la reproducibilidad de las salidas.

**(g) No revisado por no ser nuevo.** La atribución exacta a Macleod–Barrodale de la lista de pares y el contenido de la Observación sobre Cambie.

## Veredicto

| punto | veredicto |
|---|---|
| 1. Lema F3, Teorema A, script y salidas | **Correcto**. Reproducido de forma independiente hasta l ≤ 19. |
| 2. Precisión | **Correcto** en lo que se pretendía: no quedan cantidades a 53 bits que afecten. **Laguna grave en el rigor**: la reducción LLL de Sage aplica mal el lema y usa una rama arbitraria en todas las iteraciones de rango ≥ 2, y la enumeración final no es exacta. Corregido en `v5` + enumeración exacta: mismos puntos, Teorema B intacto, salvo la cota inicial de Sage, no auditada. Hay que reescribir la sección 4 y la columna H. |
| 3. Apéndice | **Correcto** en los datos. Imprecisiones leves: la base a la que se refiere H y las etiquetas de Cremona. |
| 4. Caso (6,3) | **Correcto**. Matices leves de redacción y de cita. |
| 5. Texto | Errores en la sección 4 (punto 2). Exageración media en los agradecimientos. Errata leve D/D' en (5,4). Imprecisiones leves. Sin errores matemáticos en lo nuevo de las secciones 2, 3 y 5. |
