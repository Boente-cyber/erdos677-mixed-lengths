# Revisión adversarial de la cota inicial (Proposición `prop:N0`, `cota_inicial_david.py`)

Fecha: 2026-12-06. Entorno: Sage 10.8 (passagemath) y PARI 2.19, sin Magma.

Archivos de esta carpeta:
- `salida_reejecucion.txt`: reejecución del script revisado. La salida coincide línea a línea con `salida_cota_inicial_david.txt` y pasan todas las aserciones (8,6 s).
- `revision_cota.py` y `salida_revision.txt`: comprobaciones propias con variantes pesimistas (unos 40 min).
- `ovalo.py` y `salida_ovalo.txt`: enumeración propia del óvalo acotado, sin `integral_points`.

## Veredicto global

No he encontrado ningún error que invalide la proposición. Todas las desigualdades se cumplen en las 20 curvas, también con constantes deliberadamente empeoradas. La cota 10^62 < 10^300 está demostrada con un margen enorme, **siempre que el enunciado del teorema de David transcrito de Julsgaard sea correcto**. Ese es el único punto que no he podido cotejar literalmente con la fuente original (véase el punto 1). Su estructura sí queda corroborada, y el margen absorbe errores muy grandes en las constantes: la constante C puede multiplicarse por 10^474 y la cota sigue por debajo de 10^300.

## 1. Teorema de David (Mém. SMF 62, 1995, Théorème 2.1)

**Acceso a la fuente.** No he podido obtener un texto fiable del original.
- La descarga directa del PDF desde numdam.org y desde smf.emath.fr la bloquea el proxy (403).
- WebFetch sí lee el PDF de numdam (https://www.numdam.org/item/10.24033/msmf.376.pdf), pero la capa OCR está muy dañada en las fórmulas del teorema. Además, la herramienta no permite citas de más de 125 caracteres.

**Lo que sí he podido confirmar en el OCR del original:**
- El marco coincide con el de la transcripción: K de grado D, curvas y² = 4x³ − g₂x − g₃, τ_i en el dominio fundamental y forma lineal L(z) = β₀z₀ + … + β_k z_k con coeficientes en K. El vector es v = (1, u₁, …, u_k).
- Los puntos son γ_i = (1 : ℘(u_i) : ℘'(u_i)) ∈ E_i(K), «ou tels que u_i soit un pôle de ℘_i», en cuyo caso γ_i = (0, 0, 1). Por tanto el periodo ω entra legítimamente como u_{r+1} con γ_{r+1} = (0:0:1).
- La condición (1) relaciona D log B con log V₁, y V₁ ≥ … ≥ V_k. Una observación del propio David dice que (1) «n'est pas véritablement essentielle».
- La condición (2) empieza por log B ≥ max{eh, …}.
- La conclusión tiene forma de dicotomía: si log|L(v)| < −C·D^{…}(log B + log DE)(log E)^{−2k−1}(log log B + h + log DE)^{…}∏ log V_i, entonces L(v) = 0, y existe un subgrupo algebraico H con v en su espacio tangente y contenido en ker L. Por tanto **basta L(v) ≠ 0**: no hace falta independencia lineal de los u_i sobre Q.
- La altura h es un máximo con el 1, h(1:g₂:g₃) y h(j). El agrupamiento exacto de estos términos es dudoso en el OCR.
- La altura de Néron–Tate ĥ es un límite normalizado. El denominador no se lee.

**Sin confirmar literalmente:** la forma exacta de (3) y (4), el exponente de D, el exponente k+1 y la constante C = 2,9·10^{6k+6}·4^{2k²}(k+1)^{2k²+9k+12,3}. En el OCR solo se leen fragmentos de C (C = C₁ = 2,9·10^…), que son compatibles con esa fórmula.

**Corroboración independiente.** La transcripción de Stroeker–Tzanakis (Acta Arith. 67, 1994, apéndice; leída vía scispace) da el caso particular K = Q con k = r+1 logaritmos. El periodo real ω hace de u₀ con R₀ = O, la conclusión se exige solo «if L ≠ 0», y (3) y (4) tienen exactamente la forma de la transcripción con D = 1: A_i ≥ max{ĥ, h_E, 3π|u_i|²/(|ω₁|² Im τ)} y e ≤ E ≤ min e|ω₁|√(A_i Im τ)/(|u_i|√(3π)). Los exponentes son (log E)^{−2k−1} y (log log B + log E + h_E)^{k+1}. Su constante (versión de preprint), 2·10^{7k+8}(√2 e)^{2k²}(k+1)^{4k²+10k}, es mayor que la de Julsgaard: 10^{79,6} frente a 10^{69,8} para k = 3, y 10^{127,7} frente a 10^{105,9} para k = 4.

**Aplicación con D = 1, k = r+1, E = e.** Compruebo las condiciones:
- (1) se cumple porque log B ≥ log V.
- (2) se cumple porque h(gn_i) ≤ log(gN) y h(m₀) ≤ log(g(rN+1)/2) ≤ log(grN), ambos ≤ log(2grN) ≤ L₀ + log N, y además L₀ ≥ eh.
- (3) se cumple porque log V ≥ Θ_E, h y (3/2)M_ii.
- Con E = e, (4) equivale término a término al tercer término de (3) con D = 1.
- L(v) = g·u(P) ≠ 0.

Veredicto: **correcto, condicionado a la transcripción**. Que la fuente original no esté cotejada literalmente es una laguna documental de gravedad baja, porque el margen numérico es enorme (punto 4).

**Robustez frente a otras lecturas** (en `revision_cota.py`, apartado F):
- h = h(1:g₂:g₃) + h(j), que es cota superior de h(1:g₂:g₃:j) y de cualquier agrupamiento razonable de los términos;
- ĥ_D ≤ 3ĥ_Sage, el doble de holgura de la que usa la prueba;
- U_E + 5 en lugar de U_E;
- la constante de Stroeker–Tzanakis 1994.

Con todas estas variantes a la vez, d ≤ 74. Con las tres primeras y la C de Julsgaard, d ≤ 63. Aunque el teorema dijera B en lugar de log B en el factor lineal, saldría N ≲ C·e^{L₀}·polylog/λ ≈ 10^{170}, todavía < 10^300 (estimación grosera).

Normalización de ĥ_D. Con ĥ_D = lim n^{−2} h(1:x:y) se tiene ĥ_D = 3ĥ_Silverman = (3/2)ĥ_Sage. La desigualdad ≤ (3/2)ĥ_Sage de la prueba es correcta (de hecho es una igualdad). Es numéricamente irrelevante: (3/2)M_ii ≤ 4, mientras que Θ_E está entre 75 y 102.

## 2. Silverman (Math. Comp. 55, 1990, Thm 1.1)

El PDF de la AMS está bloqueado (robots), y la copia de scispace tiene un OCR dañado. De ella se confirma:
- la hipótesis: ecuación de Weierstrass con coeficientes enteros;
- la definición de μ(E) = h(Δ)/12 + h_∞(j)/12 + ½h_∞(b₂/12) + ½log 2*;
- la cota superior ĥ − ½h(x) ≤ μ + 1,07, con la normalización de Silverman (ĥ = ½·ĥ_Sage) y la altura absoluta;
- el término −0,973 de la cota inferior.

El coeficiente de h(j) en la cota inferior es ilegible en el OCR. Sage y mwrank usan −h(j)/24 y 0,961 (corrección de Bremner). Usar 0,973 es más débil, luego seguro.

La normalización ĥ_Sage = lim h(ξ(mP))/m² = 2ĥ_S está bien comprobada numéricamente.

La cota inferior L_E solo interviene en la caja de la matriz de alturas. Rehice λ* con 12 duplicaciones y L_E − 20 − h(j), lo que cubre incluso una lectura −h(j)/2, y con U_E + 5. Sale λ* ≥ 0,0400 (mínimo) y la matriz de Sage sigue dentro de la caja.

Veredicto: **correcto**. U_E solo entra aditivamente y es robusto.

## 3. Revisión paso a paso

| Paso | Veredicto | Comentario |
|---|---|---|
| |u(P)| ≤ √2 ξ^{−1/2} para ξ > X₁ | correcto | f(t) ≥ t³/2 para t ≥ 2(\|a₂\|+\|a₄\|+\|a₆\|). El cambio x = ξ + a₂/3, y = 2η da dx/y = dξ/(2η), comprobado con la identidad polinómica. Numéricamente, el cociente \|u\|/(√2ξ^{−1/2}) vale ≤ 0,7071 en los puntos enteros con ξ > X₁. |
| Puntos con ξ ≤ X₁ | correcto | Cota de Cauchy: e₁ ≥ −(1 + max\|a_i\|) ≥ −X₁, luego h(ξ) ≤ log X₁ y λN² ≤ log X₁ + U_E. No usa búsqueda. Con los puntos enteros conocidos, max N con ξ ≤ X₁ está entre 1 y 6, siempre ≤ N_small (entre 2 y 15). |
| Puntos del óvalo | fuera del alcance de la proposición | Solo trata E⁰(R). En el artículo los puntos del óvalo se tratan por búsqueda directa. La rehice de forma independiente (`ovalo.py`, intervalo [e₃, e₂] completo): coinciden con Sage en las 12 curvas con dos componentes. |
| Base y descomposición P = Σn_iP_i + T | correcto | El argumento de índices es correcto. He comprobado además que la base de la cota es **idéntica** a la que obtiene el parche de `reduccion_lll_corregida.py`, en las 20 curvas. |
| Certificación de λ* | correcto | Caja con radio de Frobenius ρ y menores principales exactos de M₀ − (λ+ρ)I > 0, luego M − λI ⪰ 0 (‖M − M₀‖₂ ≤ ‖·‖_F ≤ ρ). Rehecho con constantes pesimistas. |
| ĥ_D ≤ (3/2)ĥ_Sage | correcto | Véase el punto 1. |
| Periodos e Im τ | correcto | c(m) ≥ 0 y \|q\|^{−1} ≤ \|j\| + c₀. Recalculé c₀ = j(i√3/2) − e^{π√3} = 2078,813 con `elliptic_j`, independiente de los productos del script. Reduje τ por mi cuenta: Im τ (real) está entre 0,87 (≥ √3/2 = 0,866) y 1,39, y siempre ≤ Y. El tercer término real de (3) está entre 7,6 y 48,4, siempre ≤ Θ_E (75–102). Además max\|u_i\|/ω ≤ 0,457. ω ≤ 2\|ω_j\| ≤ 2\|τ\|\|ω₁\| es correcto. |
| \|m₀\| ≤ g(rN+1)/2 | correcto | Usa \|u(P)\|, \|u_i\| ≤ ω/2 por la elección del representante. |
| Elección de B, V_i, E | correcto | Véase el punto 1. |
| Monotonía y cierre | correcto | Φ'/Φ ≤ 1/(L₀+t+1) + (r+2)/((L₀+t)(log(L₀+t)+h+1)) ≤ (r+3)/(L₀+t) < 2, porque h ≥ 1 y L₀ > (r+3)/2 (aserción del script). Como G₀ > 0, G e^{−2t} es decreciente. La comparación en d_E se hace con intervalos (RIF, «>» certero). |

Errores menores de redacción, sin efecto:
- La tabla del .tex redondea bien.
- En el teorema transcrito, «h» denota a la vez la altura de Weil y la constante max{1, …}. Conviene llamar h_E a la segunda.

## 4. Margen respecto de 10^300

- d_E según el enunciado: 26–62 (máximo 62 para los dos modelos de rango 3), lo que reproduce la tabla.
- Variante pesimista (h = h(1:g₂:g₃) + h(j), U + 5, ĥ_D ≤ 3ĥ, λ* pesimista): d ≤ 63.
- Con la constante de Stroeker–Tzanakis 1994: d ≤ 74.
- Factor admisible sobre C manteniendo d ≤ 300: al menos 10^474 en todas las curvas (10^474 en rango 3, ≥ 10^514 en rango 2, ≥ 10^546 en rango 1).

Conclusión: **la cota N < 10^300 queda demostrada**, salvo por la fidelidad de la transcripción del teorema de David, y cualquier error plausible de constantes o exponentes cabe en el margen.

## 5. Qué sigue dependiendo de algo no verificado

1. El texto literal del Théorème 2.1 de David. Está verificado en su estructura y corroborado con Stroeker–Tzanakis 1994, pero no cotejado símbolo a símbolo. Recomiendo que alguien con acceso al PDF de numdam compruebe (3), (4), la potencia k+1 y la constante C.
2. La reducción (`reduccion_lll_corregida.py`), ajena a la proposición, sigue tomando de Sage c₂ y c₅, además de los logaritmos elípticos numéricos a 3000 bits. He comprobado (apartado G):
   - c₅^Sage ≥ √2·e^{U_E/2} en las 20 curvas, así que la cota superior que usa la reducción se deduce de la certificada aquí para ξ > X₁;
   - c₂^Sage coincide con el λ_min numérico, y λ* certificado ≤ c₂ (diferencia relativa < 1 %);
   - N_small ≤ H_final en las 20 curvas, así que los puntos con ξ ≤ X₁ quedan cubiertos por la enumeración final sin depender de la búsqueda directa de Sage.

   Para cerrar formalmente la cadena, basta rehacer la reducción con c₂ := λ* y c₅ := √2·e^{U_E/2}. El efecto sobre H es despreciable.
3. Observación lateral, no verificada: la fórmula de Sage para su cota inicial usa el factor (2/e)^{2n²}, mientras que la lectura de Stroeker–Tzanakis 1994 que obtuve muestra (√2·e)^{2n²}. Si la segunda es la correcta, las cotas b = 22, 38, 58 de Sage podrían ser demasiado pequeñas, lo que refuerza la conveniencia de sustituirlas por esta proposición. No lo he podido confirmar en la fuente.

## Fuentes consultadas
- [numdam: David 1995 (ficha)](https://www.numdam.org/item/MSMF_1995_2_62__1_0/) y [PDF](https://www.numdam.org/item/10.24033/msmf.376.pdf), solo con OCR dañado.
- [Stroeker–Tzanakis 1994 (scispace)](https://scispace.com/pdf/solving-elliptic-diophantine-equations-by-estimating-linear-399iebryam.pdf), apéndice con el caso particular del teorema de David.
- [Silverman 1990 (scispace)](https://scispace.com/pdf/the-difference-between-the-weil-height-and-the-canonical-yxtav121kp.pdf), con OCR parcial; [AMS](https://www.ams.org/journals/mcom/1990-55-192/S0025-5718-1990-1035944-5/), bloqueado.
- [Stroeker–Tzanakis 2003 (repub.eur.nl)](https://repub.eur.nl/pub/60849/S0025-5718-03-01497-2.pdf), que no enuncia el teorema.
- Código fuente de Sage: `silverman_height_bound` e `integral_points`.
