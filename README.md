# Equal lcm of blocks of consecutive integers of different lengths (Erdős #677, variant)

Code and data for the preprint *Equal least common multiples of blocks of consecutive integers of different lengths* (P. Boente, draft v3, December 2026).

- `articulo/` — LaTeX source and PDF (`a_pdf.py` renders without LaTeX via pandoc + headless Chrome).
- `cota_inicial/` — explicit initial bound N < 10^62 from Silverman (1990) and David (1995, Théorème 2.1), with no SageMath constants: `cota_inicial_david.py`, its output, `constantes_propias.json` (per-curve constants fed to the reduction) and the LaTeX section of the paper.
- `scripts/`
  - `l_mayor_k_v2.py` — Theorem A (no solutions for 2 ≤ k < l ≤ 19). Pure Python.
  - `genero1.py` — reductions of Theorem B to 20 Weierstrass equations and candidate filtering (SageMath).
  - `apendice_curvas.py` — ranks, generators, saturation, torsion, integral points (data of the appendix).
  - `reduccion_lll_corregida.py` — corrected LLL reduction (de Weger lemma, exact Gram–Schmidt, torsion) and exact enumeration; arguments `salida [PREC] [START] [CONST]`; with `CONST=cota_inicial/constantes_propias.json` it uses only the constants derived in `cota_inicial/` (output `salidas/salida_reduccion_lll_constantes_propias.txt`).
  - `puntos_enteros_alta_precision.py` — SageMath's `integral_points` re-run at 3000 bits.
  - `verifica_curvas_pari.py` — PARI `ellrank` cross-check and direct search.
  - `caso_63.py` — Weierstrass models and ranks for the open case (6,3).
  - `busqueda_mixta.py`, `busqueda_directa_u128.c` — direct searches.
- `salidas/` — outputs (files prefixed `OBSOLETA_` are superseded and must not be cited).
- `notas_prueba.md` — working notes on the proofs (Spanish).
- `revision/`, `revision_v2/` — independent re-implementations and adversarial review reports (Spanish).

Software: SageMath 10.8 (passagemath 10.8.15), PARI/GP 2.19.1, eclib/mwrank, Python 3.13.
Install: `python3 -m venv v && . v/bin/activate && pip install passagemath-standard`.

AI assistance: computations and drafting were done with the assistance of Claude (Anthropic); see the acknowledgement in the paper.

License: MIT (code and data). The paper is © the author.
