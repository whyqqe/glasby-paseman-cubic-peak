# A unique peak for cubed binomial sums at every positive integer weight

**Hanyong Wang**

For every integer row m ≥ 2 and integer weight a ≥ 1, the generalized
Glasby–Paseman sequence with exponent 3 is strictly unimodal. Its maximizing
index is one of floor(a(m+1)/(2a+1)) and the next integer. This proves the
exponent-3 case of [Byun and Poznanović, Conjecture 1.1(c)](https://arxiv.org/abs/2604.14639).

- [Manuscript](cubic-peak.md)
- [Exact coefficient and boundary checks](cubic.py)
- [Independent integer coefficient check](cubic_integer.py)
- [Lean arithmetic lemmas](CubicObstruction.lean)

The full proof combines inequalities, a rational telescoping identity, and
finite exact checks. The Lean source verifies arithmetic lemmas used in the
congruence obstruction. Full theorem formalization is outside the scope of
that Lean source.

Run the checks with Python 3 and assertions enabled. The first command
requires SymPy. The second uses only the Python standard library.

```sh
python cubic.py
python cubic_integer.py
```
