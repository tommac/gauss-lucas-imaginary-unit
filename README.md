# A universal Gauss–Lucas characterization of the imaginary unit and the complex plane

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24903429.svg)](https://doi.org/10.5281/zenodo.24903429)

## Abstract

Why must a proper extension of the real numbers introduce a square root of $-1$, rather than a nilpotent dual unit ($\varepsilon^2 = 0$), a hyperbolic split-complex unit ($j^2 = +1$), or a higher-dimensional algebra? Classical characterizations of $\mathbb{C}$ (Frobenius, Hurwitz, Pontryagin, and Mazur–Gelfand) presuppose division-algebra invertibility, associativity, finite dimensionality, or a multiplicative norm or topology. We give an algebraic-geometric characterization of the relation $i^2 = -1$ among all unital $\mathbb{R}$-algebras—assuming no associativity, no commutativity, no absence of zero divisors or nilpotents, no norm or topology, and no finite-dimensionality hypothesis. For any unital $\mathbb{R}$-algebra $A$ with $1_A \neq 0$ and any $a_1, a_2, a_3 \in A$, let $\mathcal{C}(a_1, a_2, a_3)$ denote the zero set of the symmetrized cubic derivative $\frac{1}{2}\sum_{m \neq n}(w - a_m)\cdot(w - a_n)$. We prove that $\emptyset \neq \mathcal{C}(a_1, a_2, a_3) \subseteq \operatorname{conv}\{a_1, a_2, a_3\}$ holds for all $a_1, a_2, a_3 \in A$ if and only if either $A = \mathbb{R}\cdot 1_A$ or $\dim_{\mathbb{R}} A = 2$ with a generator $i \in A$ satisfying $i^2 = -1_A$, so that $A \cong \mathbb{C}$. The converse is proved without invoking the Fundamental Theorem of Algebra. Moreover, the theorem is doubly sharp: for quadratic polynomials the property holds in every unital $\mathbb{R}$-algebra, whereas for cubics weakening universal containment to existential containment $\mathcal{C}(a_1, a_2, a_3) \cap \operatorname{conv}\{a_1, a_2, a_3\} \neq \emptyset$ admits both the dual numbers $\mathbb{R}[\varepsilon]/(\varepsilon^2)$ and the split-complex numbers $\mathbb{R}[j]/(j^2 - 1)$, while still excluding $\mathbb{R}^3$, the quaternions $\mathbb{H}$, and the octonions $\mathbb{O}$.

## What was done

- An algebraic-geometric rigidity theorem (Theorem 1) proving that an arbitrary unital real algebra A (without assuming associativity, commutativity, division, norm, topology, or finite dimensionality) satisfies the universal cubic Gauss-Lucas property if and only if A is isomorphic to R or C, forcing the existence and uniqueness up to sign of i in A with i^2 = -1 whenever dim_R A >= 2.
- Three purely algebraic elimination steps on symmetric cubic formal derivatives: nilpotents and unequal square roots ruled out by balanced triples (a, -a, 0); quadraticity u^2 in R u + R 1_A forced on anchored triples (0, 1_A, u); and completion of the square plus square-root uniqueness forcing dim_R A <= 2 and i^2 = -1_A, paired with an FTA-free converse proof on C.
- Sharpness across degree, quantifier, and dimension (Theorem 2): degree d = 2 holds in every real vector space; both the dual numbers R[eps]/(eps^2) and split-complex numbers R[j]/(j^2 - 1) satisfy existential cubic Gauss-Lucas unconditionally while failing the universal law; and R^n (n >= 3), the quaternions H, and the octonions O fail even existential cubic Gauss-Lucas inside the affine hull of three roots.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~1 second) checking the anchored-triple quadraticity identity, normalized critical branch u_-(s), 20,000 triples in dual and split-complex numbers, and exact rational quaternionic counterexamples. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026gausslucas,
  author = {Maciejewski, Tom},
  title  = {A universal {Gauss}–Lucas characterization of the imaginary unit and the complex plane},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24903429},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
