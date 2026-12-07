# A universal Gauss–Lucas characterization of the imaginary unit and the complex plane

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24956656.svg)](https://doi.org/10.5281/zenodo.24956656)

## Abstract

Classical characterizations of the complex numbers $\mathbb{C}$ among real algebras (Frobenius, Hurwitz, Pontryagin, and Mazur–Gelfand) presuppose division-algebra invertibility, associativity, finite dimensionality, or a multiplicative norm or topology. For any unital $\mathbb{R}$-algebra $A$ with $1_A \neq 0$ (not assumed associative, commutative, division, normed, or finite-dimensional) and any prescribed triple $(a_1, a_2, a_3) \in A^3$, let $\mathcal{C}(a_1, a_2, a_3)$ denote the zero locus of the symmetrized binary-product operator $D_{\mathrm{sym}}(w; a_1, a_2, a_3) := \frac{1}{2}\sum_{m \neq n}(w - a_m)\cdot(w - a_n)$. We prove that $\emptyset \neq \mathcal{C}(a_1, a_2, a_3) \subseteq \operatorname{conv}\{a_1, a_2, a_3\}$ holds for all $a_1, a_2, a_3 \in A$ if and only if either $A = \mathbb{R}\cdot 1_A$ or $\dim_{\mathbb{R}} A = 2$ with a generator $i \in A$ satisfying $i^2 = -1_A$ ($A \cong \mathbb{C}$); the forward proof uses only balanced-triple line containment and anchored-triple plane intersection (without barycentric positivity), and the converse avoids the Fundamental Theorem of Algebra. For degree $2$ the analogue holds in every unital $\mathbb{R}$-algebra, whereas weakening universal to existential cubic containment $\mathcal{C}(a_1, a_2, a_3) \cap \operatorname{conv}\{a_1, a_2, a_3\} \neq \emptyset$ admits the dual numbers $\mathbb{R}[\varepsilon]/(\varepsilon^2)$ (and every square-zero extension $\mathbb{R} \oplus V$ with $V^2 = 0$) as well as $\mathbb{R}[j]/(j^2 - 1)$, while excluding $\mathbb{R}^3$, the quaternions $\mathbb{H}$, and the octonions $\mathbb{O}$.

## What was done

- An algebraic-geometric characterization (Theorem 1) proving that an arbitrary unital real algebra A (without assuming associativity, commutativity, division, norm, topology, or finite dimensionality) satisfies universal cubic Gauss-Lucas containment for the symmetrized binary-product operator D_sym(w; a_1, a_2, a_3) if and only if A is isomorphic to R or C, forcing i^2 = -1 whenever dim_R A >= 2.
- Forward elimination via balanced triples (0, u, -u) (using only line containment in R u) and anchored triples (0, u, 1_A) (using only plane intersection with span_R{1_A, u} to reduce A to a real quadratic algebra without barycentric positivity), paired with an FTA-free radical converse on C.
- Degree and quantifier comparison across representative algebras (Theorem 2): degree d = 2 holds in every unital real algebra; the dual numbers R[eps]/(eps^2) (with exact component system p''(u)v = sum_k Y_k q_k'(u)), arbitrary-dimension square-zero extensions R (+) V (V^2 = 0), and split-complex numbers R[j]/(j^2 - 1) all satisfy existential cubic containment while failing the universal law; and R^3, the quaternions H, and the octonions O fail existential containment on explicit triples.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (13 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 symbolic polynomial-ring and regression suite (standard library only; ~1 second) checking the anchored-triple identity in Q[alpha,beta,u], the 8-variable dual-number system and (eps,eps,1) repeated-root regression, Q[s] branch discriminants, 20,000 sampled triples in D and R x R, and symbolic Q[lambda_1,lambda_2] and Q(sqrt(2)) quaternion checks. |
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
  doi    = {10.5281/zenodo.24956656},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
