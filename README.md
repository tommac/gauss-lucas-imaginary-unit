# A universal Gauss–Lucas characterization of the imaginary unit and the complex plane

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25215894.svg)](https://doi.org/10.5281/zenodo.25215894)

## Abstract

Classical characterizations of the complex numbers $\mathbb{C}$ among real algebras (Frobenius, Hurwitz and composition-algebra theory, Pontryagin, Mazur, and Gelfand) presuppose division-algebra invertibility, associativity, finite dimensionality, or a multiplicative quadratic form, norm, or topology. For any unital $\mathbb{R}$-algebra $A$ with $1_A \neq 0$ (not assumed associative, commutative, division, normed, or finite-dimensional) and any three prescribed points $(a_1, a_2, a_3) \in A^3$, let $\mathcal{C}(a_1, a_2, a_3)$ denote the zero locus of the symmetrized binary-product operator $D_{\mathrm{sym}}(w; a_1, a_2, a_3) := \frac{1}{2}\sum_{m \neq n}(w - a_m)\cdot(w - a_n)$. We prove that $\emptyset \neq \mathcal{C}(a_1, a_2, a_3) \subseteq \operatorname{conv}\{a_1, a_2, a_3\}$ holds for all $a_1, a_2, a_3 \in A$ if and only if either $A = \mathbb{R}\cdot 1_A$ or $\dim_{\mathbb{R}} A = 2$ with a generator $i \in A$ satisfying $i^2 = -1_A$ ($A \cong \mathbb{C}$): balanced triples force each nonzero square fiber to be a sign pair, anchored triples place each square $u^2$ in $\operatorname{span}_{\mathbb{R}}\{1_A, u\}$ (determining the full product from its Jordan symmetrization once $\dim_{\mathbb{R}} A \le 2$), and the converse avoids the Fundamental Theorem of Algebra. For degree $2$ the analogue holds in every unital $\mathbb{R}$-algebra, whereas existential cubic containment $\mathcal{C}(a_1, a_2, a_3) \cap \operatorname{conv}\{a_1, a_2, a_3\} \neq \emptyset$ admits $\mathbb{R}[\varepsilon]/(\varepsilon^2)$, every square-zero extension $\mathbb{R} \oplus V$ ($V^2 = 0$), and $\mathbb{R}[j]/(j^2 - 1)$, while excluding $\mathbb{R}^3$, $\mathbb{H}$, and $\mathbb{O}$.

## What was done

- Universal cubic Gauss-Lucas characterization of R and C (Theorem 1): proves that an arbitrary unital real algebra A with 1_A != 0 (without assuming associativity, commutativity, division, norm, topology, or finite dimensionality) satisfies nonempty convex-hull containment C(a_1, a_2, a_3) subseteq conv{a_1, a_2, a_3} for the symmetrized binary-product operator D_sym(w; a_1, a_2, a_3) across all three prescribed points (a_1, a_2, a_3) in A^3 if and only if A is isomorphic to R or C, forcing i^2 = -1_A whenever dim_R A >= 2.
- Sufficient forward tests, Jordan symmetrization recovery, and real quadratic algebra comparison (Lemmas 2-3 & Remark 4): uses balanced triples (0, u, -u) to force every nonzero square fiber to a sign pair {+-u} and anchored triples (0, u, 1_A) to place every square u^2 in span_R{1_A, u} (establishing logical independence of the two test families via R[t] vs. D, explaining how dim_R A <= 2 recovers the full product from the symmetrized Jordan product, and comparing with Osborn's real quadratic algebras), paired with an FTA-free radical converse on C.
- Degree and quantifier stratification across representative algebras (Theorem 2): degree d = 2 holds in every unital real algebra; the dual numbers R[eps]/(eps^2) (with exact component system p''(u)v = sum_k Y_k q_k'(u)), arbitrary-dimension square-zero extensions R (+) V (V^2 = 0), and split-complex numbers R[j]/(j^2 - 1) satisfy existential cubic containment while failing the universal law; and R^3, the quaternions H, and the octonions O fail existential containment on explicit triples.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (14 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking the symbolic anchored-triple identity in Q[alpha, beta, u], the 8-variable dual-number system and (eps, eps, 1) repeated-root witness, Q[s] branch identities plus Normal Form I/II selected-vertex (u_-(s), u_-(t)) barycentric weights, 20,000 seeded triples in D and R x R, parity on {0, 2}^3 in R^3, symbolic Q[lambda_1, lambda_2] quaternion equations, and exact Q(sqrt(2)) sign and circle checks for (i, j, k). |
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
  doi    = {10.5281/zenodo.25215894},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
