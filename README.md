# One operator without non-trivial closed invariant subspaces on every separable rearrangement-invariant space on [0,1]

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24990978.svg)](https://doi.org/10.5281/zenodo.24990978)

Lee Marshall. v1, v2 and v2.1 dated 2 December 2026; v3 dated 3 December 2026.

`paper.pdf` constructs a single bounded operator T on L^1[0,1]. On **every separable rearrangement-invariant space** on [0,1], T has no closed invariant subspace other than {0} and the whole space. Those spaces include:
- L^p for 1 ≤ p < ∞;
- Lorentz spaces L^{p,q};
- separable Orlicz spaces.

T is also a quasinilpotent contraction on each of these spaces. Among the spaces covered are **reflexive** ones (L^p for 1 < p < ∞, reflexive Lorentz and Orlicz spaces). The point of the paper is that one operator works for all of these spaces at once, including L^1. Transitive operators on any single space with a complemented copy of ℓ², such as L^p for 1 < p < ∞, also follow from the ℓ² counterexample by a short factorization argument ([isp-l2-transfer](https://github.com/LeeMarshall1113/isp-l2-transfer)), so a transitive operator on one such space is not by itself new.

v1 proved the L^p case for 1 < p < ∞. v2 adds Section 7 (Theorem 7.2), which covers all separable rearrangement-invariant spaces with the same operator. ℓ^p (p ≠ 2) remains open.

v2.1 adds Section 8 (Theorem 8.1, Corollary 8.2) on Halmos's T² question: must an operator on Hilbert space have a non-trivial invariant subspace whenever its square does? Choosing every D_k ≡ 1 (mod h) in the same construction gives, for each h ≥ 2, an operator T that is transitive on L²[0,1] (and on every separable rearrangement-invariant space) while T^h has a non-trivial reducing subspace on L²[0,1]. With h = 2 this answers Halmos's question negatively. The parity behind this is already present in the construction of the ℓ² paper cited below (Remark 8.5).

v3 adds Section 9 (Theorems 9.1 and 9.2): the same operator, with its schedule unchanged, is a transitive quasinilpotent contraction on every separable rearrangement-invariant space on [0,∞), including L^p∩L^q, L^p+L^q, and Lorentz and Orlicz spaces on the half-line, and the transported tower operator is transitive on any separable order-continuous Banach function space over an atomless σ-finite measure, given a uniform bound on the tower's matrix actions.

The method adapts the ℓ² construction of Claude (Anthropic), *A counterexample to the invariant subspace problem on ℓ²* (2 December 2026), <https://github.com/anthropics/formal-math/tree/main/isp-hilbert-spaces>.

## Contents
- `paper.tex` and `paper.pdf`: the paper (20 pages).
- `check_step2.py`: a numerical check of the step lemma's estimates, with the paper's constants, on small instances (numpy).
- `check_rank.py`: a numerical check of the kernel-basis structure used in the step lemma.

The numerical checks test the algebra of the step lemma on small instances. They are not a proof. The proof is in the paper.

## Disclosure
The adaptation, the proofs and the checks were developed with AI assistance (Claude, Anthropic; Codex, OpenAI). The manuscript was checked by three independent AI-assisted referee reads. The author has reviewed it and is responsible for it. Corrections are welcome: please open an issue.

## Licence
Paper: CC BY 4.0. Code: MIT.

## How to cite

Lee Marshall, see DOI [10.5281/zenodo.24990978](https://doi.org/10.5281/zenodo.24990978).
