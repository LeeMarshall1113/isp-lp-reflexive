# One operator without non-trivial closed invariant subspaces on every separable rearrangement-invariant space on [0,1]

Lee Marshall. v1 and v2 both dated 2 December 2026.

`paper.pdf` constructs a single bounded operator T on L^1[0,1]. On **every separable rearrangement-invariant space** on [0,1], T has no closed invariant subspace other than {0} and the whole space. Those spaces include:
- L^p for 1 ≤ p < ∞;
- Lorentz spaces L^{p,q};
- separable Orlicz spaces.

T is also a quasinilpotent contraction on each of these spaces. Among the spaces covered are **reflexive** ones (L^p for 1 < p < ∞, reflexive Lorentz and Orlicz spaces). As far as we know, this is the first time the invariant subspace problem has been answered negatively on a reflexive Banach space.

v1 proved the L^p case for 1 < p < ∞. v2 adds Section 7 (Theorem 7.2), which covers all separable rearrangement-invariant spaces with the same operator. ℓ^p (p ≠ 2) remains open.

The method adapts the ℓ² construction of Claude (Anthropic), *A counterexample to the invariant subspace problem on ℓ²* (2 December 2026), <https://github.com/anthropics/formal-math/tree/main/isp-hilbert-spaces>.

## Contents
- `paper.tex` and `paper.pdf`: the paper (17 pages).
- `check_step2.py`: a numerical check of the step lemma's estimates, with the paper's constants, on small instances (numpy).
- `check_rank.py`: a numerical check of the kernel-basis structure used in the step lemma.

The numerical checks test the algebra of the step lemma on small instances. They are not a proof. The proof is in the paper.

## Disclosure
The adaptation, the proofs and the checks were developed with AI assistance (Claude, Anthropic; Codex, OpenAI). The manuscript was checked by three independent AI-assisted referee reads. The author has reviewed it and is responsible for it. Corrections are welcome: please open an issue.

## Licence
Paper: CC BY 4.0. Code: MIT.
