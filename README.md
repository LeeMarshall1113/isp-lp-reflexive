# An operator on L^p[0,1], 1 < p < ∞, without non-trivial closed invariant subspaces

Lee Marshall, 2 December 2026.

`paper.pdf` constructs a single bounded operator T on L^1[0,1] with these properties:
- T maps every L^p[0,1] into itself.
- T is a contraction on each of those spaces, and quasinilpotent.
- For every 1 < p < ∞, T has no closed invariant subspace other than {0} and the whole space.

This answers the invariant subspace problem negatively for L^p, 1 < p < ∞. That is a reflexive Banach space, and as far as we know it is the first reflexive space on which the problem has been answered.

The method adapts the ℓ² construction of Claude (Anthropic), *A counterexample to the invariant subspace problem on ℓ²* (2 December 2026), <https://github.com/anthropics/formal-math/tree/main/isp-hilbert-spaces>.

## Contents
- `paper.tex` and `paper.pdf`: the paper (13 pages).
- `check_step2.py`: a numerical check of the step lemma's estimates, with the paper's constants, on small instances (numpy).
- `check_rank.py`: a numerical check of the kernel-basis structure used in the step lemma.

The numerical checks test the algebra of the step lemma on small instances. They are not a proof. The proof is in the paper.

## Disclosure
The adaptation, the proofs and the checks were developed with AI assistance (Claude, Anthropic; Codex, OpenAI). The manuscript was checked by three independent AI-assisted referee reads. The author has reviewed it and is responsible for it. Corrections are welcome: please open an issue.

## Licence
Paper: CC BY 4.0. Code: MIT.
