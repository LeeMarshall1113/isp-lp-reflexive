"""Diagnose the 'rank S^(m-1) == 1 False' line of check_step.py (d=3, tau=0.6, lam=4).
numpy only, 78x78 matrices; < 100 MB, < 1 min."""
import numpy as np
import check_step as cs

d, tau, lam = 3, 0.6, 4
for eps in (1e-6, 1e-3, 1e-1):
    cs.rng = np.random.default_rng(1)
    P = cs.build(d, tau, lam, eps=eps)
    S, F, D, m = P['S'], P['F'], P['D'], P['m']
    Finv = np.linalg.inv(F)
    Sf = Finv @ S @ F                      # S in the basis f_i
    W = np.zeros((m, m)); 
    for i in range(m - 1):
        W[i + 1, i] = eps if i % d == d - 1 else 1.0
    Smax = np.linalg.matrix_power(S, m - 1) / eps ** (D - 1)
    sv = np.linalg.svd(Smax, compute_uv=False)
    exact = F @ np.linalg.matrix_power(W, m - 1) @ Finv / eps ** (D - 1)   # rank 1 by construction
    print(f'eps={eps:g} cond(F)={np.linalg.cond(F):.2e} |F^-1 S F - weighted shift|={np.abs(Sf - W).max():.2e} '
          f'eps^(D-1)={eps**(D-1):.1e} top sv of S^(m-1)/eps^(D-1): {sv[:3]} '
          f'rank(tol 1e-6)={np.linalg.matrix_rank(Smax, tol=1e-6)} rank of exact={np.linalg.matrix_rank(exact, tol=1e-6*np.abs(exact).max())}')
