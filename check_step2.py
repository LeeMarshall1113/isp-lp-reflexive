"""Referee-2 independent check of the step lemma of paper.tex (weighted slots).
Differences from check_step.py: uses the paper's own epsilon, tau<=1/2, a GENUINE
two-step tower started from K_0=C (step 0 exactly as Construction 5.1; step 1 with
t=T_1 and the real masses), and non-trivial Split/Reach tests.
R is computed in slot-rescaled coordinates (slot j scaled by tau^-j) so that the
basis matrix is better conditioned; all other quantities are in true coordinates.
numpy only; largest matrix 390x390.  Run with OMP_NUM_THREADS=2."""
import math
import numpy as np

rng = np.random.default_rng(7)


def schur(A, mass):
    W = np.abs(A)
    return max(W.sum(1).max(), ((W * mass[:, None]).sum(0) / mass).max())


def multipliers(d, tau):
    M = max(1, math.ceil((2 / tau) ** (d - 1)))
    q = np.zeros(d)
    q[0] = 1
    for k in range(1, d):
        if 2 * k < d:
            c = 1.0
            for i in range(k):
                c *= (1 / M + i)
            q[2 * k] = c / math.factorial(k)
    deg = max(j for j in range(d) if q[j] != 0)
    r = np.roots(q[:deg + 1]) if deg > 0 else np.array([])
    mid = list(np.repeat(r, M))
    while 2 + len(mid) < 2 * d + 1:
        mid.append(0.0)
    return np.array([-1.0] + mid + [1.0], dtype=complex), M


def step(t, mK, e, tau, lam):
    d = t.shape[0]
    assert schur(t, mK) <= 1 - tau + 1e-12 and tau <= 0.5
    u, M = multipliers(d, tau)
    D = len(u)
    m = d * D
    w = np.array([0.5 * lam ** (-min(j, D - 1 - j)) for j in range(D)])
    mass = np.kron(w, mK)
    N = np.zeros((D, D))
    N[np.arange(1, D), np.arange(D - 1)] = 1.0
    x = np.kron(np.eye(D), t).astype(complex)
    y = np.kron(np.diag(u), t) + tau * np.kron(N, np.eye(d))
    ys = np.kron(np.diag(u), t) + np.kron(N, np.eye(d))  # rescaled y
    c = np.kron(np.eye(D)[0], e).astype(complex)
    cols = []
    yb = c.copy()
    for b in range(D):
        v = yb.copy()
        for a in range(d):
            cols.append(v.copy())
            v = x @ v
        yb = ys @ yb
    yD_res = np.abs(yb).max()  # ys^D c
    Fs = np.array(cols).T
    condF = np.linalg.cond(Fs)
    Rs = np.zeros((m, m), complex)
    for b in range(D - 1):
        Rs[:, (d - 1) + d * b] = Fs[:, d * (b + 1)]
    Gs = np.linalg.inv(Fs)
    Rs = Rs @ Gs  # R' f'_{d-1+db} = y'^{b+1} c
    # true coordinates: y = Dg^{-1} y' Dg, Dg c = c, so f_i = Dg^{-1} f'_i (Dg = tau^{-slot}) and R = Dg^{-1} R' Dg
    slot = np.repeat(np.arange(D), d)
    R = Rs * (tau ** (slot[:, None] - slot[None, :] + 0.0))
    eps = tau / ((2 + lam) ** 2 * (1 + schur(R, mass)))
    S = x + eps * R
    return dict(d=d, D=D, m=m, u=u, M=M, t=t, mK=mK, mass=mass, w=w, x=x, y=y, S=S, R=R, eps=eps,
                tau=tau, lam=lam, Fs=Fs, Gs=Gs, condF=condF, yD_res=yD_res, slot=slot, N=N)


def checks(P, name):
    d, D, m, x, y, S, mass, tau, lam, t, mK = [P[k] for k in 'd D m x y S mass tau lam t mK'.split()]
    print(f'--- {name}: d={d} tau={tau} lam={lam} M={P["M"]} D={D} m={m} condF={P["condF"]:.2e} eps={P["eps"]:.3e}')
    poly = np.array([1.0 + 0j])
    for uj in P['u']:
        poly = np.convolve(poly, [1.0, -uj])
    print('  e_k(u) max, 1<=k<d      :', np.abs(poly[1:d]).max() if d > 1 else 0.0)
    um = np.abs(P['u'][1:-1]).max()
    print('  max|u_mid| <= tau       :', um <= tau + 1e-12, um)
    print('  |y^D c| (rescaled)      :', P['yD_res'])
    print('  Sn(N) vs lam            :', schur(np.kron(P['N'], np.eye(d)), mass), lam)
    print('  Sn(y) vs 1+lam          :', schur(y, mass), 1 + lam)
    print('  (a) Sn(S-x)/tau (<=1)   :', schur(S - x, mass) / tau, '  Sn(S)=', schur(S, mass))
    Sd = np.linalg.matrix_power(S, d)
    rel = np.abs(Sd - P['eps'] * y).max() / np.abs(P['eps'] * y).max()
    print('  S^d = eps*y, rel err    :', rel)
    print('  [S,y] rel               :', np.abs(S @ y - y @ S).max() / (np.abs(S).max() * np.abs(y).max()))
    Gs, Fs = P['Gs'], P['Fs']
    tolr = 1e-8
    s0 = max(i for i in range(m) if np.abs(Fs[:d, i]).max() > tolr)
    cl = Gs[:, (D - 1) * d:]
    sl = min(int(np.nonzero(np.abs(cl[:, j]) > tolr * np.abs(cl[:, j]).max())[0].min()) for j in range(d))
    print(f'  max f-index with slot0!=0 : {s0}  (bound d(d-1)={d * (d - 1)})')
    print(f'  min f-index of slot D-1   : {sl}  (pred {d * (D - 1) - (d - 1) ** 2})  gap ok: {sl >= s0 + 2}')
    if d >= 3:
        pw = [np.linalg.matrix_power(t, k) for k in range(d)]
        Spw = [np.linalg.matrix_power(S, k) for k in range(d)]
        worstG, worstC, Lest = 0, 0, 1.0
        for _ in range(20):
            def ideal():
                co = np.zeros(d, complex)
                co[2:] = rng.normal(size=d - 2) + 1j * rng.normal(size=d - 2)
                A = sum(co[k] * pw[k] for k in range(d))
                s = schur(A, mK)
                return co / s, A / s
            cm, Am = ideal()
            cp, Ap = ideal()
            L = max(1.0, np.sum(np.arange(d) * np.abs(cm)), np.sum(np.arange(d) * np.abs(cp)))
            Lest = max(Lest, L)
            al, be = (cp - cm) / 2, (cp + cm) / 2
            at = sum(al[k] * Spw[k - 1] for k in range(2, d))
            bt = sum(be[k] * Spw[k - 2] for k in range(2, d))
            G = y @ at + y @ y @ bt
            B = np.zeros_like(x)
            B[:d, :d] = Am
            B[-d:, -d:] = Ap
            worstG = max(worstG, schur(G - B, mass) / (7 * lam ** 2 * L * tau))
            C = G / max(1, schur(G, mass))
            worstC = max(worstC, schur(C - B, mass) / (14 * lam ** 2 * L * tau))
        print(f'  Split: Sn(G(S,y)-Delta)/(7 lam^2 L tau) max = {worstG:.4f}; '
              f'Sn(C-Delta)/(14 lam^2 L tau) max = {worstC:.4f} (must be <=1; sampled L <= L(t)); L~{Lest:.3g}')
    else:
        print('  Split vacuous (d<=2)')


def reach_small(P):
    """Direct test of Lemma 4.9: span{S^k v, k>=2} contains W for random v (v_0 != 0)."""
    d, D, m, S = P['d'], P['D'], P['m'], P['S']
    v = rng.normal(size=m) + 1j * rng.normal(size=m)
    cols = []
    z = S @ (S @ v)
    for k in range(2, m):
        nz = np.linalg.norm(z)
        if nz == 0:
            break
        cols.append(z / nz)
        z = S @ z
    A = np.array(cols).T
    Wb = np.zeros((m, d))
    Wb[(D - 1) * d:, :] = np.eye(d)
    res = np.linalg.lstsq(A, Wb, rcond=1e-15)
    print('  Reach direct: residual of W in span{S^k v,k>=2} :', np.abs(A @ res[0] - Wb).max(),
          ' rank', np.linalg.matrix_rank(A), 'of', m - 2)


if __name__ == '__main__':
    P0 = step(np.zeros((1, 1)), np.ones(1), np.ones(1), 0.5, 2.0)
    checks(P0, 'tower step 0 (K_0=C, tau_1=1/2, lam_0=2)')
    reach_small(P0)
    T1, m1 = P0['S'], P0['mass']
    e1 = np.zeros(3)
    e1[0] = 1
    t2 = np.linalg.matrix_power(T1, 2)
    print('  T_1 =', np.round(T1.real, 6).tolist(), ' masses', m1.tolist(), ' L(T_1)=', 2 / schur(t2, m1),
          ' total mass', m1.sum())
    for tau2 in (0.5, 0.25):
        P1 = step(T1, m1, e1, tau2, 4.0)
        checks(P1, f'tower step 1 (t=T_1, tau_2={tau2}, lam_1=4)')
        print('  total mass of K_2:', P1['mass'].sum(), ' min mass:', P1['mass'].min())
    for d, tau, lam in [(3, 0.5, 1), (3, 0.5, 2), (3, 0.25, 4), (4, 0.5, 2), (3, 0.3, 8)]:
        M = math.ceil((2 / tau) ** (d - 1))
        if (2 + M * 2 * ((d - 1) // 2)) * d > 2500:
            print('skip (too big)', d, tau)
            continue
        mK = rng.uniform(0.2, 1.0, d)
        t = np.zeros((d, d))
        t[np.arange(1, d), np.arange(d - 1)] = 1.0
        t = t * (1 - tau) / schur(t, mK)
        e = np.zeros(d)
        e[0] = 1
        checks(step(t, mK, e, tau, lam), 'synthetic')
    for d, tau, lam in [(2, 0.5, 2), (2, 0.5, 4), (2, 0.2, 8)]:
        mK = rng.uniform(0.2, 1.0, d)
        t = np.zeros((d, d))
        t[np.arange(1, d), np.arange(d - 1)] = 1.0
        t = t * (1 - tau) / schur(t, mK)
        e = np.zeros(d)
        e[0] = 1
        P = step(t, mK, e, tau, lam)
        checks(P, 'small')
        reach_small(P)
