"""EMO-S8-02 (imprecise kernels): numerical check of Theorem 11.4 (Lipschitz propagation for credal / upper-expectation kernels).
Finite metric space {0,..,n-1} on a line with d(i,j)=|i-j|; a credal kernel K assigns to each state a polytope of distributions (convex hull of 2-3 vertices).
Upper operator (E_K f)(x) = max over vertices mu of K(x) of mu(f).  gamma_H(K) = max_{x!=y} H_W1(K(x),K(y))/d(x,y), H_W1 the Hausdorff distance
induced by W1 (computed by linear programming; float).  Checks: (1) Lip(E_K f) <= gamma_H for random and extremal 1-Lipschitz f;
(2) Lip(E_{K1}E_{K2}E_{K3} f) <= gamma_H(K1) gamma_H(K2) gamma_H(K3).  Needs numpy and scipy.  Status of the numerics: REPORTED (float); the theorem is proved by hand.
"""
import numpy as np, itertools, random
from scipy.optimize import linprog
n = 5; rng = np.random.default_rng(7)
D = np.abs(np.subtract.outer(np.arange(n), np.arange(n))).astype(float)
def rand_dist(): v = rng.dirichlet(np.ones(n) * 0.6); return v
def rand_kernel(): return [[rand_dist() for _ in range(rng.integers(2, 4))] for _ in range(n)]
def dist_to_set(mu, verts):
    m = len(verts); nv = n * n + m
    c = np.concatenate([D.ravel(), np.zeros(m)]); Aeq = []; beq = []
    for i in range(n):
        r = np.zeros(nv); r[i * n:(i + 1) * n] = 1; Aeq.append(r); beq.append(mu[i])
    for j in range(n):
        r = np.zeros(nv)
        for i in range(n): r[i * n + j] = 1
        for k in range(m): r[n * n + k] = -verts[k][j]
        Aeq.append(r); beq.append(0)
    r = np.zeros(nv); r[n * n:] = 1; Aeq.append(r); beq.append(1)
    res = linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0, None), method="highs"); return res.fun
def hausdorff(A, Bv): return max(max(dist_to_set(m, Bv) for m in A), max(dist_to_set(m, A) for m in Bv))
def gamma(K): return max(hausdorff(K[x], K[y]) / D[x, y] for x in range(n) for y in range(n) if x != y)
def upper(K, f): return np.array([max(m @ f for m in K[x]) for x in range(n)])
def lip(g): return max(abs(g[x] - g[y]) / D[x, y] for x in range(n) for y in range(n) if x != y)
def rand_lip1():
    f = np.cumsum(rng.uniform(-1, 1, n)); f[0] = 0; return f
worst1 = 0; worst3 = 0; viol = 0; trials = 0
for t in range(30):
    Ks = [rand_kernel() for _ in range(3)]; gs = [gamma(K) for K in Ks]
    fs = [rand_lip1() for _ in range(40)] + [np.array(s, float) for s in itertools.product((0, 1), repeat=n)]
    for f in fs:
        f = f / max(lip(f), 1e-12) if lip(f) > 1 else f
        g1 = upper(Ks[0], f); g3 = upper(Ks[0], upper(Ks[1], upper(Ks[2], f)))
        trials += 1
        if lip(g1) > gs[0] + 1e-9 or lip(g3) > gs[0] * gs[1] * gs[2] + 1e-9: viol += 1
        worst1 = max(worst1, lip(g1) / gs[0]); worst3 = max(worst3, lip(g3) / (gs[0] * gs[1] * gs[2]))
print(f"{trials} (kernel triple, test function) trials, n={n}; violations of the one-step bound or the three-step product bound: {viol}")
print(f"largest ratio Lip(E f)/gamma_H = {worst1:.6f}; largest ratio Lip(E1 E2 E3 f)/(gamma1 gamma2 gamma3) = {worst3:.6f} (both must be <= 1)")
