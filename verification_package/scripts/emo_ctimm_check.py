"""EMO-S8-02 continuous time (Theorem J.6): imprecise continuous-time chain on a finite metric space.
A set-valued rate map Q(x) is the convex hull of a few rate rows q (q(y)>=0 for y != x, q(x) = -sum of the others).  Upper generator (Qbar f)(x) = max_q q.f .
lambda_H = max_{x != y} Hausdorff_KR(Q(x), Q(y)) / d(x,y), where KR(a) for a zero-sum signed vector a is the minimal transport cost between a+ and a- (Kantorovich norm).
Claim: Lip(Qbar f) <= lambda_H Lip(f) and, for the semigroup S_t = lim (I + t Qbar / n)^n, Lip(S_t f) <= exp(lambda_H t) Lip(f).
Checks: (1) the first inequality on random and extremal f; (2) the second on S_t computed by Euler steps with step 1/4000 (h * q_max < 1, so each step is monotone).  Needs numpy, scipy.  Float: REPORTED.
"""
import numpy as np, itertools
from scipy.optimize import linprog
n = 4; rng = np.random.default_rng(11)
D = np.abs(np.subtract.outer(np.arange(n), np.arange(n))).astype(float)
def rate_row(x):
    q = rng.uniform(0, 1.5, n); q[x] = 0; q[x] = -q.sum(); return q
def rand_kernel(): return [[rate_row(x) for _ in range(rng.integers(2, 4))] for x in range(n)]
def kr_to_set(a_fn, verts):
    """min over weights lam of KR(a - sum lam_j v_j) for fixed zero-sum a: variables pi (n*n), lam (m)"""
    m = len(verts); nv = n * n + m
    c = np.concatenate([D.ravel(), np.zeros(m)]); Aeq = []; beq = []
    for i in range(n):
        r = np.zeros(nv)
        for j in range(n): r[i * n + j] += 1; r[j * n + i] -= 1        # net outflow at i
        for k in range(m): r[n * n + k] = verts[k][i]                    # + (sum lam v)_i, equals a_i
        Aeq.append(r); beq.append(a_fn[i])
    r = np.zeros(nv); r[n * n:] = 1; Aeq.append(r); beq.append(1)
    return linprog(c, A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0, None), method="highs").fun
def haus(A, Bv): return max(max(kr_to_set(a, Bv) for a in A), max(kr_to_set(b, A) for b in Bv))
def lam_H(K): return max(haus(K[x], K[y]) / D[x, y] for x in range(n) for y in range(n) if x != y)
def qbar(K, f): return np.array([max(q @ f for q in K[x]) for x in range(n)])
def lip(g): return max(abs(g[x] - g[y]) / D[x, y] for x in range(n) for y in range(n) if x != y)
def semigroup(K, f, t, steps=4000):
    h = t / steps
    for _ in range(steps): f = f + h * qbar(K, f)
    return f
viol1 = viol2 = trials = 0; r1 = r2 = 0.0
for rep in range(12):
    K = rand_kernel(); lam = lam_H(K); qmax = max(abs(q).sum() for x in range(n) for q in K[x])
    fs = [np.array(s, float) for s in itertools.product((0, 1), repeat=n)] + [np.cumsum(rng.uniform(-1, 1, n)) for _ in range(20)]
    for f in fs:
        if lip(f) == 0: continue
        f = f / lip(f); trials += 1
        a = lip(qbar(K, f)); r1 = max(r1, a / lam if lam > 0 else 0)
        if a > lam + 1e-9: viol1 += 1
        for t in (0.5, 1.0, 2.0):
            assert t / 4000 * qmax < 1
            b = lip(semigroup(K, f, t)); r2 = max(r2, b / np.exp(lam * t))
            if b > np.exp(lam * t) + 1e-6: viol2 += 1
print(f"{trials} (kernel, function) trials; violations of Lip(Qbar f) <= lambda_H: {viol1}; violations of Lip(S_t f) <= exp(lambda_H t) at t=0.5,1,2: {viol2}")
print(f"largest observed ratios: Lip(Qbar f)/lambda_H = {r1:.4f}; Lip(S_t f)/exp(lambda_H t) = {r2:.4f} (both must be <= 1)")
