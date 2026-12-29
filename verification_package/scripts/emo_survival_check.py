"""EMO-S8-02 survival bound for imprecise (credal) continuous-time chains on a finite space (Theorem N.3 of the manuscript).
Setting: finite state space, for each state x a finite set R(x) of rate rows q (q(x,y) >= 0 for y != x, q(x,x) = -sum_{y != x} q(x,y)); upper operator (Qbar g)(x) = max_{q in R(x)} sum_y q(y) g(y)
(the maximum over the convex hull equals the maximum over R(x)).  A subset A; the states outside A are made absorbing.  lambda = max_{x in A, q in R(x)} sum_{y not in A} q(x,y).
Claim: for the explicit Euler product g_n = (I + (t/n) Qbar)^n 1_{A^c}, for t/n <= 1/(max total exit rate): g_n(x) <= 1 - (1 - lambda t/n)^n for x in A, and hence in the limit (the upper semigroup S_t, cited) S_t 1_{A^c}(x) <= 1 - exp(-lambda t).
Checks (exact rational arithmetic, n = 40): the discrete inequality for random rate sets; plus a sharpness case; plus floating-point n = 20000 against the limit.  Python 3 standard library only."""
import random, math
from fractions import Fraction as Fr
def step(rows, absorbing, g, delta):
    out = []
    for x in range(len(g)):
        if absorbing[x]: out.append(g[x]); continue
        out.append(max(g[x] + delta * sum(q[y] * g[y] for y in range(len(g))) for q in rows[x]))   # q(x,x) = -exit rate is inside q
    return out
def make(rng, S, exact):
    A = set(rng.sample(range(S), rng.randint(1, S - 1))); rows = {}
    for x in range(S):
        rows[x] = []
        if x in A:
            for _ in range(rng.randint(1, 3)):
                q = [Fr(rng.randint(0, 6), rng.randint(1, 3)) if (y != x and rng.random() < 0.7) else Fr(0) for y in range(S)]
                q[x] = -sum(q); rows[x].append(q if exact else [float(v) for v in q])
        else: rows[x] = [[Fr(0)] * S if exact else [0.0] * S]
    return A, rows
rng = random.Random(77); viol = 0; trials = 0; maxfrac = Fr(0)
for _ in range(400):
    S = rng.randint(2, 6); A, rows = make(rng, S, True); ab = [x not in A for x in range(S)]
    lam = max(sum(q[y] for y in range(S) if y not in A) for x in A for q in rows[x]); tot = max((-q[x]) for x in A for q in rows[x])
    t = Fr(rng.randint(1, 8), 4); n = 40
    while t / n * max(tot, Fr(1)) > 1: n *= 2
    d = t / n; g = [Fr(1) if x not in A else Fr(0) for x in range(S)]
    for _k in range(n): g = step(rows, ab, g, d)
    bound = 1 - (1 - lam * d) ** n; trials += 1
    for x in A:
        if g[x] > bound: viol += 1
        if bound > 0: maxfrac = max(maxfrac, g[x] / bound)
print(f"exact rational check, discrete bound g_n(x) <= 1-(1-lambda t/n)^n: {trials} random rate-set systems (2-6 states, 1-3 rows per state), violations {viol}; largest ratio g_n(x)/bound = {float(maxfrac):.6f}")
# float, large n, against the continuous bound
rng = random.Random(78); worst = -1.0; trials2 = 0; viol2 = 0
for _ in range(60):
    S = rng.randint(2, 5); A, rows = make(rng, S, False); ab = [x not in A for x in range(S)]
    lam = max(sum(q[y] for y in range(S) if y not in A) for x in A for q in rows[x]); t = rng.choice((0.25, 0.5, 1.0, 2.0)); n = 20000; d = t / n
    g = [1.0 if x not in A else 0.0 for x in range(S)]
    for _k in range(n): g = step(rows, ab, g, d)
    b = 1 - math.exp(-lam * t); trials2 += 1
    for x in A:
        worst = max(worst, g[x] - b)
        if g[x] > b + 1e-3: viol2 += 1
print(f"float check, n=20000 against 1-exp(-lambda t): {trials2} systems, largest (g - bound) = {worst:.2e}, values above bound by more than 1e-3: {viol2}")
# sharpness: one state in A with a row sending rate lam straight into A^c
lam = Fr(3, 2); t = Fr(1); n = 4000; d = t / n
rows = {0: [[-lam, lam], [Fr(0), Fr(0)]], 1: [[Fr(0), Fr(0)]]}; g = [Fr(0), Fr(1)]
for _k in range(n): g = step(rows, [False, True], g, d)
print(f"sharpness: state 0 with rows (-3/2, 3/2) and (0,0): g_n(0) = {float(g[0]):.9f}, discrete bound {float(1-(1-lam*d)**n):.9f}, 1-exp(-3/2) = {1-math.exp(-1.5):.9f} (equality in the limit)")
