"""(C) noisy lattice contraction, (D-ext) affine pieces of the Moore-type embedding, (E) Le Cam / output-budget bounds."""
from fractions import Fraction as Fr
import itertools, random, math
import numpy as np
from scipy.optimize import linprog

# ---------- C1. Hamming-W1 contraction of a noisy radius-1 ring CA (float LP, REPORTED) ----------
def noisy_ca_kernel(N, f, eps):
    states = list(itertools.product((0, 1), repeat=N)); idx = {s: i for i, s in enumerate(states)}
    K = np.zeros((len(states), len(states)))
    for s in states:
        u = [f(s[i - 1], s[i], s[(i + 1) % N]) for i in range(N)]
        for eta in itertools.product((0, 1), repeat=N):
            p = 1.0
            for e in eta: p *= eps if e else 1 - eps
            K[idx[s], idx[tuple(u[i] ^ eta[i] for i in range(N))]] += p
    return states, K
def w1_hamming(states, mu, nu):
    n = len(states); C = np.array([[sum(a != b for a, b in zip(x, y)) for y in states] for x in states], float)
    A = []; b = []
    for i in range(n):
        row = np.zeros((n, n)); row[i, :] = 1; A.append(row.ravel()); b.append(mu[i])
    for j in range(n):
        col = np.zeros((n, n)); col[:, j] = 1; A.append(col.ravel()); b.append(nu[j])
    return linprog(C.ravel(), A_eq=np.array(A), b_eq=np.array(b), bounds=(0, None), method='highs').fun
N = 5; eps = 0.4; Lam = 3
for name, f in (("majority", lambda a, b, c: int(a + b + c >= 2)), ("xor", lambda a, b, c: a ^ b ^ c), ("rule-110-like", lambda a, b, c: int((a, b, c) in {(1,1,0),(1,0,1),(0,1,1),(0,1,0),(0,0,1)}))):
    states, K = noisy_ca_kernel(N, f, eps)
    worst = 0.0
    for i, x in enumerate(states):
        for j in range(i + 1, len(states)):
            y = states[j]; d = sum(a != b for a, b in zip(x, y))
            if d == 0: continue
            if sum(a != b for a, b in zip(x, y)) > 2 and (i + j) % 3: continue   # all pairs at distance<=2, a third of the rest
            worst = max(worst, w1_hamming(states, K[i], K[j]) / d)
    print(f"C1 {name}: N={N}, eps={eps}, max W1_Hamming(delta_x K, delta_y K)/d_H(x,y) = {worst:.6f}  <=  Lambda(1-2 eps) = {Lam*(1-2*eps):.6f}  :", worst <= Lam * (1 - 2 * eps) + 1e-9)

# ---------- C2. TV mixing time necessarily grows with N even with no interaction (exact) ----------
from scipy.stats import binom as _binom
def binom_pmf(n, p):
    return list(_binom.pmf(range(n + 1), n, p))
eps = Fr(1, 10)
print("C2 independent noisy bits, eps=1/10: TV(law from 0^N, law from 1^N) after T steps; per-site Hamming contraction is (1-2eps)^T for every N")
for T in (5, 10, 15):
    row = []
    for Nn in (10, 100, 1000, 10000):
        q = (1 - (1 - 2 * eps) ** T) / 2   # P(bit differs from start)
        p0 = binom_pmf(Nn, float(q)); p1 = p0[::-1]
        row.append(f"N={Nn}: {0.5*sum(abs(a-b) for a,b in zip(p0,p1)):.6f}")
    print(f"   T={T}: (1-2eps)^T = {float((1-2*eps)**T):.5f} |", " ".join(row))
print("   Doeblin minorisation for N sites gives contraction only 1-(2 eps)^N; e.g. N=10, eps=1/10:", float(1 - (2 * eps) ** 10))

# ---------- D. Moore-type embedding: affine pieces and rectangle separation (exact) ----------
rng = random.Random(5)
Qn, An = 3, 2                  # TM states 0..Qn-1 (Qn-1 halting), symbols 0..An-1 (0 blank)
delta = {(q, a): (rng.randrange(Qn), rng.randrange(An), rng.choice((-1, 0, 1))) for q in range(Qn - 1) for a in range(An)}
Gam = list(range(Qn + An)); b = len(Gam); B = 2 * b + 1           # symbols: states 0..Qn-1 -> Gam idx 0..Qn-1 ; tape symbol a -> Qn+a
alpha = lambda s: 2 * s + 1
isQ = lambda s: s < Qn; sym = lambda a: Qn + a; BLANK = sym(0)
def Gmap(win):                  # window (x_-2,x_-1,x_0) -> (new window, D)
    x2, x1, x0 = win
    if isQ(x1) and not isQ(x2) and not isQ(x0) and x1 < Qn - 1:
        q2, w, d = delta[(x1, x0 - Qn)]; q2 = q2
        if d == 1: return (x2, sym(w), q2), 1
        if d == -1: return (q2, x2, sym(w)), -1
        return (x2, q2, sym(w)), 0
    return win, 0
def eta(conf, K=12):            # conf: dict i -> symbol, blank elsewhere
    u = Fr(0); v = Fr(0)
    for i in range(0, K): u += alpha(conf.get(i, BLANK)) * Fr(1, B) ** (i + 1)
    u += alpha(BLANK) * Fr(1, B) ** (K + 1) / (1 - Fr(1, B))
    for i in range(1, K + 1): v += alpha(conf.get(-i, BLANK)) * Fr(1, B) ** i
    v += alpha(BLANK) * Fr(1, B) ** (K + 1) / (1 - Fr(1, B))
    return u, v
def Phi(conf):
    win = (conf.get(-2, BLANK), conf.get(-1, BLANK), conf.get(0, BLANK)); new, d = Gmap(win)
    c = dict(conf); c[-2], c[-1], c[0] = new
    return {i - d: s for i, s in c.items()}, d
def affine(win):                # exact affine map on the cylinder rectangle of window win, as (a,b,c,e,f,g): u'=a u + b v + c, v'=e u + f v + g
    new, d = Gmap(win)
    x2, x1, x0 = win; g2, g1, g0 = new
    cu = Fr(alpha(g0) - alpha(x0), B)                              # u_G = u + cu
    cv = Fr(alpha(g1) - alpha(x1), B) + Fr(alpha(g2) - alpha(x2), B**2)   # v_G = v + cv
    if d == 0:  return (1, 0, cu, 0, 1, cv)
    if d == 1:  return (B, 0, B * cu - alpha(g0), 0, Fr(1, B), (cv + alpha(g0)) / B)
    return (Fr(1, B), 0, (cu + alpha(g1)) / B, 0, B, B * cv - alpha(g1))
bad = 0; checked = 0; nonid = 0
for trial in range(3000):
    conf = {i: rng.choice(Gam) for i in range(-6, 7) if rng.random() < 0.5}
    # keep conf a valid generalized-shift point (any point of Gamma^Z is allowed)
    win = (conf.get(-2, BLANK), conf.get(-1, BLANK), conf.get(0, BLANK))
    a, bb, c, e, f, g = affine(win)
    u, v = eta(conf); u2, v2 = eta(Phi(conf)[0])
    if (a * u + bb * v + c, e * u + f * v + g) != (u2, v2): bad += 1
    checked += 1
    nonid += (Gmap(win)[0] != win or Gmap(win)[1] != 0)
print(f"D1 eta(Phi(x)) == A_w(eta(x)) exactly for {checked} random points ({nonid} of them with a non-identity window): mismatches = {bad}")
# rectangles I_w x J_w pairwise disjoint (buffer gaps) and affine images stay in [0,1]^2
def rect(win):
    x2, x1, x0 = win
    ulo = Fr(alpha(x0), B); vlo = Fr(alpha(x1), B) + Fr(alpha(x2), B**2)
    return (ulo, ulo + Fr(1, B)), (vlo, vlo + Fr(1, B**2))
wins = list(itertools.product(Gam, repeat=3)); R = {w: rect(w) for w in wins}
overlap = 0; gap_min = None
for w1, w2 in itertools.combinations(wins, 2):
    (u1, v1), (u2, v2) = R[w1], R[w2]
    gu = max(u1[0] - u2[1], u2[0] - u1[1]); gv = max(v1[0] - v2[1], v2[0] - v1[1]); g = max(gu, gv)
    if g <= 0: overlap += 1
    else: gap_min = g if gap_min is None else min(gap_min, g)
print(f"D2 {len(wins)} cylinder rectangles: overlapping pairs = {overlap}; smallest l_inf gap = {gap_min} (>0 means disjoint)")
out_of_square = 0
for w in wins:
    a, bb, c, e, f, g = affine(w); (ul, uh), (vl, vh) = R[w]
    for uu in (ul, uh):
        for vv in (vl, vh):
            x, y = a * uu + bb * vv + c, e * uu + f * vv + g
            if not (0 <= x <= 1 and 0 <= y <= 1): out_of_square += 1
print("D3 corner images of every cylinder rectangle inside [0,1]^2: violations =", out_of_square)

# ---------- E. Le Cam identity and output-budget bound (exact) ----------
rng = random.Random(9); viol = 0
for trial in range(400):
    nm = rng.randint(2, 6)
    P0 = [Fr(rng.randint(0, 9)) for _ in range(nm)]; P1 = [Fr(rng.randint(0, 9)) for _ in range(nm)]
    if sum(P0) == 0 or sum(P1) == 0: continue
    s0, s1 = sum(P0), sum(P1); P0 = [x / s0 for x in P0]; P1 = [x / s1 for x in P1]
    tv = sum(abs(a - b) for a, b in zip(P0, P1)) / 2
    acc_brute = max(sum((P0[m] if dec[m] == 0 else P1[m]) for m in range(nm)) / 2 for dec in itertools.product((0, 1), repeat=nm))
    if acc_brute != (1 + tv) / 2: viol += 1
print("E1 Bayes accuracy for uniform binary target = (1 + TV(P0,P1))/2: violations =", viol, "(400 random channels, brute force over all decoders)")
viol = 0
for mT in (3, 4, 5):
    for k in range(1, mT + 1):
        # target uniform on mT values, memory = full target; decoders with <= k distinct outputs
        best = max(sum(1 for t in range(mT) if beta[t] == t) for beta in itertools.product(range(mT), repeat=mT) if len(set(beta)) <= k)
        if Fr(best, mT) != Fr(k, mT): viol += 1
print("E2 accuracy with output budget k on a uniform target of m values equals k/m even with full memory: violations =", viol)
