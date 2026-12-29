from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict

def matmul(P, Q):
    n = len(P)
    return [[sum(P[i][k] * Q[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

print("=== A. Audit CE-S1-01 and valid chain (exact) ===")
Pv = [[Fr(1,4), Fr(1,4), Fr(1,3), Fr(1,6)],
      [Fr(1,3), Fr(1,6), Fr(1,4), Fr(1,4)],
      [Fr(1,5), Fr(1,10), Fr(2,5), Fr(3,10)],
      [Fr(1,10), Fr(1,5), Fr(1,2), Fr(1,5)]]
Pb = [r[:] for r in Pv]; Pb[1] = [Fr(1,2), Fr(1,4), Fr(1,8), Fr(1,8)]
assert all(sum(r) == 1 for r in Pv) and all(sum(r) == 1 for r in Pb)
blk = {0: 'a', 1: 'a', 2: 'b', 3: 'b'}
def toB(P, x): return sum(P[x][j] for j in (2, 3))
for nm, P in (("valid", Pv), ("bad", Pb)):
    P2 = matmul(P, P)
    print(nm, "1-step P(.,b):", [str(toB(P, x)) for x in range(4)], " 2-step P^2(.,b):", [str(toB(P2, x)) for x in range(4)])

print("=== B. Belief-Markov tests (exact), finite latent-trajectory models, noiseless Y=X ===")
def belief_process(trajs):
    """trajs: list of (prob, xs). Returns list of (prob, tuple(marginal belief P(X_t=1|y_0:t)), tuple(posterior over trajectory index set))"""
    T = len(trajs[0][1]); out = []
    for p, xs in trajs:
        ys = xs
        mb, pl = [], []
        for t in range(T):
            cons = [(q, zs) for q, zs in trajs if zs[:t+1] == ys[:t+1]]
            tot = sum(q for q, _ in cons)
            mb.append(sum(q * zs[t] for q, zs in cons) / tot)
            pl.append(frozenset(zs for _, zs in cons))
        out.append((p, tuple(mb), tuple(pl)))
    return out
def markov_gap(paths, idx):
    """paths: list of (prob, tuple). max over t, histories of |P(next|history)-P(next|current)|"""
    T = len(paths[0][idx]); gap = Fr(0); worst = None
    for t in range(T - 1):
        hist = defaultdict(lambda: defaultdict(Fr)); cur = defaultdict(lambda: defaultdict(Fr))
        for p, *rest in paths:
            b = rest[idx - 1]
            hist[b[:t+1]][b[t+1]] += p; cur[b[t]][b[t+1]] += p
        for h, d in hist.items():
            tot = sum(d.values()); ct = sum(cur[h[-1]].values())
            for nxt in set(d) | set(cur[h[-1]]):
                g = abs(d.get(nxt, 0) / tot - cur[h[-1]].get(nxt, 0) / ct)
                if g > gap: gap, worst = g, (t, h, nxt, d.get(nxt, 0) / tot, cur[h[-1]].get(nxt, 0) / ct)
    return gap, worst
models = {
  "A manuscript model: X0=0, X_t=M (t>=1), M hidden uniform, horizon 5": [(Fr(1,2), (0,) + (m,) * 4) for m in (0, 1)],
  "A2 same, horizon 2 only (two time points)": [(Fr(1,2), (0, m)) for m in (0, 1)],
  "B corrected: X=(0,M,0,M), M hidden uniform": [(Fr(1,2), (0, m, 0, m)) for m in (0, 1)],
}
for nm, tr in models.items():
    bp = belief_process(tr)
    g1 = markov_gap([(p, mb) for p, mb, _ in bp], 1) if False else None
    paths_m = [(p, mb) for p, mb, _ in bp]
    gm, wm = markov_gap(paths_m, 1)
    paths_l = [(p, pl) for p, _, pl in bp]
    gl, wl = markov_gap(paths_l, 1)
    print(nm)
    print("   belief about X_t alone: Markov gap =", gm, ("(t, history, next, P(next|history), P(next|current)) = " + str(wm)) if gm else "")
    print("   belief about full latent (posterior over M, which determines X_t): Markov gap =", gl)

print("=== C. Audit HMM (persistence 4/5, accuracy 9/10, Y_0 observed at t=0, T=4) ===")
Pi = {0: {0: Fr(4,5), 1: Fr(1,5)}, 1: {0: Fr(1,5), 1: Fr(4,5)}}
Lm = {0: {0: Fr(9,10), 1: Fr(1,10)}, 1: {0: Fr(1,10), 1: Fr(9,10)}}
def alpha_post(ys):
    a = {x: Fr(1, 2) * Lm[x][ys[0]] for x in (0, 1)}
    for y in ys[1:]:
        a = {x2: sum(a[x] * Pi[x][x2] for x in (0, 1)) * Lm[x2][y] for x2 in (0, 1)}
    s = a[0] + a[1]; return s, a[1] / s
joint = defaultdict(Fr)
for xs in product((0, 1), repeat=4):
    px = Fr(1, 2)
    for i in range(3): px *= Pi[xs[i]][xs[i+1]]
    for ys in product((0, 1), repeat=4):
        py = Fr(1)
        for i in range(4): py *= Lm[xs[i]][ys[i]]
        joint[(xs[3], ys)] += px * py
ok = True
for ys in product((0, 1), repeat=4):
    tot = joint[(0, ys)] + joint[(1, ys)]
    s, b = alpha_post(ys)
    ok &= (tot == s and joint[(1, ys)] / tot == b)
print("recursive filter equals brute-force joint on all 16 histories:", ok, "; sum P(y) =", sum(alpha_post(ys)[0] for ys in product((0, 1), repeat=4)))
for ys in ((0,0,0,0), (1,0,0,0)):
    s, b = alpha_post(ys); print(ys, "P(y) =", s, " posterior =", b, "~", float(b))

print("=== D. Audit CT-3 order-2 chain ===")
p = {(0,0): Fr(1,10), (0,1): Fr(3,5), (1,0): Fr(2,5), (1,1): Fr(9,10)}  # key (x_t, x_{t-1}) -> P(next=1)
S = [(0,0), (0,1), (1,0), (1,1)]
def step(z, nx): return (nx, z[0])
T = {z: {} for z in S}
for z in S:
    T[z][step(z, 1)] = p[z]; T[z][step(z, 0)] = 1 - p[z]
pi = {(0,0): Fr(2,5), (0,1): Fr(1,10), (1,0): Fr(1,10), (1,1): Fr(2,5)}
new = defaultdict(Fr)
for z in S:
    for z2, q in T[z].items(): new[z2] += pi[z] * q
print("claimed pi stationary:", dict(new) == pi, "; sum =", sum(pi.values()))
num = pi[(0,0)] * p[(0,0)] + pi[(0,1)] * p[(0,1)]; den = pi[(0,0)] + pi[(0,1)]
print("P(X_{t+1}=1 | X_t=0) under pi =", num / den, "; true conditional given lag 2: 1/10 vs 3/5, spread =", p[(0,1)] - p[(0,0)])

print("=== E. Audit parity example (4 fair bits) ===")
H = list(product((0, 1), repeat=4))
def risk(featfun, target):
    g = defaultdict(lambda: defaultdict(int))
    for h in H: g[featfun(h)][target(h)] += 1
    return Fr(len(H) - sum(max(d.values()) for d in g.values()), len(H))
par = lambda h: sum(h) % 2
print("parity | full history risk:", risk(lambda h: h, par), "| last-3 window risk:", risk(lambda h: h[1:], par), "| last-1 risk:", risk(lambda h: h[3:], par))
print("final bit | last-1 risk:", risk(lambda h: h[3:], lambda h: h[3]))

print("=== F. Doubling map: translation-invariant error is uniform in x (circle metric) ===")
def cd(v):
    v = v % 1; return min(v, 1 - v)
c = Fr(1, 10 ** 6)
samples = [Fr(k, 997) for k in range(0, 997, 37)] + [Fr(1, 2) - Fr(1, 10 ** 7), Fr(1, 3), Fr(1, 10)]
allsame = True
for n in range(1, 25):
    vals = set()
    for x in samples:
        a = x; b = x
        for _ in range(n):
            a = (2 * a + c) % 1; b = (2 * b) % 1
        vals.add(cd(a - b))
    allsame &= (len(vals) == 1 and vals == {cd((2 ** n - 1) * c)})
print("d(Phi^n x, F^n x) identical across", len(samples), "x values and equal to cd((2^n-1)c), n=1..24:", allsame)
x = Fr(1, 2) - Fr(1, 10 ** 7)
T2 = lambda v: (2 * v) % 1
print("Euclidean metric at the cut: |T(x+1e-6)-T(x)| =", abs(T2(x + Fr(1, 10**6)) - T2(x)), "(vs 2e-6); circle distance =", cd(T2(x + Fr(1, 10**6)) - T2(x)))
