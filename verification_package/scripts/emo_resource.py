from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict

# ---- same HMM as CT-2: 2 hidden states, noisy observations, T=4 ----
Pi = {0: {0: Fr(9,10), 1: Fr(1,10)}, 1: {0: Fr(1,10), 1: Fr(9,10)}}
Lam = {0: {0: Fr(4,5), 1: Fr(1,5)}, 1: {0: Fr(1,5), 1: Fr(4,5)}}
prior = {0: Fr(1,2), 1: Fr(1,2)}
T = 4
hist = {}
for ys in product((0, 1), repeat=T):
    a = dict(prior)
    for y in ys:
        a = {x2: sum(a[x] * Pi[x][x2] for x in (0, 1)) * Lam[x2][y] for x2 in (0, 1)}
    Py = a[0] + a[1]
    hist[ys] = (Py, a[1] / Py)          # (P(ys), b = P(x_T=1 | ys))

def joint_for(design, r):
    """Return list of (weight, b, readword) for decoder allowed to read last r symbols of the memory word."""
    out = []
    for ys, (Py, b) in hist.items():
        if design == "noisy1":
            for m, q in ((ys[-1], Fr(9,10)), (1 - ys[-1], Fr(1,10))):
                out.append((Py * q, b, m))
        else:
            L = {"win1": 1, "win2": 2, "win3": 3, "full": 4}[design]
            word = ys[-L:]
            out.append((Py, b, word[-min(r, L):]))
    return out

def group(rows):
    w = defaultdict(Fr); wb = defaultdict(Fr)
    for p, b, m in rows:
        w[m] += p; wb[m] += p * b
    return w, wb

def l2_unrestricted(rows):
    w, wb = group(rows)
    beta = {m: wb[m] / w[m] for m in w}
    return sum(p * (b - beta[m]) ** 2 for p, b, m in rows), beta, w

def quant_cost(values_weights, k):
    """exact optimal k-block quantisation cost (L2) of weighted scalars; contiguous blocks are optimal in 1-D.
    returns (cost, block_means_by_value)"""
    vw = sorted(values_weights)
    n = len(vw)
    S0 = [Fr(0)]; S1 = [Fr(0)]; S2 = [Fr(0)]
    for v, w in vw:
        S0.append(S0[-1] + w); S1.append(S1[-1] + w * v); S2.append(S2[-1] + w * v * v)
    def cost(i, j):
        w = S0[j] - S0[i]
        if w == 0: return Fr(0)
        return (S2[j] - S2[i]) - (S1[j] - S1[i]) ** 2 / w
    k = min(k, n)
    INF = None
    dp = [[None] * (n + 1) for _ in range(k + 1)]
    cut = [[None] * (n + 1) for _ in range(k + 1)]
    dp[0][0] = Fr(0)
    for kk in range(1, k + 1):
        for j in range(1, n + 1):
            best = None; bi = None
            for i in range(kk - 1, j):
                if dp[kk - 1][i] is None: continue
                c = dp[kk - 1][i] + cost(i, j)
                if best is None or c < best:
                    best, bi = c, i
            dp[kk][j] = best; cut[kk][j] = bi
    # reconstruct blocks
    blocks = []; j = n; kk = k
    while kk > 0:
        i = cut[kk][j]; blocks.append((i, j)); j = i; kk -= 1
    means = {}
    for i, j in blocks:
        w = S0[j] - S0[i]
        mean = (S1[j] - S1[i]) / w if w else Fr(0)
        for t in range(i, j):
            means[vw[t][0]] = mean
    return dp[k][n], means

def evaluate(design, r, k):
    rows = joint_for(design, r)
    l2u, beta, w = l2_unrestricted(rows)
    if k is None:
        c = beta; qc = Fr(0)
    else:
        qc, means = quant_cost([(beta[m], w[m]) for m in beta], k)
        c = {m: means[beta[m]] for m in beta}
    loss = l2u + qc
    dis = sum(p for p, b, m in rows if (b > Fr(1, 2)) != (c[m] > Fr(1, 2)))
    return loss, dis

def f(x): return f"{float(x):.6f}"

print("=== Table A: identical stored memory (full history, 4 symbols); vary read budget r and output budget k ===")
print("r | k=inf: L2 / decision-disagree | k=4: L2 | k=2: L2 / dis | k=1: L2 / dis")
tableA = {}
for r in (1, 2, 3, 4):
    row = {k: evaluate("full", r, k) for k in (None, 4, 2, 1)}
    tableA[r] = row
    print(f"{r} | {f(row[None][0])} / {f(row[None][1])} | {f(row[4][0])} | {f(row[2][0])} / {f(row[2][1])} | {f(row[1][0])} / {f(row[1][1])}")

print("=== Table B: same read budget, different stored memory (k=inf) ===")
for r in (1, 2, 3):
    vals = {d: evaluate(d, r, None) for d in ("win1", "win2", "win3", "full")}
    print(f"r={r}: " + "; ".join(f"{d}: L2={f(v[0])} dis={f(v[1])}" for d, v in vals.items()))
    eq_all = {d: vals[d] == vals["full"] for d in vals}
    print(f"   exactly equal to full-history observer's usable loss+decision: {eq_all}")

print("=== Table C: noisy 1-bit memory ===")
for k in (None, 2, 1):
    l, d = evaluate("noisy1", 1, k)
    print(f"k={k}: L2={f(l)} dis={f(d)}")

print("=== consistency with earlier CT-2 (unrestricted windows) ===")
print("full r=1..4 L2:", [f(tableA[r][None][0]) for r in (1, 2, 3, 4)], "(earlier: 0.039587, 0.013860, 0.003509, 0.000000)")
print("noisy1 L2/dis:", [f(x) for x in evaluate("noisy1", 1, None)], "(earlier: 0.071987, 0.202074)")

# monotonicity checks
mono_r = all(tableA[r + 1][k][0] <= tableA[r][k][0] for r in (1, 2, 3) for k in (None, 4, 2, 1))
mono_k = all(tableA[r][None][0] <= tableA[r][4][0] <= tableA[r][2][0] <= tableA[r][1][0] for r in (1, 2, 3, 4))
print("loss non-increasing in r:", mono_r, "; non-increasing in k:", mono_k)
# k=1 cost equals variance of b
var_b = sum(Py * b * b for Py, b in hist.values()) - (sum(Py * b for Py, b in hist.values())) ** 2
print("k=1 loss equals Var(b):", evaluate("full", 4, 1)[0] == var_b, "Var(b)=", f(var_b))
# k=1 decision disagreement vs trivial bound
pa = sum(Py for Py, b in hist.values() if b > Fr(1, 2))
print("P(b>1/2)=", f(pa), "-> constant-decision disagreement is", f(min(pa, 1 - pa)), "or", f(max(pa, 1 - pa)))
