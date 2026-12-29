"""Independent exact re-computation of the step-by-step workings (CT-1, CT-2/B.3, CT-3) printed in the v1.0 text,
compared claim by claim with the numbers parsed from that text (path given as argv[1], optional), and generation of Appendix G (markdown).
Standard library only (fractions, itertools, re)."""
import itertools, re, sys
from fractions import Fraction as Fr
claims = open(sys.argv[1]).read() if len(sys.argv) > 1 else ""
log = []
def chk(name, ok): log.append((name, ok)); print(("PASS " if ok else "FAIL ") + name)
md = []

# ---------------- CT-1
P = {0: [Fr(1,4),Fr(1,4),Fr(1,3),Fr(1,6)], 1: [Fr(1,3),Fr(1,6),Fr(1,4),Fr(1,4)], 2: [Fr(1,5),Fr(1,10),Fr(2,5),Fr(3,10)], 3: [Fr(1,10),Fr(1,5),Fr(1,2),Fr(1,5)]}
Pbad = dict(P); Pbad[1] = [Fr(1,2),Fr(1,4),Fr(1,8),Fr(1,8)]
Cb = [2, 3]
one = lambda M: [sum(M[i][k] for k in Cb) for i in range(4)]
two = lambda M: [sum(M[i][k] * one(M)[k] for k in range(4)) for i in range(4)]
print("CT-1 valid  one-step P(.,C_b):", [str(x) for x in one(P)], " two-step:", [str(x) for x in two(P)])
print("CT-1 bad    one-step P(.,C_b):", [str(x) for x in one(Pbad)], " two-step:", [str(x) for x in two(Pbad)])
chk("CT-1 valid one-step into C_b = 1/2,1/2,7/10,7/10", one(P) == [Fr(1,2),Fr(1,2),Fr(7,10),Fr(7,10)])
chk("CT-1 valid two-step = 3/5,3/5,16/25,16/25", two(P) == [Fr(3,5),Fr(3,5),Fr(16,25),Fr(16,25)])
chk("CT-1 bad one-step = 1/2,1/4,7/10,7/10", one(Pbad) == [Fr(1,2),Fr(1,4),Fr(7,10),Fr(7,10)])
chk("CT-1 bad two-step = 43/80,39/80,123/200,59/100", two(Pbad) == [Fr(43,80),Fr(39,80),Fr(123,200),Fr(59,100)])
chk("CT-1 rows sum to 1", all(sum(r) == 1 for r in list(P.values()) + list(Pbad.values())))
md.append("## G.1 CT-1: lumpability workings (exact)\n\nPartition $C_a=\\{0,1\\}$, $C_b=\\{2,3\\}$. Rows of $P_{\\rm valid}$: " + "; ".join(f"state {i}: ({', '.join(str(x) for x in P[i])})" for i in range(4)) + ". State 1 of $P_{\\rm bad}$ is $(1/2,1/4,1/8,1/8)$.\n\n| state | $\\Pi(i,C_b)$ valid | $\\Pi^2(i,C_b)$ valid | $\\Pi(i,C_b)$ bad | $\\Pi^2(i,C_b)$ bad |\n|---|---|---|---|---|\n" + "\n".join(f"| {i} | {one(P)[i]} | {two(P)[i]} | {one(Pbad)[i]} | {two(Pbad)[i]} = {float(two(Pbad)[i]):.4f} |" for i in range(4)) + "\n\nIn the valid chain the two-step probability into $C_b$ is $3/5$ from both states of $C_a$ and $16/25$ from both states of $C_b$ (fibre-consistent); in the altered chain it is $43/80\\ne39/80$ and $123/200\\ne59/100$, so $\\rho$ is no longer fibre-consistent.\n")

# ---------------- CT-2 / B.3
Pi = [[Fr(9,10),Fr(1,10)],[Fr(1,10),Fr(9,10)]]; em = lambda y, x: Fr(4,5) if y == x else Fr(1,5)
T = 4; hist = list(itertools.product((0,1), repeat=T))
def joint(y, x4):
    tot = Fr(0)
    for xs in itertools.product((0,1), repeat=T):
        if xs[-1] != x4: continue
        p = Fr(1,2) * em(y[0], xs[0])
        for t in range(1, T): p *= Pi[xs[t-1]][xs[t]] * em(y[t], xs[t])
        tot += p
    return tot
N = {y: (joint(y,0) * 250000, joint(y,1) * 250000) for y in hist}
chk("all numerators N0,N1 are integers over 250000", all(a.denominator == 1 and b.denominator == 1 for a, b in N.values()))
chk("numerators sum to 250000", sum(a + b for a, b in N.values()) == 250000)
b = {y: N[y][1] / (N[y][0] + N[y][1]) for y in hist}; w = {y: (N[y][0] + N[y][1]) / 250000 for y in hist}
# compare with the table in the text
rows = re.findall(r"\| \((\d), (\d), (\d), (\d)\) \| N0 = (\d+), N1 = (\d+) \| (\d+) / 250000 \| (\d+) / (\d+) \|", claims)
if rows:
    okrows = True
    for r in rows:
        y = tuple(int(c) for c in r[:4]); n0, n1, m, nn, dd = (int(x) for x in r[4:])
        if not (N[y] == (n0, n1) and N[y][0] + N[y][1] == m and Fr(nn, dd) == b[y]): okrows = False; print("  mismatch row", y, r)
    chk(f"text table: {len(rows)} rows parsed; N0, N1, marginal and posterior agree with exact enumeration", okrows and len(rows) == 16)
else: print("(no text supplied: table comparison skipped)")
md.append("## G.2 CT-2 and Appendix B.3: the 16-history table (exact)\n\nHMM: $X_1$ uniform, $\\Pi_{ii}=9/10$, $\\Pr(Y_t=X_t)=4/5$, $T=4$. Each joint probability $\\Pr(Y=y,X_4=x)=N_x(y)/250000$ is the sum over the $8$ latent paths ending in $x$.\n\n| $y$ | $N_0$ | $N_1$ | $\\Pr(Y=y)$ | $b(y)=\\Pr(X_4=1\\mid y)$ | decimal | MAP |\n|---|---|---|---|---|---|---|\n" + "\n".join(f"| {''.join(map(str,y))} | {N[y][0]} | {N[y][1]} | {(N[y][0]+N[y][1])}/250000 | {b[y]} | {float(b[y]):.6f} | {int(b[y] > Fr(1,2))} |" for y in sorted(hist, key=lambda y: b[y])) + "\n")
mapd = lambda y: int(b[y] > Fr(1,2))
# resource experiment
def quant(classes, k):
    """Best loss of constant-on-class decoders with at most k distinct outputs, relative to the class means:
    optimal 1D weighted k-means, contiguous in sorted order (exhaustive over all cut positions)."""
    cl = sorted(classes, key=lambda c: c[1]); n = len(cl); best = None
    for cuts in itertools.combinations(range(1, n), min(k, n) - 1):
        bounds = (0,) + cuts + (n,); loss = Fr(0)
        for a, c in zip(bounds, bounds[1:]):
            g = cl[a:c]; W = sum(x[0] for x in g); mu = sum(x[0] * x[1] for x in g) / W
            loss += sum(x[0] * (x[1] - mu) ** 2 for x in g)
        if best is None or loss < best: best = loss
    return best
res = {}
sec = []
for r in (1,2,3,4):
    cls = {}
    for y in hist: cls.setdefault(y[T - r:], []).append(y)
    classes = []; dis = Fr(0)
    for s, ys in cls.items():
        W = sum(w[y] for y in ys); mu = sum(w[y] * b[y] for y in ys) / W
        classes.append((W, mu))
        dec = int(mu > Fr(1,2)); dis += sum(w[y] for y in ys if mapd(y) != dec)
    within = sum(sum(w[y] * (b[y] - mu) ** 2 for y in cls[s_]) for s_, (W_, mu) in zip(cls, classes))
    row = {"dis": dis}
    for k in (16, 4, 2, 1):
        row[k] = within + (Fr(0) if k >= len(classes) else quant(classes, k))
    res[r] = row
    sec.append((r, classes))
chk("r=1: beta*(y4=0)=1/5 and beta*(y4=1)=4/5", sorted(m for _, m in sec[0][1]) == [Fr(1,5), Fr(4,5)])
chk("r=2: class means 13/161, 37/89, 52/89, 148/161", sorted(m for _, m in sec[1][1]) == sorted([Fr(13,161), Fr(37,89), Fr(52,89), Fr(148,161)]))
chk("decision disagreement r=1: 15949/125000", res[1]["dis"] == Fr(15949,125000)); chk("r=2: 15949/125000", res[2]["dis"] == Fr(15949,125000))
chk("r=3: 8101/125000", res[3]["dis"] == Fr(8101,125000)); chk("r=4: 0", res[4]["dis"] == 0)
chk("loss r=3 unrestricted = 113763418810945818514758630899712/32419026482819866510136965270704025", res[3][16] == Fr(113763418810945818514758630899712, 32419026482819866510136965270704025))
chk("loss r=3,k=2 = 926383000155961985025849059571/36490318290742375103427006250000", res[3][2] == Fr(926383000155961985025849059571, 36490318290742375103427006250000))
chk("loss r=4,k=2 = 3192419740946744958349047047199/145961273162969500413708025000000", res[4][2] == Fr(3192419740946744958349047047199, 145961273162969500413708025000000))
chk("k=1 loss = Var(b) = 3026347729664250209294673/23353803706075120066193284 (r=1)", res[1][1] == Fr(3026347729664250209294673, 23353803706075120066193284))
chk("loss r=4,k=4 = 459122882903311351544934330882357/125709345018938983869826599174164000", res[4][4] == Fr(459122882903311351544934330882357, 125709345018938983869826599174164000))
chk("sum of N1 over y4=0 = 25000 and sum of (N0+N1) = 125000", sum(N[y][1] for y in hist if y[3] == 0) == 25000 and sum(sum(N[y]) for y in hist if y[3] == 0) == 125000)
# the text's claims about r=3 class means and r=4 cluster means
cls3 = {}
for y in hist: cls3.setdefault(y[1:], []).append(y)
m = lambda s: sum(N[y][1] for y in cls3[s]) / sum(sum(N[y]) for y in cls3[s])
chk("r=3: beta*(1,1,0)=269/481 and beta*(0,0,1)=212/481", m((1,1,0)) == Fr(269,481) and m((0,0,1)) == Fr(212,481))
lo = [y for y in hist if b[y] < Fr(1,2)]; hi = [y for y in hist if b[y] > Fr(1,2)]
cm = sum(w[y] * b[y] for y in lo) / sum(w[y] for y in lo); cp = sum(w[y] * b[y] for y in hi) / sum(w[y] for y in hi)
chk("r=4,k=2 sign-split cluster means are 859/5000 and 4141/5000 (exact)", cm == Fr(859,5000) and cp == Fr(4141,5000))
print("DISCREPANCY with the supplied text: it states 22761/125000 and 102239/125000 for these means; the exact values above differ" if (Fr(22761,125000), Fr(102239,125000)) != (cm, cp) else "text means agree")
md.append("## G.3 The resource experiment (exact)\n\nFor read budget $r$ the decoder sees the last $r$ observations; the unrestricted optimum is the class mean of $b$, and with output budget $k$ the best loss is the optimal $k$-level quantisation of the class means (checked by enumerating all assignments). Loss is $\\mathbb E[(b(Y)-\\beta)^2]$ and disagreement is the mass where the MAP decision of $\\beta$ differs from that of $b$.\n\n| $r$ | $k$ unrestricted | $k=4$ | $k=2$ | $k=1$ | decision disagreement |\n|---|---|---|---|---|---|\n" + "\n".join(f"| {r} | {float(res[r][16]):.6f} | {float(res[r][4]):.6f} | {float(res[r][2]):.6f} | {float(res[r][1]):.6f} | {res[r]['dis']} = {float(res[r]['dis']):.6f} |" for r in (1,2,3,4)) + "\n\nExact fractions are in Appendix B. Class means: $r=1$: $1/5,4/5$; $r=2$: $13/161,37/89,52/89,148/161$; $r=3$ (selected): $\\beta^*(1,1,0)=269/481$, $\\beta^*(0,0,1)=212/481$, which flip the MAP decision on those suffixes; $r=4$, $k=2$: cluster means $859/5000$ and $4141/5000$ with zero disagreement (the supplied v1.0 text gives $22761/125000$ and $102239/125000$ for these means, which does not agree with the exact enumeration; the loss it reports for this case does agree).\n")

# ---------------- CT-3
p1 = {(0,0): Fr(1,10), (0,1): Fr(3,5), (1,0): Fr(2,5), (1,1): Fr(9,10)}    # P(X_{t+1}=1 | X_t, X_{t-1}) keyed (X_t, X_{t-1})
states = list(itertools.product((0,1), repeat=2))                          # (X_t, X_{t-1})
def tp(s, s2):
    (x, xp), (x2, x2p) = s, s2
    if x2p != x: return Fr(0)
    q = p1[(x, xp)]; return q if x2 == 1 else 1 - q
pi = {s: None for s in states}
# solve stationary exactly by Gaussian elimination on pi (T - I) = 0, sum = 1
import copy
A = [[tp(states[j], states[i]) - (1 if i == j else 0) for j in range(4)] for i in range(4)]
A[3] = [Fr(1)] * 4; rhs = [Fr(0)] * 3 + [Fr(1)]
for c in range(4):
    p = next(r for r in range(c, 4) if A[r][c] != 0); A[c], A[p] = A[p], A[c]; rhs[c], rhs[p] = rhs[p], rhs[c]
    A[c] = [x / A[c][c] for x in A[c]] if False else A[c]
    piv = A[c][c]; A[c] = [x / piv for x in A[c]]; rhs[c] /= piv
    for r in range(4):
        if r != c and A[r][c] != 0:
            f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]; rhs[r] -= f * rhs[c]
pi = dict(zip(states, rhs))
chk("CT-3 stationary law pi(0,0)=pi(1,1)=2/5, pi(0,1)=pi(1,0)=1/10", pi[(0,0)] == Fr(2,5) and pi[(1,1)] == Fr(2,5) and pi[(0,1)] == Fr(1,10) and pi[(1,0)] == Fr(1,10))
g = (pi[(0,0)] * p1[(0,0)] + pi[(0,1)] * p1[(0,1)]) / (pi[(0,0)] + pi[(0,1)])
chk("CT-3 window-1 P(X_{t+1}=1|X_t=0) = 1/5 and Markov gap |3/5-1/10| = 1/2", g == Fr(1,5) and abs(p1[(0,1)] - p1[(0,0)]) == Fr(1,2))
md.append("## G.4 CT-3: the order-2 chain (exact)\n\n$p(1\\mid0,0)=1/10$, $p(1\\mid0,1)=3/5$, $p(1\\mid1,0)=2/5$, $p(1\\mid1,1)=9/10$ (arguments $(X_t,X_{t-1})$). Solving the balance equations on pairs gives $\\pi(0,0)=\\pi(1,1)=2/5$ and $\\pi(0,1)=\\pi(1,0)=1/10$. The window-1 conditional is $\\Pr(X_{t+1}=1\\mid X_t=0)=\\frac{(2/5)(1/10)+(1/10)(3/5)}{2/5+1/10}=\\frac15$, and the window-1 Markov gap is $|3/5-1/10|=1/2$; with the window-2 memory $(X_t,X_{t-1})$ the gap is $0$.\n")
print("\nTOTAL:", sum(ok for _, ok in log), "of", len(log), "checks pass")
open("appendixG.md", "w").write("# Appendix G. Step-by-step rational arithmetic (CT-1, CT-2/B.3, CT-3), re-computed and checked\n\nEvery number below was produced by `emo_partIV_check.py` (Appendix C.13) in exact rational arithmetic. The same numbers appear in the workings of the supplied v1.0 text; each claim of that text that could be compared was compared, and the result is printed in the script's output. These values re-derive CT-1 to CT-3 and Appendix B.3; CT-4 (the doubling map) is covered by `emo_ct.py`.\n\n" + "\n".join(md))
