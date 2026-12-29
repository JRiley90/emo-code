from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict

def compose(P, Q):
    out = {}
    for x, row in P.items():
        d = {}
        for y, p in row.items():
            for z, q in Q[y].items():
                d[z] = d.get(z, 0) + p * q
        out[x] = d
    return out

def push(Pi, rho):
    out = {}
    for x, row in Pi.items():
        d = {}
        for x2, p in row.items():
            d[rho[x2]] = d.get(rho[x2], 0) + p
        out[x] = d
    return out

def clean(d):
    return {k: v for k, v in d.items() if v != 0}

def markov_gap(joint):
    pab = defaultdict(Fr); pb = defaultdict(Fr); pbc = defaultdict(Fr)
    cs = set()
    for (a, b, c), p in joint.items():
        pab[(a, b)] += p; pb[b] += p; pbc[(b, c)] += p; cs.add(c)
    gap = Fr(0)
    for (a, b), pa in pab.items():
        if pa == 0: continue
        for c in cs:
            g = abs(joint.get((a, b, c), Fr(0)) / pa - pbc[(b, c)] / pb[b])
            gap = max(gap, g)
    return gap

# ---------------- CT-1 ----------------
def ct1():
    print("=== CT-1: finite chain, non-injective rho ===")
    rho = {0: 'a', 1: 'a', 2: 'b', 3: 'b'}
    Pi = {0: {0: Fr(1,2), 1: Fr(1,5), 2: Fr(1,10), 3: Fr(1,5)},
          1: {0: Fr(1,10), 1: Fr(3,5), 2: Fr(1,5), 3: Fr(1,10)},
          2: {0: Fr(1,10), 1: Fr(1,10), 2: Fr(1,2), 3: Fr(3,10)},
          3: {0: Fr(1,5), 1: Fr(0), 2: Fr(2,5), 3: Fr(2,5)}}
    K = {'a': {'a': Fr(7,10), 'b': Fr(3,10)}, 'b': {'a': Fr(1,5), 'b': Fr(4,5)}, 'c': {'c': Fr(1)}}
    Pi_bad = dict(Pi); Pi_bad[1] = {0: Fr(0), 1: Fr(1,5), 2: Fr(1,2), 3: Fr(3,10)}
    for name, P in (("valid", Pi), ("invalid (row 1 altered)", Pi_bad)):
        pu = push(P, rho)
        c_exact = all(clean(pu[x]) == clean(K[rho[x]]) for x in P)
        fibre = all(clean(pu[0]) == clean(pu[1]) for _ in [0]) and clean(pu[2]) == clean(pu[3])
        P2 = compose(P, P); K2 = compose(K, K)
        pu2 = push(P2, rho)
        c_exact2 = all(clean(pu2[x]) == clean(K2[rho[x]]) for x in P)
        inv = all(K[rho[x]].get('c', 0) == 0 for x in P)
        two_b = {x: sum(P2[x].get(z, 0) for z in (2, 3)) for x in (0, 1)}
        joint = defaultdict(Fr)
        for x0, x1, x2 in product(range(4), repeat=3):
            joint[(rho[x0], rho[x1], rho[x2])] += Fr(1, 4) * P[x0].get(x1, 0) * P[x1].get(x2, 0)
        gap = markov_gap(joint)
        print(f"[{name}] C-exact 1-step={c_exact} 2-step={c_exact2} fibre-consistent={fibre} "
              f"Omega_rep forward-invariant(K[a],K[b] put 0 on c)={inv}")
        print(f"   P(block b after 2 steps | x0=0)={two_b[0]}, | x0=1)={two_b[1]}; "
              f"lumped-process Markov gap={gap}")

# ---------------- CT-2 ----------------
def ct2():
    print("=== CT-2: 2-state HMM, stochastic memory ===")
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
        hist[ys] = (Py, a[1] / Py)
    machines = {
        "noisy 1-bit": (lambda m, y: {y: Fr(9,10), 1-y: Fr(1,10)}, 0),
        "exact window 1": (lambda m, y: {y: Fr(1)}, 0),
        "exact window 2": (lambda m, y: {(m[1], y): Fr(1)}, (0, 0)),
        "exact window 3": (lambda m, y: {(m[1], m[2], y): Fr(1)}, (0, 0, 0)),
        "full history": (lambda m, y: {m + (y,): Fr(1)}, ()),
    }
    sum_ok_all = True
    for name, (U, m0) in machines.items():
        J = defaultdict(Fr)
        for ys, (Py, b) in hist.items():
            d = {m0: Fr(1)}
            for y in ys:
                nd = {}
                for m, p in d.items():
                    for m2, q in U(m, y).items():
                        nd[m2] = nd.get(m2, 0) + p * q
                d = nd
            for m, p in d.items():
                J[(ys, m)] += Py * p
        num = defaultdict(Fr); den = defaultdict(Fr)
        for (ys, m), p in J.items():
            num[m] += p * hist[ys][1]; den[m] += p
        beta = {m: num[m] / den[m] for m in den}
        l2 = sum(p * (hist[ys][1] - beta[m]) ** 2 for (ys, m), p in J.items())
        l1 = sum(p * abs(hist[ys][1] - beta[m]) for (ys, m), p in J.items())
        dec_gap = sum(p for (ys, m), p in J.items() if (hist[ys][1] > Fr(1,2)) != (beta[m] > Fr(1,2)))
        acc_y = sum(Py * max(b, 1 - b) for Py, b in hist.values())
        acc_m = sum(den[m] * max(beta[m], 1 - beta[m]) for m in den)
        print(f"[{name}] |M|={len(den)}  L2 loss={float(l2):.6f}  L1 loss={float(l1):.6f}  "
              f"MAP-decision disagreement={float(dec_gap):.6f}  MAP accuracy y={float(acc_y):.5f} m={float(acc_m):.5f}")
    # augmented kernel rows sum to 1 and Markov test via explicit generative law (noisy 1-bit)
    U = machines["noisy 1-bit"][0]
    rows_ok = True
    for x, m in product((0, 1), repeat=2):
        tot = Fr(0)
        for x2 in (0, 1):
            for y in (0, 1):
                for m2, q in U(m, y).items():
                    tot += Pi[x][x2] * Lam[x2][y] * q
        rows_ok &= (tot == 1)
    JZ = defaultdict(Fr); JM = defaultdict(Fr); JX = defaultdict(Fr)
    for x0, x1, x2, x3 in product((0, 1), repeat=4):
        px = prior[x0] * Pi[x0][x1] * Pi[x1][x2] * Pi[x2][x3]
        for y1, y2, y3 in product((0, 1), repeat=3):
            py = Lam[x1][y1] * Lam[x2][y2] * Lam[x3][y3]
            for m1, q1 in U(0, y1).items():
                for m2, q2 in U(m1, y2).items():
                    for m3, q3 in U(m2, y3).items():
                        p = px * py * q1 * q2 * q3
                        JZ[((x1, m1), (x2, m2), (x3, m3))] += p
                        JM[(m1, m2, m3)] += p
                        JX[(x1, x2, x3)] += p
    print(f"[augmented kernel] rows sum to 1 = {rows_ok}; Markov gap Z=(X,M): {markov_gap(JZ)}; "
          f"M alone: {float(markov_gap(JM)):.6f}; X alone: {markov_gap(JX)}")

# ---------------- CT-3 ----------------
def ct3():
    print("=== CT-3: non-Markov observed coordinate ===")
    chains = {
        "order-2": (2, lambda w: Fr(1,10) + Fr(3,10) * w[-1] + Fr(1,2) * w[-2]),
        "order-3": (3, lambda w: Fr(1,5) + Fr(3,10) * w[-1] + Fr(1,5) * w[-2] + Fr(1,4) * w[-3]),
    }
    N = 6
    for name, (k, p1) in chains.items():
        seqs = {}
        for w in product((0, 1), repeat=N):
            pr = Fr(1, 2 ** k)
            for t in range(k, N):
                p = p1(w[:t])
                pr *= p if w[t] == 1 else 1 - p
            seqs[w] = pr
        assert sum(seqs.values()) == 1
        out = []
        for j in (1, 2, 3):
            joint = defaultdict(Fr)
            for w, pr in seqs.items():
                z = lambda t: tuple(w[t - i] for i in range(j))
                joint[(z(3), z(4), z(5))] += pr
            out.append(f"memory length {j}: gap={markov_gap(joint)}")
        print(f"[{name}] " + "; ".join(out))

# ---------------- CT-4 ----------------
def w1(p, q):
    ks = sorted(set(p) | set(q))
    cp = cq = Fr(0); tot = Fr(0)
    for i in range(len(ks) - 1):
        cp += p.get(ks[i], 0); cq += q.get(ks[i], 0)
        tot += abs(cp - cq) * (ks[i + 1] - ks[i])
    return tot

def conv(p, step, n):
    d = {0: Fr(1)}
    for _ in range(n):
        nd = {}
        for x, px in d.items():
            for s, q in step.items():
                nd[x + s] = nd.get(x + s, 0) + px * q
        d = nd
    return d

def ct4():
    print("=== CT-4: error propagation ===")
    c = Fr(1, 100)
    for a in (Fr(1,2), Fr(1), Fr(2), Fr(3)):
        d = [Fr(0)]
        ok = True
        for n in range(1, 7):
            exact = sum(c * a ** i for i in range(n))
            ok &= (exact <= c + a * d[-1]) and (exact == c + a * d[-1])
            d.append(exact)
        print(f"[linear a={a}] delta_1={float(d[1])}, delta_3={float(d[3])}, delta_6={float(d[6])}; "
              f"L4 holds with equality for n=1..6: {ok}")
    phys = {1: Fr(3,5), -1: Fr(2,5)}; model = {1: Fr(1,2), -1: Fr(1,2)}
    ds = [Fr(0)] + [w1(conv(None, phys, n), conv(None, model, n)) for n in range(1, 7)]
    ok = all(ds[n] <= ds[1] + 1 * ds[n - 1] for n in range(2, 7))
    print(f"[random walk, L=1] W1 errors n=1..6: {[str(x) for x in ds[1:]]}; L4 holds: {ok}")
    for eps in (Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
        g = lambda x: 1 if x >= Fr(1, 2) else 0
        xs = Fr(1, 2) - eps / 2
        err2 = abs(g(xs + eps) - g(xs))
        print(f"[threshold, eps={eps}] delta_01={eps}, delta_12=0, error at x*={err2}; "
              f"needed L >= {err2 / eps}")
    cc = Fr(1, 10 ** 6)
    def cd(v):
        v = v % 1
        return min(v, 1 - v)
    ds2 = [Fr(0)]
    ok = True
    for n in range(1, 25):
        d = cd((2 ** n - 1) * cc)
        ok &= d <= cc + 2 * ds2[-1]
        ds2.append(d)
    first = next(n for n in range(1, 25) if ds2[n] >= Fr(1, 4))
    print(f"[doubling map, c=1e-6] circle error n=10: {float(ds2[10]):.6f}, n=18: {float(ds2[18]):.6f}, "
          f"n=19: {float(ds2[19]):.6f}; first n with error >= 1/4: {first}; L4 holds n<=24: {ok}")

ct1(); ct2(); ct3(); ct4()
