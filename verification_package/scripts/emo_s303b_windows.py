"""EMO-S3-03b, other window sizes and alphabets: exact check of the Moore-rectangle hypotheses of Theorem J.1 for bijective generalized shifts
Phi = sigma^D o G on Gamma^Z with window positions {-(w-1),...,0}, alphabet size b, B = 2b+1, alpha(s) = 2s+1.
For each (b, w): (1) find a window map (pi, D), D in {-1,0,+1}, whose b^w image cylinders are pairwise disjoint (hence Phi bijective), using all three shift values;
(2) depth (p,q) = (2,w): all b^(p+q) rectangles and their exact affine images are pairwise disjoint, lie in the open square, with positive scalings;
(3) eta(Phi(x)) = A_w(eta(x)) exactly (rationals) on random finite-support points.  Python 3 standard library only.  This is a finite exact check, not a proof for all (b,w)."""
import itertools, random, sys
from fractions import Fraction as Fr
sys.setrecursionlimit(10000)
def run(b, w, seed0=0):
    B = 2 * b + 1; al = lambda s: 2 * s + 1; WINS = list(itertools.product(range(b), repeat=w)); pos = list(range(-(w - 1), 1))
    def spec(pi_w, d): return {pos[i] - d: pi_w[i] for i in range(w)}
    def disj(s1, s2): return any(s1[j] != s2[j] for j in s1 if j in s2)
    def search(seed, budget=200000):
        rng = random.Random(seed); cnt = [0]
        cands = [(p, d) for p in WINS for d in (-1, 0, 1)]
        def rec(i, ch, specs):
            if i == len(WINS): return ch
            cnt[0] += 1
            if cnt[0] > budget: return None
            cs = cands[:]; rng.shuffle(cs)
            for (p, d) in cs:
                sp = spec(p, d)
                if all(disj(sp, s) for s in specs):
                    r = rec(i + 1, ch + [(p, d)], specs + [sp])
                    if r: return r
            return None
        return rec(0, [], [])
    sol = None
    for seed in range(seed0, seed0 + 400):
        sol = search(seed)
        if sol and {d for (_, d) in sol} == {-1, 0, 1}: break
    if not sol: return f"b={b}, w={w}: no window map found within the search budget (nothing is claimed for this case)"
    PI = {w_: sol[i][0] for i, w_ in enumerate(WINS)}; D = {w_: sol[i][1] for i, w_ in enumerate(WINS)}
    specs = [spec(PI[w_], D[w_]) for w_ in WINS]; ok1 = all(disj(a, c) for a, c in itertools.combinations(specs, 2))
    def affine(wd):
        x = dict(zip(pos, wd)); g = dict(zip(pos, PI[wd])); d = D[wd]
        cu = Fr(al(g[0]) - al(x[0]), B); cv = sum(Fr(al(g[-i]) - al(x[-i]), B ** i) for i in range(1, w))
        if d == 0: return (Fr(1), cu, Fr(1), cv)
        if d == 1: return (Fr(B), Fr(B) * cu - al(g[0]), Fr(1, B), (cv + al(g[0])) / B)
        return (Fr(1, B), (cu + al(g[-1])) / B, Fr(B), Fr(B) * cv - al(g[-1]))
    P, Q = 2, w
    words = [dict(zip(range(-Q, P), t)) for t in itertools.product(range(b), repeat=P + Q)]
    dom = []; img = []; scale = True
    for wd in words:
        a, c, f, g = affine(tuple(wd[j] for j in pos))
        ul = sum(Fr(al(wd[i]), B ** (i + 1)) for i in range(P)); vl = sum(Fr(al(wd[-i]), B ** i) for i in range(1, Q + 1))
        du = Fr(1, B ** P); dv = Fr(1, B ** Q); dom.append(((ul, ul + du), (vl, vl + dv))); img.append(((a * ul + c, a * (ul + du) + c), (f * vl + g, f * (vl + dv) + g))); scale &= a > 0 and f > 0
    touch = lambda p_, q_: max(p_[0], q_[0]) <= min(p_[1], q_[1])
    ov = lambda rs: sum(1 for r1, r2 in itertools.combinations(rs, 2) if touch(r1[0], r2[0]) and touch(r1[1], r2[1]))
    inside = lambda rs: all(0 < r[0][0] and r[0][1] < 1 and 0 < r[1][0] and r[1][1] < 1 for r in rs)
    def eta(conf, K=16):
        u = sum(Fr(al(conf.get(i, 0)), B ** (i + 1)) for i in range(K)) + Fr(al(0), B ** (K + 1)) / (1 - Fr(1, B))
        v = sum(Fr(al(conf.get(-i, 0)), B ** i) for i in range(1, K + 1)) + Fr(al(0), B ** (K + 1)) / (1 - Fr(1, B))
        return u, v
    def Phi(conf):
        wd = tuple(conf.get(j, 0) for j in pos); c = dict(conf)
        for j, s in zip(pos, PI[wd]): c[j] = s
        return {i - D[wd]: s for i, s in c.items()}
    rng = random.Random(5); bad = 0
    for _ in range(1500):
        conf = {i: rng.randrange(b) for i in range(-7, 8) if rng.random() < 0.6}
        wd = tuple(conf.get(j, 0) for j in pos); a, c, f, g = affine(wd); u, v = eta(conf); u2, v2 = eta(Phi(conf))
        if (a * u + c, f * v + g) != (u2, v2): bad += 1
    return (f"b={b}, w={w}: windows {len(WINS)}, shifts used {sorted(set(D.values()))}, image cylinders disjoint {ok1}; depth (2,{Q}): {len(words)} rectangles, "
            f"domain overlapping pairs {ov(dom)}, image overlapping pairs {ov(img)}, inside open square (domain, image) {inside(dom)}/{inside(img)}, positive scalings {scale}; "
            f"conjugacy mismatches on 1500 random points: {bad}")
for b, w in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)): print(run(b, w))
