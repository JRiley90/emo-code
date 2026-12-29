"""EMO-S3-03b, general statement: for MANY injective window maps, the depth-(p,q) rectangle pieces have pairwise disjoint domain and image rectangles
inside the open square, with orientation-preserving affine branches (the hypotheses of the extension theorem, Section 11.6 / Appendix I).
Window positions {-2,-1,0}, shifts D in {-1,0,1}; Gamma = {0..b-1}; B = 2b+1; alpha(s) = 2s+1.  Exact rational arithmetic; standard library only.
For each alphabet size b, random injective window maps are produced by randomised backtracking (image cylinders pairwise disjoint on all of Gamma^Z,
which is equivalent to injectivity of Phi and, by counting, to bijectivity); for each map every depth in DEPTHS is tested.
"""
import itertools, random, time
from fractions import Fraction as Fr

def run(b, nmaps, seed, depths, budget):
    B = 2 * b + 1; alpha = lambda s: 2 * s + 1
    WINS = list(itertools.product(range(b), repeat=3)); rng = random.Random(seed)
    cands = [(p, d) for p in WINS for d in (-1, 0, 1)]
    spec = lambda p, d: {-2 - d: p[0], -1 - d: p[1], 0 - d: p[2]}
    dis = lambda s1, s2: any(s1[j] != s2[j] for j in s1 if j in s2)
    def search(deadline):
        def rec(i, ch, specs):
            if time.time() > deadline: return None
            if i == len(WINS): return dict(ch)
            cs = cands[:]; rng.shuffle(cs)
            for (p, d) in cs:
                sp = spec(p, d)
                if all(dis(sp, s) for s in specs):
                    r = rec(i + 1, ch + [(WINS[i], (p, d))], specs + [sp])
                    if r: return r
            return None
        return rec(0, [], [])
    def affine(w, PI, D):
        x2, x1, x0 = w; g2, g1, g0 = PI[w]; d = D[w]
        cu = Fr(alpha(g0) - alpha(x0), B); cv = Fr(alpha(g1) - alpha(x1), B) + Fr(alpha(g2) - alpha(x2), B ** 2)
        if d == 0: return (Fr(1), cu, Fr(1), cv)
        if d == 1: return (Fr(B), Fr(B) * cu - alpha(g0), Fr(1, B), (cv + alpha(g0)) / B)
        return (Fr(1, B), (cu + alpha(g1)) / B, Fr(B), Fr(B) * cv - alpha(g1))
    def rect(word, p, q):
        ul = sum(Fr(alpha(word[i]), B ** (i + 1)) for i in range(p)); vl = sum(Fr(alpha(word[-i]), B ** i) for i in range(1, q + 1))
        return (ul, ul + Fr(1, B ** p)), (vl, vl + Fr(1, B ** q))
    touch = lambda p, q: max(p[0], q[0]) <= min(p[1], q[1])
    def pairs_touch(rs): return sum(1 for r1, r2 in itertools.combinations(rs, 2) if touch(r1[0], r2[0]) and touch(r1[1], r2[1]))
    inside = lambda rs: all(0 < r[0][0] and r[0][1] < 1 and 0 < r[1][0] and r[1][1] < 1 for r in rs)
    found = 0; res = {dp: dict(dom=0, img=0, ins=0, orient=0, maps=0) for dp in depths}; used = set()
    t0 = time.time()
    while found < nmaps and time.time() - t0 < budget:
        sol = search(time.time() + 20)
        if not sol: continue
        found += 1; PI = {w: sol[w][0] for w in WINS}; D = {w: sol[w][1] for w in WINS}; used.add(tuple(sorted(set(D.values()))))
        for (P, Q) in depths:
            dom = []; img = []; orient = True
            for t in itertools.product(range(b), repeat=P + Q):
                wd = dict(zip(range(-Q, P), t)); w = (wd[-2], wd[-1], wd[0]); a, c, f, g = affine(w, PI, D)
                (ul, uh), (vl, vh) = rect(wd, P, Q); dom.append(((ul, uh), (vl, vh))); img.append(((a * ul + c, a * uh + c), (f * vl + g, f * vh + g))); orient &= a > 0 and f > 0
            r = res[(P, Q)]; r['maps'] += 1
            r['dom'] += pairs_touch(dom); r['img'] += pairs_touch(img); r['ins'] += int(inside(dom) and inside(img)); r['orient'] += int(orient)
    return found, res, used

for b, nm, dep in ((2, 40, [(1, 2), (2, 3), (3, 3), (2, 4), (3, 4)]), (3, 6, [(1, 2), (2, 3), (3, 3)])):
    found, res, used = run(b, nm, 100 + b, dep, 150)
    print(f"alphabet size b={b}: {found} random injective window maps found; shift-value sets seen: {sorted(used)}")
    for dp, r in res.items():
        print(f"   depth (p,q)={dp}: maps tested {r['maps']}; touching domain-rectangle pairs {r['dom']}; touching image-rectangle pairs {r['img']}; maps with all rectangles inside the open square {r['ins']}; maps with all branches orientation preserving {r['orient']}")
