"""EMO-S3-03b: explicit piecewise-linear homeomorphism of the square with an exact certificate, for the seven (b,w) cases of emo_s303b_windows.py.
Construction: the domain region (the square minus the closed Moore rectangles R(v), depth (p,q) = (2,max(w,2))) is triangulated by the lattice grid B^p x B^q (every non-hole cell cut by one diagonal);
the vertices on the outer boundary are mapped by the identity, the four corners of each hole by the exact affine branch A_v; the remaining vertices are placed by the Tutte (barycentric) linear system and rounded to rationals with denominator 10^12.
Certificate (exact rational arithmetic): every image triangle has the same orientation as its domain triangle (positive area), and the total image area equals the area of the image region (1 minus the image hole areas).
A simplicial map that is orientation preserving on every triangle and is a homeomorphism of the boundary cycles onto the boundary cycles of the image region is a PL homeomorphism of the region onto the image region (it is a local homeomorphism and a degree-one covering).
The map on each hole is the affine branch.  Python 3, standard library + numpy + scipy."""
import itertools, random, sys
import numpy as np
from fractions import Fraction as Fr
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
def window_map(b, w):
    WINS = list(itertools.product(range(b), repeat=w)); pos = list(range(-(w - 1), 1))
    spec = lambda pw, d: {pos[i] - d: pw[i] for i in range(w)}
    disj = lambda s1, s2: any(s1[j] != s2[j] for j in s1 if j in s2)
    def search(seed, budget=200000):
        rng = random.Random(seed); cnt = [0]; cands = [(p, d) for p in WINS for d in (-1, 0, 1)]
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
    for seed in range(0, 400):
        sol = search(seed)
        if sol and {d for (_, d) in sol} == {-1, 0, 1}: break
    return WINS, pos, {w_: sol[i][0] for i, w_ in enumerate(WINS)}, {w_: sol[i][1] for i, w_ in enumerate(WINS)}
def run(b, w):
    B = 2 * b + 1; al = lambda s: 2 * s + 1; WINS, pos, PI, D = window_map(b, w); P, Q = 2, max(w, 2)
    def affine(wd, v0):
        x = dict(zip(pos, wd)); g = dict(zip(pos, PI[wd])); d = D[wd]
        cu = Fr(al(g[0]) - al(x[0]), B); cv = sum((Fr(al(g[-i]) - al(x[-i]), B ** i) for i in range(1, w)), Fr(0))
        if d == 0: return (Fr(1), cu, Fr(1), cv)
        if d == 1: return (Fr(B), Fr(B) * cu - al(g[0]), Fr(1, B), (cv + al(g[0])) / B)
        cm1 = g[-1] if w >= 2 else v0[-1]
        return (Fr(1, B), (cu + al(cm1)) / B, Fr(B), Fr(B) * cv - al(cm1))
    Nu, Nv = B ** P, B ** Q; holes = {}; img_area = Fr(0)
    for t in itertools.product(range(b), repeat=P + Q):
        v0 = dict(zip(range(-Q, P), t)); wd = tuple(v0[j] for j in pos)
        iu = sum(al(v0[i]) * B ** (P - 1 - i) for i in range(P)); jv = sum(al(v0[-i]) * B ** (Q - i) for i in range(1, Q + 1))
        holes[(iu, jv)] = affine(wd, v0)
    fixed = {}
    for i in range(Nu + 1):
        for j in range(Nv + 1):
            if i in (0, Nu) or j in (0, Nv): fixed[(i, j)] = (Fr(i, Nu), Fr(j, Nv))
    for (iu, jv), (a, c, f, g) in holes.items():
        for di in (0, 1):
            for dj in (0, 1):
                u = Fr(iu + di, Nu); v = Fr(jv + dj, Nv); fixed[(iu + di, jv + dj)] = (a * u + c, f * v + g)
        img_area += (a * Fr(1, Nu)) * (f * Fr(1, Nv))
    tris = []; nbr = {}
    for i in range(Nu):
        for j in range(Nv):
            if (i, j) in holes: continue
            a_, b_, c_, d_ = (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
            T = [(a_, b_, c_), (a_, c_, d_)] if (i + j) % 2 == 0 else [(a_, b_, d_), (b_, c_, d_)]
            tris += T
    for t in tris:
        for x, y in itertools.permutations(t, 2): nbr.setdefault(x, set()).add(y)
    free = [v for v in nbr if v not in fixed]; idx = {v: k for k, v in enumerate(free)}
    M = lil_matrix((len(free), len(free))); rx = np.zeros(len(free)); ry = np.zeros(len(free))
    for v in free:
        k = idx[v]; ns = list(nbr[v]); M[k, k] = len(ns)
        for n in ns:
            if n in idx: M[k, idx[n]] -= 1
            else: rx[k] += float(fixed[n][0]); ry[k] += float(fixed[n][1])
    M = M.tocsr(); X = spsolve(M, rx); Y = spsolve(M, ry); S = 10 ** 12
    pos_img = dict(fixed)
    for v in free: pos_img[v] = (Fr(round(X[idx[v]] * S), S), Fr(round(Y[idx[v]] * S), S))
    bad = 0; area = Fr(0)
    for (p1, p2, p3) in tris:
        (x1, y1), (x2, y2), (x3, y3) = pos_img[p1], pos_img[p2], pos_img[p3]
        ar = ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)) / 2
        if ar <= 0: bad += 1
        area += ar
    target = 1 - img_area
    return (f"b={b}, w={w}: grid {Nu}x{Nv}, holes {len(holes)}, triangles {len(tris)}, free vertices {len(free)}; image triangles with non-positive area: {bad}; "
            f"total image area == area of the image region: {area == target}")
for b, w in ((2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)): print(run(b, w), flush=True)
