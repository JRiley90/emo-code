"""EMO-S3-03b: geometric hypotheses of the connected-square extension, checked exactly for an explicit bijective generalized shift.

Generalized shift on Gamma^Z (Gamma = {0,..,b-1}) with window positions {-2,-1,0}: Phi(x) = sigma^{D(w)}(G(x)), where w = (x_{-2},x_{-1},x_0), G replaces w by pi(w), D(w) in {-1,0,+1}, (sigma^d x)_j = x_{j+d}.
Moore-type embedding: eta(x) = (u, v), u = sum_{i>=0} alpha(x_i) B^{-(i+1)}, v = sum_{i>=1} alpha(x_{-i}) B^{-i}, B = 2b+1, alpha(s) = 2s+1.

Checks (b = 2, B = 5):
 1. search for a window map (pi, D) whose 8 image cylinders are pairwise disjoint (then Phi is injective, and by counting it is bijective), using all three shift values;
 2. cylinder rectangles of depth (p,q) = (2,3): pairwise disjoint, inside the open square; their affine images: pairwise disjoint, inside the open square, positive diagonal (orientation preserving);
 3. eta(Phi(x)) = A_w(eta(x)) exactly (rational arithmetic) on random finite-support points;
 4. negative control: a non-bijective window map gives overlapping image rectangles (the reason injectivity of Phi is a hypothesis).
Python 3 standard library only.
"""
import itertools, random
from fractions import Fraction as Fr

b = 2; B = 2 * b + 1; alpha = lambda s: 2 * s + 1
WINS = list(itertools.product(range(b), repeat=3))                 # (x_-2, x_-1, x_0)

def image_spec(w, pi, D):
    """image cylinder of the window cylinder C_w: dict position -> symbol"""
    g2, g1, g0 = pi[w]; d = D[w]
    return {-2 - d: g2, -1 - d: g1, 0 - d: g0}
def disjoint(s1, s2): return any(s1[j] != s2[j] for j in s1 if j in s2)

def search(seed):
    rng = random.Random(seed); order = WINS[:]
    cands = [(p, d) for p in WINS for d in (-1, 0, 1)]
    def rec(i, chosen, specs):
        if i == len(order): return dict(chosen)
        w = order[i]; cs = cands[:]; rng.shuffle(cs)
        for (p, d) in cs:
            sp = {-2 - d: p[0], -1 - d: p[1], 0 - d: p[2]}
            if all(disjoint(sp, s) for s in specs):
                r = rec(i + 1, chosen + [(w, (p, d))], specs + [sp])
                if r: return r
        return None
    return rec(0, [], [])
sol = None
for seed in range(200):
    sol = search(seed)
    if sol and {d for (_, d) in sol.values()} == {-1, 0, 1}: break
PI = {w: sol[w][0] for w in WINS}; D = {w: sol[w][1] for w in WINS}
print("1. window map found (window -> output window, shift):")
for w in WINS: print("   ", w, "->", PI[w], " D =", D[w])
specs = [image_spec(w, PI, D) for w in WINS]
print("   pairwise disjoint image cylinders:", all(disjoint(a, c) for a, c in itertools.combinations(specs, 2)),
      "; each has measure b^-3, there are", len(WINS), "of them, total measure 1, so Phi is injective and surjective (bijective). shift values used:", sorted({D[w] for w in WINS}))

def affine(w, PI, D):
    """exact affine branch on the window cylinder rectangle: (u,v) -> (a u + c, f v' ...) returned as (a, c, f, g) with u' = a u + c, v' = f v + g"""
    x2, x1, x0 = w; g2, g1, g0 = PI[w]; d = D[w]
    cu = Fr(alpha(g0) - alpha(x0), B); cv = Fr(alpha(g1) - alpha(x1), B) + Fr(alpha(g2) - alpha(x2), B ** 2)    # u_G = u + cu, v_G = v + cv
    if d == 0:  return (Fr(1), cu, Fr(1), cv)
    if d == 1:  return (Fr(B), Fr(B) * cu - alpha(g0), Fr(1, B), (cv + alpha(g0)) / B)
    return (Fr(1, B), (cu + alpha(g1)) / B, Fr(B), Fr(B) * cv - alpha(g1))

P_, Q_ = 2, 3                                                              # depths: p digits of u (x_0..x_{p-1}), q digits of v (x_-1..x_-q)
def cyl_rect(word):                                                        # word: dict position -> symbol for positions -Q_..P_-1
    ulo = sum(Fr(alpha(word[i]), B ** (i + 1)) for i in range(P_)); vlo = sum(Fr(alpha(word[-i]), B ** i) for i in range(1, Q_ + 1))
    return (ulo, ulo + Fr(1, B ** P_)), (vlo, vlo + Fr(1, B ** Q_))
words = [dict(zip(range(-Q_, P_), t)) for t in itertools.product(range(b), repeat=P_ + Q_)]
def window(word): return (word[-2], word[-1], word[0])
dom = []; img = []; scale_ok = True
for wd in words:
    w = window(wd); a, c, f, g = affine(w, PI, D); (ul, uh), (vl, vh) = cyl_rect(wd)
    dom.append(((ul, uh), (vl, vh))); img.append(((a * ul + c, a * uh + c), (f * vl + g, f * vh + g))); scale_ok &= a > 0 and f > 0
inter = lambda p, q: max(p[0], q[0]) < min(p[1], q[1])
touch = lambda p, q: max(p[0], q[0]) <= min(p[1], q[1])
def overlaps(rs, test): return sum(1 for r1, r2 in itertools.combinations(rs, 2) if test(r1[0], r2[0]) and test(r1[1], r2[1]))
inside = lambda rs: all(0 < r[0][0] and r[0][1] < 1 and 0 < r[1][0] and r[1][1] < 1 for r in rs)
print(f"\n2. depth (p,q)=({P_},{Q_}): {len(words)} cylinder rectangles")
print("   domain rectangles: pairs that intersect (closed) =", overlaps(dom, touch), "; all inside the open square:", inside(dom))
print("   image rectangles : pairs that intersect (closed) =", overlaps(img, touch), "; all inside the open square:", inside(img))
print("   all affine branches have positive diagonal scalings (orientation preserving):", scale_ok)
print("   smallest image side length:", min(min(r[0][1] - r[0][0], r[1][1] - r[1][0]) for r in img))
# coarse depth (window only, p=1, q=2) to show why refinement is used: the d=+1 images reach the boundary of the square
def cyl_rect_pq(word, p, q):
    ulo = sum(Fr(alpha(word[i]), B ** (i + 1)) for i in range(p)); vlo = sum(Fr(alpha(word[-i]), B ** i) for i in range(1, q + 1))
    return (ulo, ulo + Fr(1, B ** p)), (vlo, vlo + Fr(1, B ** q))
coarse = []
for w in WINS:
    word = {-2: w[0], -1: w[1], 0: w[2]}; a, c, f, g = affine(w, PI, D); (ul, uh), (vl, vh) = cyl_rect_pq(word, 1, 2)
    coarse.append(((a * ul + c, a * uh + c), (f * vl + g, f * vh + g)))
print("   at the coarse depth (1,2) the images are still disjoint:", overlaps(coarse, touch) == 0, "; but some image touches the boundary of the square (u-range [0,1]):", not inside(coarse))

# 3. exact conjugacy on random finite-support points
def eta(conf, K=14):
    u = sum(Fr(alpha(conf.get(i, 0)), B ** (i + 1)) for i in range(K)) + Fr(alpha(0), B ** (K + 1)) / (1 - Fr(1, B))
    v = sum(Fr(alpha(conf.get(-i, 0)), B ** i) for i in range(1, K + 1)) + Fr(alpha(0), B ** (K + 1)) / (1 - Fr(1, B))
    return u, v
def Phi(conf):
    w = (conf.get(-2, 0), conf.get(-1, 0), conf.get(0, 0)); g = PI[w]; d = D[w]
    c = dict(conf); c[-2], c[-1], c[0] = g
    return {i - d: s for i, s in c.items()}
rng = random.Random(3); bad = 0
for _ in range(3000):
    conf = {i: rng.randrange(b) for i in range(-6, 7) if rng.random() < 0.6}
    w = (conf.get(-2, 0), conf.get(-1, 0), conf.get(0, 0)); a, c, f, g = affine(w, PI, D)
    u, v = eta(conf); u2, v2 = eta(Phi(conf))
    if (a * u + c, f * v + g) != (u2, v2): bad += 1
print(f"\n3. eta(Phi(x)) = A_w(eta(x)) exactly on 3000 random finite-support points: mismatches = {bad}")

# 4. negative control: random non-bijective window map
rng = random.Random(11)
for attempt in range(1000):
    PI2 = {w: rng.choice(WINS) for w in WINS}; D2 = {w: rng.choice((-1, 0, 1)) for w in WINS}
    sp = [image_spec(w, PI2, D2) for w in WINS]
    if not all(disjoint(a, c) for a, c in itertools.combinations(sp, 2)): break
img2 = []
for wd in words:
    w = window(wd); a, c, f, g = affine(w, PI2, D2); (ul, uh), (vl, vh) = cyl_rect(wd); img2.append(((a * ul + c, a * uh + c), (f * vl + g, f * vh + g)))
print("4. negative control (a window map that is not injective):", "image rectangles intersecting pairs =", overlaps(img2, inter), "(overlaps appear, so no homeomorphism can restrict to these affine pieces)")
