from fractions import Fraction as Fr
from itertools import product
from collections import defaultdict

Pi = {0: {0: Fr(9,10), 1: Fr(1,10)}, 1: {0: Fr(1,10), 1: Fr(9,10)}}
Lam = {0: {0: Fr(4,5), 1: Fr(1,5)}, 1: {0: Fr(1,5), 1: Fr(4,5)}}
prior = {0: Fr(1,2), 1: Fr(1,2)}

# independent brute-force posterior P(x4=1 | y1..y4) by full joint enumeration
joint = defaultdict(Fr)
for xs in product((0, 1), repeat=5):
    px = prior[xs[0]]
    for i in range(4):
        px *= Pi[xs[i]][xs[i + 1]]
    for ys in product((0, 1), repeat=4):
        py = Fr(1)
        for i in range(4):
            py *= Lam[xs[i + 1]][ys[i]]
        joint[(xs[4], ys)] += px * py
brute = {}
for ys in product((0, 1), repeat=4):
    tot = joint[(0, ys)] + joint[(1, ys)]
    brute[ys] = (tot, joint[(1, ys)] / tot)

# recursive filter, as in emo_ct.py
rec = {}
for ys in product((0, 1), repeat=4):
    a = dict(prior)
    for y in ys:
        a = {x2: sum(a[x] * Pi[x][x2] for x in (0, 1)) * Lam[x2][y] for x2 in (0, 1)}
    Py = a[0] + a[1]
    rec[ys] = (Py, a[1] / Py)
print("filter == brute-force joint, all 16 histories:", rec == brute)
print("sum of P(y) =", sum(v[0] for v in brute.values()))
print("distinct belief values over 16 histories:", len({v[1] for v in brute.values()}))

def stats(f):
    num = defaultdict(Fr); den = defaultdict(Fr)
    for ys, (Py, b) in brute.items():
        num[f(ys)] += Py * b; den[f(ys)] += Py
    beta = {m: num[m] / den[m] for m in den}
    l2 = sum(Py * (b - beta[f(ys)]) ** 2 for ys, (Py, b) in brute.items())
    dg = sum(Py for ys, (Py, b) in brute.items() if (b > Fr(1, 2)) != (beta[f(ys)] > Fr(1, 2)))
    return l2, dg
for name, f in (("window1", lambda ys: ys[-1:]), ("window2", lambda ys: ys[-2:]), ("window3", lambda ys: ys[-3:])):
    l2, dg = stats(f)
    print(f"{name}: L2={l2} (~{float(l2):.6f}); MAP disagreement={dg} (~{float(dg):.6f})")
