"""Additions: (L2c) CTMC generator intertwining, (L3c) set-valued compatibility, (002a) regime E/S, (S7-03) barrier scaling."""
import itertools, random, math
from fractions import Fraction as Fr
import numpy as np
from scipy.linalg import expm

rng = random.Random(42)

# ---------- L2c: finite-state continuous time; Q_X J = J Q_Omega  <=>  exp(t Q_X) J = J exp(t Q_Omega) ----------
def lumpable_generator(blocks, rng):
    """Build Q_X on sum(blocks) states lumpable onto len(blocks) classes, and the lumped Q_Omega."""
    k = len(blocks); n = sum(blocks); cls = [i for i, b in enumerate(blocks) for _ in range(b)]
    QO = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            if i != j: QO[i, j] = rng.random() * 2
        QO[i, i] = -QO[i].sum()
    QX = np.zeros((n, n))
    for x in range(n):
        for j in range(k):
            if j == cls[x]: continue
            # distribute the total rate QO[cls[x], j] among states of class j randomly (rates sum to the lumped rate)
            members = [y for y in range(n) if cls[y] == j]; w = np.array([rng.random() + 0.1 for _ in members]); w /= w.sum()
            for y, wy in zip(members, w): QX[x, y] = QO[cls[x], j] * wy
        # intra-class motion (does not affect the lumped chain)
        for y in range(n):
            if cls[y] == cls[x] and y != x: QX[x, y] = rng.random()
        QX[x, x] = -QX[x].sum() + QX[x, x]
    return QX, QO, cls
worst_gen = worst_semi = 0.0
for trial in range(200):
    blocks = [rng.randint(1, 3) for _ in range(rng.randint(2, 4))]
    QX, QO, cls = lumpable_generator(blocks, rng)
    J = np.zeros((len(cls), len(blocks)))
    for x, c in enumerate(cls): J[x, c] = 1
    worst_gen = max(worst_gen, np.abs(QX @ J - J @ QO).max())
    for t in (0.1, 0.7, 2.0):
        worst_semi = max(worst_semi, np.abs(expm(t * QX) @ J - J @ expm(t * QO)).max())
print(f"L2c finite-state check (200 lumpable generators): max |Q_X J - J Q_Om| = {worst_gen:.2e}; max |exp(tQ_X) J - J exp(tQ_Om)| over t in {{0.1,0.7,2}} = {worst_semi:.2e}  (REPORTED, floating point)")
# a non-lumpable generator must break both identities together
QX, QO, cls = lumpable_generator([2, 2], rng); QX[0, 2] += 0.5; QX[0, 0] -= 0.5
J = np.zeros((4, 2)); [J.__setitem__((x, c), 1) for x, c in enumerate(cls)]
print("   perturbed (non-lumpable) generator: generator defect =", round(float(np.abs(QX @ J - J @ QO).max()), 4), "; semigroup defect at t=0.7 =", round(float(np.abs(expm(0.7 * QX) @ J - J @ expm(0.7 * QO)).max()), 4))

# ---------- L3c: set-valued compatibility (exact, finite sets) ----------
def image(rel, A): return frozenset(y for x in A for y in rel[x])
def iterate(rel, A, n):
    for _ in range(n): A = image(rel, A)
    return A
nX, nO = 6, 3
bad_sound = bad_exact = bad_min = tested = fibre_ok = 0
for trial in range(4000):
    rho = [rng.randrange(nO) for _ in range(nX)]
    R = {x: frozenset(rng.sample(range(nX), rng.randint(0, 3))) for x in range(nX)}
    fib = {w: [x for x in range(nX) if rho[x] == w] for w in range(nO)}
    # minimal sound abstraction S_min(w) = union of rho(R(x)) over the fibre of w
    Smin = {w: frozenset(rho[y] for x in fib[w] for y in R[x]) for w in range(nO)}
    tested += 1
    for x in range(nX):
        for n in range(1, 5):
            if frozenset(rho[y] for y in iterate(R, frozenset([x]), n)) > iterate(Smin, frozenset([rho[x]]), n): bad_min += 1   # soundness composes
    # random sound over-approximation S >= S_min
    S = {w: Smin[w] | frozenset(rng.sample(range(nO), rng.randint(0, 1))) for w in range(nO)}
    for x in range(nX):
        for n in range(1, 5):
            if not frozenset(rho[y] for y in iterate(R, frozenset([x]), n)) <= iterate(S, frozenset([rho[x]]), n): bad_sound += 1
    # exactness: holds iff fibre-consistent; then equality at every n
    consistent = all(len({frozenset(rho[y] for y in R[x]) for x in fib[w]}) <= 1 for w in range(nO))
    if consistent:
        fibre_ok += 1
        for x in range(nX):
            for n in range(1, 5):
                if frozenset(rho[y] for y in iterate(R, frozenset([x]), n)) != iterate(Smin, frozenset([rho[x]]), n): bad_exact += 1
    else:
        # exactness must fail for one-step equality at some x
        if all(frozenset(rho[y] for y in R[x]) == Smin[rho[x]] for x in range(nX)): bad_exact += 1
print(f"L3c set-valued: {tested} random (rho, R); soundness composes (S_min): violations {bad_min}; any larger S: violations {bad_sound}; "
      f"fibre-consistent cases {fibre_ok}: n-step equality violations {bad_exact}  (EXACTLY VERIFIED, exhaustive over x and n<=4)")

# ---------- 002a: regime E/S equivalence on a finite example (exact) ----------
def build(sigma_dependent_only):
    XA = range(4); XE = range(2); sigma = lambda a: a % 2
    def Pi(e, a):   # embedded kernel on (e', a')
        d = {}
        for e2 in XE:
            for a2 in XA:
                if sigma_dependent_only: w = Fr(1 + (e + sigma(a) + e2 + sigma(a2)) % 3, 1)        # depends on a only via sigma(a)
                else: w = Fr(1 + (e + a + e2 + a2) % 3, 1)                                      # depends on a itself
                d[(e2, a2)] = w
        s = sum(d.values()); return {k: v / s for k, v in d.items()}
    ok = True; ref = {}
    for e in XE:
        for a in XA:
            pushed = {}
            for (e2, a2), p in Pi(e, a).items(): pushed[(e2, sigma(a2))] = pushed.get((e2, sigma(a2)), 0) + p
            key = (e, sigma(a))
            if key in ref and ref[key] != pushed: ok = False
            ref.setdefault(key, pushed)
    return ok
print("002a finite example, dynamics depend on x_A only through sigma_A(x_A): Psi fibre-consistent (S represents E):", build(True))
print("002a finite example, dynamics depend on x_A itself:                    Psi fibre-consistent (S represents E):", build(False))

# ---------- S7-03: barrier-to-noise scaling under an Eyring-Kramers rate law (formula, exact logs) ----------
print("S7-03 required barrier/noise ratio  dV/D >= ln(A*N*T/eta)  with T = N|Q||Gamma|^N + N  (A=1, eta=1/4, |Q|=10, |Gamma|=5):")
for N in (10, 50, 100, 200, 500):
    T = N * 10 * 5 ** N + N
    print(f"   N={N:4d}: T ~ 10^{math.log10(T):7.1f};  dV/D >= {math.log(N * T) + math.log(4):9.1f}   (grows linearly in N: slope ln|Gamma| = {math.log(5):.3f})")
