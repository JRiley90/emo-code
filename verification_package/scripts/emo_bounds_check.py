from fractions import Fraction as Fr
from itertools import product
from functools import lru_cache

# Exact check: best accuracy of ANY adaptive decision tree of depth d over n uniform bits, target = parity.
def best_adaptive_accuracy(n, d):
    @lru_cache(maxsize=None)
    def acc(partial, depth):
        # partial: tuple with None for unqueried; returns max expected accuracy mass (as Fraction of full space)
        free = [i for i, v in enumerate(partial) if v is None]
        mass = Fr(1, 2 ** len([v for v in partial if v is not None]))
        # parity of the remaining free bits is uniform if any free bit exists -> a leaf is correct w.p. 1/2
        leaf = mass * (Fr(1, 2) if free else Fr(1))
        if depth == 0 or not free:
            return leaf
        best = leaf
        for i in free:
            p0 = partial[:i] + (0,) + partial[i+1:]
            p1 = partial[:i] + (1,) + partial[i+1:]
            best = max(best, (acc(p0, depth - 1) + acc(p1, depth - 1)) / 1)
        return best
    # mass convention: acc returns correct mass within the sub-cube weighted by its probability
    return acc(tuple([None] * n), d)

# brute-force independent check for n=4: enumerate all deterministic non-adaptive and adaptive trees by recursion on the data itself
def brute(n, d):
    H = list(product((0, 1), repeat=n))
    def rec(sub, depth, queried):
        par = lambda h: sum(h) % 2
        base = max(sum(1 for h in sub if par(h) == c) for c in (0, 1))
        if depth == 0 or len(queried) == n or not sub: return base
        best = base
        for i in range(n):
            if i in queried: continue
            s0 = [h for h in sub if h[i] == 0]; s1 = [h for h in sub if h[i] == 1]
            best = max(best, rec(s0, depth - 1, queried | {i}) + rec(s1, depth - 1, queried | {i}))
        return best
    return Fr(rec(H, d, frozenset()), len(H))

for n in (3, 4, 5):
    print(f"n={n} parity: best accuracy with depth d =", {d: str(brute(n, d)) for d in range(0, n + 1)},
          "| recursion agrees:", all(best_adaptive_accuracy(n, d) == brute(n, d) for d in range(0, n + 1)))

# Self-model: finite embedded observer. X_A uniform on {0..3}; memory = sigma(x_A). Best decoder risk (0-1) of recovering x_A from memory.
def self_risk(sigma, nA):
    g = {}
    for x in range(nA): g.setdefault(sigma(x), []).append(x)
    return Fr(nA - len(g), nA)  # each block: best guess correct for one of its members
print("self-model 0-1 risk, sigma injective on 4 states:", self_risk(lambda x: x, 4))
print("self-model 0-1 risk, sigma = x mod 2 (|M|=2 < 4):", self_risk(lambda x: x % 2, 4))
print("self-model 0-1 risk, sigma = x // 2 (|M|=2 < 4):", self_risk(lambda x: x // 2, 4))
