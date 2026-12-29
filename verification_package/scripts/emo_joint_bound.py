"""S8-01 corrected: exact-rational check of the three-layer risk bound on joint (state, memory) laws.
 Q = reference model law of (omega, history H); memory M = g(H).  P = ideal physical joint law of (omega, M).
 P_hw = hardware law.  d_Z((w,m),(w',m')) = |w-w'| + 1[m != m'].   Loss l(w,d) = min(|w-d|, 2) in [0,2], 1-Lipschitz in w.
 Claim: R_hw(beta) <= U_Q^R + Lstar*eps_model + L*eps_hw, with eps_model >= W1(P,Q) on (omega,M), eps_hw >= TV(P,P_hw)."""
from fractions import Fraction as Fr
import random, itertools

rng = random.Random(77)
def rand_law(keys, rng, zero_prob=0.3):
    w = {k: (0 if rng.random() < zero_prob else rng.randint(1, 9)) for k in keys}
    if sum(w.values()) == 0: w[keys[0]] = 1
    s = sum(w.values()); return {k: Fr(v, s) for k, v in w.items()}

W, H, M, D = range(4), range(6), range(3), range(4)
LMAX = 2; LOM = 1; LSTAR = max(LOM, LMAX)
loss = lambda w, d: min(abs(w - d), LMAX)

def nw_coupling_cost(P, Q, order_seed):
    """Exact coupling by north-west-corner rule on randomly ordered supports; returns cost under d_Z (an upper bound on W1)."""
    r = random.Random(order_seed)
    sp = [k for k in P if P[k] > 0]; sq = [k for k in Q if Q[k] > 0]
    r.shuffle(sp); r.shuffle(sq)
    a = {k: P[k] for k in sp}; b = {k: Q[k] for k in sq}; i = j = 0; cost = Fr(0)
    while i < len(sp) and j < len(sq):
        m = min(a[sp[i]], b[sq[j]]); (w1, m1), (w2, m2) = sp[i], sq[j]
        cost += m * (abs(w1 - w2) + (1 if m1 != m2 else 0))
        a[sp[i]] -= m; b[sq[j]] -= m
        if a[sp[i]] == 0: i += 1
        if j < len(sq) and b[sq[j]] == 0: j += 1
    return cost

viol = 0; n_trials = 1500; worst_slack = None; strict_gap = 0
for trial in range(n_trials):
    QH = rand_law([(w, h) for w in W for h in H], rng)
    g = {h: rng.choice(list(M)) for h in H}
    # reference risks
    def best(groups):  # groups: key -> {w: prob}; returns sum of min_d expected loss mass
        tot = Fr(0)
        for key, dist in groups.items():
            tot += min(sum(p * loss(w, d) for w, p in dist.items()) for d in D)
        return tot
    byH = {}; byM = {}
    for (w, h), p in QH.items():
        byH.setdefault(h, {}); byH[h][w] = byH[h].get(w, 0) + p
        byM.setdefault(g[h], {}); byM[g[h]][w] = byM[g[h]].get(w, 0) + p
    RH, RM = best(byH), best(byM)
    QM = {}
    for (w, h), p in QH.items(): QM[(w, g[h])] = QM.get((w, g[h]), 0) + p
    # resource-bounded class: decoders with at most k=2 distinct outputs
    k = 2; bestU = None; beta_star = None
    for beta in itertools.product(D, repeat=len(M)):
        if len(set(beta)) > k: continue
        r = sum(p * loss(w, beta[m]) for (w, m), p in QM.items())
        if bestU is None or r < bestU: bestU, beta_star = r, beta
    assert RH <= RM <= bestU
    # physical ideal law P on (omega, M): random perturbation (mixture) of QM
    theta = Fr(rng.randint(0, 6), 10)
    P0 = rand_law([(w, m) for w in W for m in M], rng)
    P = {key: (1 - theta) * QM.get(key, 0) + theta * P0[key] for key in P0}
    eps_model = min(nw_coupling_cost(P, QM, s) for s in range(40))
    # hardware law and TV
    th2 = Fr(rng.randint(0, 5), 20); P1 = rand_law(list(P), rng)
    Phw = {key: (1 - th2) * P[key] + th2 * P1[key] for key in P}
    eps_hw = sum(abs(P[key] - Phw[key]) for key in P) / 2
    f = lambda w, m: loss(w, beta_star[m])
    EP = sum(p * f(*key) for key, p in P.items()); EQ = bestU; EH = sum(p * f(*key) for key, p in Phw.items())
    bound1 = LSTAR * eps_model; bound2 = LMAX * eps_hw
    ok = abs(EP - EQ) <= bound1 and abs(EH - EP) <= bound2 and EH <= bestU + bound1 + bound2 and EH <= RH + (RM - RH) + (bestU - RM) + bound1 + bound2
    if not ok: viol += 1
    slack = bestU + bound1 + bound2 - EH
    worst_slack = slack if worst_slack is None or slack < worst_slack else worst_slack
print(f"three-layer bound: {n_trials} random exact-rational instances; violations = {viol}; smallest slack = {worst_slack}")

# Why the state-marginal bound is insufficient after conditioning on memory (exact)
Qj = {(0, 0): Fr(1, 2), (1, 1): Fr(1, 2)}      # memory equals the state
Pj = {(0, 1): Fr(1, 2), (1, 0): Fr(1, 2)}      # memory is the complement of the state
marg = lambda J: {w: sum(p for (x, m), p in J.items() if x == w) for w in (0, 1)}
print("state marginals equal:", marg(Qj) == marg(Pj), "-> W1 between state marginals = 0")
l01 = lambda w, d: 0 if w == d else 1
risk = lambda J: sum(p * l01(w, m) for (w, m), p in J.items())   # decoder beta(m) = m
print("risk of beta(m)=m: under Q =", risk(Qj), " under P =", risk(Pj), " gap =", abs(risk(Qj) - risk(Pj)))
print("joint W1 (d_Z with discrete memory metric) via coupling (0,0)<->(0,1),(1,1)<->(1,0): cost =", nw_coupling_cost(Pj, Qj, 0),
      " so L*=max(1,1)=1 and gap <= L* W1 holds with equality")
