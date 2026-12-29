"""Review checks for the Master Directive items:
 A. the Stage 8 finite witness (W1 = 7/10) reproduced exactly from the data printed in the audit, with a Kantorovich dual certificate
 B. directed neighbourhoods: Delta_in versus maximum neighbourhood size (exact)
 C. bilinear interpolation cross term versus affine interpolation (exact)
 D. radius-1 validity detects only nearby multiple heads (exhaustive over ring distances)
Python 3, standard library + numpy + scipy (scipy only for an independent float LP in A).
"""
from fractions import Fraction as Fr
import itertools, os, sys

# ---------------------------------------------------------------- A. Stage 8 witness
print("== A. Stage 8 finite witness ==")
Mspace = [(0, 0), (1, 0), (0, 1), (1, 1)]
pQ1 = {(0, 0): Fr(1, 10), (1, 0): Fr(1, 5), (0, 1): Fr(4, 5), (1, 1): Fr(9, 10)}   # Q(omega=1 | M=m)
pP1 = {m: 1 - pQ1[m] for m in Mspace}                                              # P(omega=1 | M=m) swapped
pM = Fr(1, 4)
def law(p1):
    return {(w, m): pM * (p1[m] if w == 1 else 1 - p1[m]) for m in Mspace for w in (0, 1)}
Q, P = law(pQ1), law(pP1)
margQ = sum(v for (w, m), v in Q.items() if w == 1); margP = sum(v for (w, m), v in P.items() if w == 1)
print("marginal Pr(omega=1): Q =", margQ, " P =", margP, "; marginal of M uniform for both:", all(sum(Q[(w, m)] for w in (0, 1)) == pM == sum(P[(w, m)] for w in (0, 1)) for m in Mspace))
def risk(law_, dec):                       # loss |omega - d|
    return sum(v * abs(w - dec(m)) for (w, m), v in law_.items())
bayes = lambda m: 1 if pQ1[m] > Fr(1, 2) else 0
beta_star = lambda m: m[1]
beta_1 = lambda m: m[0]
RQM = risk(Q, bayes)
print("Bayes decoder equals beta*(m)=m2:", all(bayes(m) == beta_star(m) for m in Mspace), "; R_Q^M =", RQM, "; R_Q^H = 0 (history contains omega) so Delta_mem =", RQM)
print("U_Q^R with decoder m1 =", risk(Q, beta_1), "; Delta_comp =", risk(Q, beta_1) - RQM, "; decomposition 0 + Delta_mem + Delta_comp =", RQM + risk(Q, beta_1) - RQM)
RQ, RP = risk(Q, beta_star), risk(P, beta_star)
print("R_Q(beta*) =", RQ, " R_P(beta*) =", RP, " |R_P - R_Q| =", abs(RP - RQ), " state-marginal W1 (d_omega) =", abs(margP - margQ))
# joint metric d_Z = |w-w'| + 1[m != m'].
pts = list(Q.keys())
dZ = lambda a, b: abs(a[0] - b[0]) + (a[1] != b[1])
# upper bound: coupling that keeps m fixed and uses the maximal coupling inside each fibre (|w-w'| = 1 when they differ)
cost = Fr(0)
for m in Mspace:
    q0, q1, p0, p1 = Q[(0, m)], Q[(1, m)], P[(0, m)], P[(1, m)]
    cost += abs(q1 - p1)                   # mass that has to move across omega in this fibre, each unit costs 1
print("coupling cost (m preserved) =", cost)
# lower bound: f(w, m) = |w - m2| is 1-Lipschitz for d_Z (checked below) and E_P f - E_Q f = 7/10
f = lambda pt: abs(pt[0] - pt[1][1])
lip = max((abs(f(a) - f(b)) / dZ(a, b) for a in pts for b in pts if a != b))
dual = sum(P[p] * f(p) for p in pts) - sum(Q[p] * f(p) for p in pts)
print("Lipschitz constant of f wrt d_Z (must be <= 1) =", lip, "; dual value E_P f - E_Q f =", dual)
print("=> W1_dZ(P,Q) = ", cost, "exactly" if cost == dual else "(upper and lower bounds differ)")
# independent float LP check
try:
    import numpy as np
    from scipy.optimize import linprog
    n = len(pts); C = np.array([[dZ(a, b) for b in pts] for a in pts], float)
    Aeq = []; beq = []
    for i in range(n):
        r = np.zeros((n, n)); r[i, :] = 1; Aeq.append(r.ravel()); beq.append(float(Q[pts[i]]))
    for j in range(n):
        c = np.zeros((n, n)); c[:, j] = 1; Aeq.append(c.ravel()); beq.append(float(P[pts[j]]))
    res = linprog(C.ravel(), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0, None), method="highs")
    print("independent float LP optimum =", round(res.fun, 10))
except Exception as e:
    print("LP skipped:", e)
eps_model = cost; eps_hw = Fr(2, 100)
print("hardware: R <= R_Q^M-type term", RQ, "+ L*eps_model", eps_model, "+ eps_hw", eps_hw, "=", RQ + eps_model + eps_hw, "(87/100 =", Fr(87, 100), ")")

# ---------------------------------------------------------------- B. Delta_in vs neighbourhood size
print("\n== B. directed neighbourhoods: hub example ==")
N = 5; eps = Fr(2, 5)
nbhd = {0: (0,)} | {i: (0, i) for i in range(1, N)}
size = max(len(v) for v in nbhd.values()); delta_in = max(sum(1 for i in nbhd if j in nbhd[i]) for j in range(N))
print("max neighbourhood size =", size, "; Delta_in =", delta_in)
upd = lambda x: tuple((x[0] if i == 0 else x[0] ^ x[i]) for i in range(N))
x = (0, 0, 0, 0, 0); y = (1, 0, 0, 0, 0)       # differ at the hub only: d_H = 1
ux, uy = upd(x), upd(y)
print("outputs differ in", sum(a != b for a, b in zip(ux, uy)), "coordinates")
def pbit(u): return {1: eps if u == 0 else 1 - eps, 0: 1 - eps if u == 0 else eps}   # law of u xor noise
# per-coordinate TV and linear test function s_i = +1 if u_i(y) = 1 else -1  (1-Lipschitz for Hamming)
tv_sum = sum(abs(pbit(a)[1] - pbit(b)[1]) for a, b in zip(ux, uy))
s = [1 if b == 1 else -1 for b in uy]
Ey = sum(s[i] * pbit(uy[i])[1] for i in range(N)); Ex = sum(s[i] * pbit(ux[i])[1] for i in range(N))
print("W1_Hamming <= sum of coordinate TVs =", tv_sum, "; dual lower bound E_y f - E_x f =", Ey - Ex, " => W1_Hamming(K(x), K(y)) =", tv_sum if tv_sum == Ey - Ex else "bounds differ", " with d_H(x,y) = 1")
print("bound with Delta_in*(1-2 eps) =", delta_in * (1 - 2 * eps), "  bound with maximum neighbourhood size*(1-2 eps) =", size * (1 - 2 * eps))
print("maximum-neighbourhood-size version violated:", tv_sum > size * (1 - 2 * eps), "; Delta_in version tight:", tv_sum == delta_in * (1 - 2 * eps))
print("contraction (gamma < 1) needs eps > (1 - 1/Delta_in)/2 =", (1 - Fr(1, delta_in)) / 2, "; at eps = 2/5 gamma =", delta_in * (1 - 2 * eps), "(no strict contraction)")

# ---------------------------------------------------------------- C. bilinear versus affine interpolation
print("\n== C. bilinear interpolation on a rectangle [0,1]^2 with corner values (a,b,c,d) at (0,0),(1,0),(0,1),(1,1) ==")
cases = [(Fr(0), Fr(1), Fr(2), Fr(3)), (Fr(0), Fr(1), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(0), Fr(1)), (Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(5, 6))]
for a, b, c, d in cases:
    cross = a - b - c + d                      # coefficient of u v in  a + (b-a)u + (c-a)v + (a-b-c+d) u v
    # test affinity: bilinear is affine iff the second difference along the diagonal vanishes: g(1/2,1/2) = mean of the four corners? use exact midpoint test
    g = lambda u, v: a + (b - a) * u + (c - a) * v + cross * u * v
    affine_through_3 = lambda u, v: a + (b - a) * u + (c - a) * v          # the affine map fixed by (0,0),(1,0),(0,1)
    print(f"corners {a},{b},{c},{d}: cross coefficient = {cross}; bilinear equals the affine map through three corners at (1,1): {g(1,1) == affine_through_3(1,1)}; at (1/2,1/2): bilinear {g(Fr(1,2),Fr(1,2))} vs affine {affine_through_3(Fr(1,2),Fr(1,2))}")
# triangulated interpolation: split along diagonal (0,1)-(1,0) or (0,0)-(1,1); both agree with the bilinear on the four edges
def tri(u, v):                                  # diagonal from (0,0) to (1,1); lower triangle u>=v
    if u >= v: return a + (b - a) * u + (d - b) * v
    return a + (c - a) * v + (d - c) * u
a, b, c, d = cases[0]
edge_ok = all(tri(Fr(t, 4), 0) == a + (b - a) * Fr(t, 4) and tri(Fr(t, 4), 1) == c + (d - c) * Fr(t, 4) and tri(0, Fr(t, 4)) == a + (c - a) * Fr(t, 4) and tri(1, Fr(t, 4)) == b + (d - b) * Fr(t, 4) for t in range(5))
def branch1(u, v): return a + (b - a) * u + (d - b) * v
def branch2(u, v): return a + (c - a) * v + (d - c) * u
diag_ok = all(branch1(Fr(t, 4), Fr(t, 4)) == branch2(Fr(t, 4), Fr(t, 4)) for t in range(5))
print("triangulated interpolation reproduces the four edge interpolations exactly:", edge_ok, "; the two affine branches agree on the diagonal (continuity):", diag_ok)

# ---------------------------------------------------------------- D. distant multiple heads
print("\n== D. radius-1 validity and multiple heads (ring N=12, interior positions) ==")
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "emo_ca_full.py")).read().split("rng = random.Random(1101)")[0]
ns = {}; exec(src, ns)
make_rule, init_cfg, step_ring = ns["make_rule"], ns["init_cfg"], ns["step_ring"]
import random
rng = random.Random(77); Qn, Sn = 4, 2; Nn = 12
trials = 0; res = {}
for dist in range(1, 7):
    detected = 0; total = 0
    for _ in range(200):
        delta = ns["rand_delta"](rng, Qn, Sn)
        # keep both heads away from boundary markers so only multiple-head detection is tested
        p1 = rng.randrange(2, 5); p2 = p1 + dist
        if p2 > Nn - 3: continue
        tape = [rng.randrange(Sn) for _ in range(Nn)]
        cfg = init_cfg(tape, p1); cfg[p2] = (cfg[p2][0], 0, 'OK', cfg[p2][3])   # second head, state 0
        rule = make_rule(delta, Qn); nxt = step_ring(rule, cfg)
        total += 1; detected += any(c[2] == 'ERR' for c in nxt)
    res[dist] = (detected, total)
    print(f"two heads at distance {dist}: ERR raised after one step in {detected} of {total} random instances")
print("distances <= 2 always detected, distances >= 3 never detected in one step:", all(res[d][0] == res[d][1] for d in (1, 2)) and all(res[d][0] == 0 for d in (3, 4, 5, 6) if res[d][1]))
# so global malformed-input detection by a radius-1 validity rule is not established; the PSPACE theorem is stated on the single-head class WF_N.
