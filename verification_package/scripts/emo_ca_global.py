"""EMO-S3-04g: head-count soundness by signal waves, and the covering obstruction.

Extension of the rule of emo_ca_full.py by two signal bits per cell: cell = (a, h, c, b, wr, wl).
  wr (right-moving signal), wl (left-moving signal).  Every head cell emits wr into its right neighbour and wl into its left
  neighbour at each step; signals move one cell per step; wr is never written into a cell with marker 'L' and wl never into a cell
  with marker 'R' (blocks are isolated).  New validity conditions: ERR if a cell carries both wr and wl, or carries wr while its
  right neighbour (inside the same block) carries wl.  All other parts of the rule (tape, head, ACC, ERR, marker checks) are as in emo_ca_full.py.
Tests (Python 3, standard library only):
 A. single-head well-formed rings: tape/head track the machine, ACC arrives at t_acc+1+min(p,N-p), no ERR, ERR on boundary exit;
 B. two or more heads in one block: first ERR no later than 1 (consecutive distance <= 2) or ceil((d-1)/2)+1 (distance d >= 3);
 C. the same bound exhaustively for all 2-head configurations of one small ring (several random machines);
 D. covering: a ring made of two copies of a block behaves exactly as two copies of the single-block run (no rule can see the difference).
"""
import random, itertools, math

ALLOWED_B = {('R','L','I'), ('L','I','I'), ('I','I','I'), ('I','I','R'), ('I','R','L'), ('L','I','R')}

def rand_delta(rng, Q, S):
    d = {}
    for q in range(Q):
        for a in range(S):
            d[(q, a)] = (q, a, 0) if q >= Q - 2 else (rng.randrange(Q), rng.randrange(S), rng.choice((-1, 0, 1)))
    return d

def make_rule(delta, Q):
    qacc = Q - 2
    def crosses(cell):
        a, h = cell[0], cell[1]
        return None if h is None else delta[(h, a)][2]
    def valid(l, c, r):
        if 'ERR' in (l[2], c[2], r[2]): return False
        if sum(x[1] is not None for x in (l, c, r)) > 1: return False
        if (l[3], c[3], r[3]) not in ALLOWED_B: return False
        for cell in (l, c, r):
            d = crosses(cell)
            if d == -1 and cell[3] == 'L': return False
            if d == 1 and cell[3] == 'R': return False
        if c[4] and c[5]: return False                  # both signals in one cell
        if c[4] and r[5] and c[3] != 'R': return False   # wr at i, wl at i+1 (not across a block boundary)
        return True
    def rule(l, c, r):
        a, h, ctrl, b, wr, wl = c
        if not valid(l, c, r): return (a, None, 'ERR', b, False, False)
        ctrl2 = 'ACC' if (l[2] == 'ACC' or c[2] == 'ACC' or r[2] == 'ACC' or h == qacc) else 'OK'
        wr2 = b != 'L' and (l[4] or l[1] is not None)
        wl2 = b != 'R' and (r[5] or r[1] is not None)
        if h is not None:
            q2, w, d = delta[(h, a)]
            return (w, q2 if d == 0 else None, ctrl2, b, wr2, wl2)
        if l[1] is not None:
            q2, w, d = delta[(l[1], l[0])]
            if d == 1: return (a, q2, ctrl2, b, wr2, wl2)
        if r[1] is not None:
            q2, w, d = delta[(r[1], r[0])]
            if d == -1: return (a, q2, ctrl2, b, wr2, wl2)
        return (a, None, ctrl2, b, wr2, wl2)
    return rule

def step_ring(rule, cfg):
    n = len(cfg); return [rule(cfg[i - 1], cfg[i], cfg[(i + 1) % n]) for i in range(n)]

def init_cfg(tape, heads):                                   # heads: dict position -> state
    N = len(tape)
    return [(tape[i], heads.get(i), 'OK', 'L' if i == 0 else ('R' if i == N - 1 else 'I'), False, False) for i in range(N)]

def tm_traj(delta, Q, tape, pos, T):
    tape = list(tape); N = len(tape); q = 0; traj = [(tuple(tape), pos, q)]; fault = None
    for t in range(T):
        q2, w, d = delta[(q, tape[pos])]; npos = pos + d
        if not (0 <= npos < N) and d != 0: fault = t; break
        tape[pos] = w; pos = npos; q = q2; traj.append((tuple(tape), pos, q))
    return traj, fault

def proj(cfg):
    return tuple(c[0] for c in cfg), [(i, c[1]) for i, c in enumerate(cfg) if c[1] is not None]

def first_err(rule, cfg, horizon):
    for t in range(horizon + 1):
        if any(c[2] == 'ERR' for c in cfg): return t
        cfg = step_ring(rule, cfg)
    return None

rng = random.Random(2026)
# ---------------- A
st = dict(machines=0, steps=0, accepted=0, faulted=0, bad=0, spurious_err=0)
for _ in range(4000):
    Q = rng.randint(3, 6); S = rng.randint(2, 3); N = rng.randint(3, 9)
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    tape = [rng.randrange(S) for _ in range(N)]; pos = rng.choice((0, 0, rng.randrange(N)))
    traj, fault = tm_traj(delta, Q, tape, pos, 60)
    cfg = init_cfg(tape, {pos: 0}); tacc = None; first_acc0 = None
    for t, (tp, p, q) in enumerate(traj):
        if t > 0: cfg = step_ring(rule, cfg)
        pt, hs = proj(cfg)
        if not (pt == tp and hs == [(p, q)] and all(c[2] in ('OK', 'ACC') for c in cfg)): st['bad'] += 1; break
        if tacc is None and q == Q - 2: tacc, pacc = t, p
        if first_acc0 is None and cfg[0][2] == 'ACC': first_acc0 = t
        st['steps'] += 1
    for t in range(len(traj), len(traj) + 2 * N + 3):
        cfg = step_ring(rule, cfg)
        if fault is None and any(c[2] == 'ERR' for c in cfg): st['spurious_err'] += 1; break
        if first_acc0 is None and cfg[0][2] == 'ACC' and fault is None: first_acc0 = t
    st['machines'] += 1
    if fault is not None:
        st['faulted'] += 1
        if not any(c[2] == 'ERR' for c in cfg): st['bad'] += 1
    elif tacc is not None:
        st['accepted'] += 1
        if first_acc0 != tacc + 1 + min(pacc, N - pacc): st['bad'] += 1
    elif first_acc0 is not None: st['bad'] += 1
print("A. single-head runs with the signal layer:", st)

# ---------------- B
def bound(heads_pos):
    hp = sorted(heads_pos); best = None
    for x, y in zip(hp, hp[1:]):
        d = y - x; b = 1 if d <= 2 else math.ceil((d - 1) / 2) + 1
        best = b if best is None else min(best, b)
    return best
viol = 0; trials = 0; slack = {}; nodetect = 0
for _ in range(20000):
    Q = rng.randint(3, 6); S = rng.randint(2, 3); N = rng.randint(4, 14)
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    k = rng.choice((2, 2, 3)); k = min(k, N); pos = rng.sample(range(N), k)
    heads = {p: rng.randrange(Q) for p in pos}; tape = [rng.randrange(S) for _ in range(N)]
    cfg = init_cfg(tape, heads); bd = bound(pos); fe = first_err(rule, cfg, N + 3); trials += 1
    if fe is None: nodetect += 1; viol += 1
    elif fe > bd: viol += 1
    else: slack[bd - fe] = slack.get(bd - fe, 0) + 1
print(f"B. random multi-head configurations (2-3 heads, ring 4..14): {trials}; bound violated or no ERR: {viol}; slack distribution (bound - first ERR time): {dict(sorted(slack.items()))}")

# ---------------- C exhaustive 2 heads
Q, S, N = 3, 2, 6; tot = 0; viol = 0
for _ in range(8):
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    for p1, p2 in itertools.combinations(range(N), 2):
        for q1 in range(Q):
            for q2 in range(Q):
                for tape in itertools.product(range(S), repeat=N):
                    cfg = init_cfg(list(tape), {p1: q1, p2: q2}); fe = first_err(rule, cfg, N + 3); tot += 1
                    if fe is None or fe > bound([p1, p2]): viol += 1
print(f"C. exhaustive 2-head configurations of a ring of {N} cells (8 random machines, Q={Q}, S={S}): {tot}; violations: {viol}")

# ---------------- D covering
bad = 0; cases = 0; noerr = 0
for _ in range(1500):
    Q = rng.randint(3, 6); S = rng.randint(2, 3); N0 = rng.randint(3, 6)
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    tape = [rng.randrange(S) for _ in range(N0)]; pos = rng.randrange(N0)
    c1 = init_cfg(tape, {pos: 0}); c2 = c1 + c1
    a, b2 = c1, c2; cases += 1
    for t in range(40):
        a = step_ring(rule, a); b2 = step_ring(rule, b2)
        if b2 != a + a: bad += 1; break
        if t == 39 and not any(c[2] == 'ERR' for c in a): noerr += 1
print(f"D. two-block rings versus two copies of the one-block run: {cases} cases, 40 steps each; mismatches: {bad}; (cases whose one-block run never raised ERR, hence neither does the doubled ring: {noerr})")
