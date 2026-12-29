"""Full radius-1 CA rule simulating a TM on a ring with boundary markers, ERR trap and ACC latch.
Cell = (a, h, c, b): a tape symbol, h head state or None, c in {'OK','ACC','ERR'}, b in {'L','I','R'}.
Machine states 0..Q-1; state Q-2 = accept (absorbing), Q-1 = reject (absorbing). delta[(q,a)] = (q', w, d).
"""
import random, itertools

def rand_delta(rng, Q, S):
    d = {}
    for q in range(Q):
        for a in range(S):
            if q >= Q - 2: d[(q, a)] = (q, a, 0)           # absorbing halting states
            else: d[(q, a)] = (rng.randrange(Q), rng.randrange(S), rng.choice((-1, 0, 1)))
    return d

ALLOWED_B = {('R','L','I'), ('L','I','I'), ('I','I','I'), ('I','I','R'), ('I','R','L'), ('L','I','R')}

def make_rule(delta, Q):
    qacc = Q - 2
    def crosses(cell):
        a, h, c, b = cell
        if h is None: return None
        q2, w, d = delta[(h, a)]
        return d
    def valid(l, c, r):
        if 'ERR' in (l[2], c[2], r[2]): return False
        if sum(x[1] is not None for x in (l, c, r)) > 1: return False
        if (l[3], c[3], r[3]) not in ALLOWED_B: return False
        # head may not move across a boundary (including wrap-around)
        for cell in (l, c, r):
            d = crosses(cell)
            if d == -1 and cell[3] == 'L': return False
            if d == 1 and cell[3] == 'R': return False
        return True
    def rule(l, c, r):
        a, h, ctrl, b = c
        if not valid(l, c, r): return (a, None, 'ERR', b)
        ctrl2 = 'ACC' if (l[2] == 'ACC' or c[2] == 'ACC' or r[2] == 'ACC' or h == qacc) else 'OK'
        if h is not None:
            q2, w, d = delta[(h, a)]
            return (w, q2 if d == 0 else None, ctrl2, b)
        if l[1] is not None:
            q2, w, d = delta[(l[1], l[0])]
            if d == 1: return (a, q2, ctrl2, b)
        if r[1] is not None:
            q2, w, d = delta[(r[1], r[0])]
            if d == -1: return (a, q2, ctrl2, b)
        return (a, None, ctrl2, b)
    return rule

def step_ring(rule, cfg):
    n = len(cfg)
    return [rule(cfg[i - 1], cfg[i], cfg[(i + 1) % n]) for i in range(n)]

def init_cfg(tape, pos, q0=0):
    N = len(tape)
    return [(tape[i], q0 if i == pos else None, 'OK', 'L' if i == 0 else ('R' if i == N - 1 else 'I')) for i in range(N)]

def tm_traj(delta, Q, tape, pos, T):
    tape = list(tape); N = len(tape); q = 0; traj = [(tuple(tape), pos, q)]; fault = None
    for t in range(T):
        q2, w, d = delta[(q, tape[pos])]
        npos = pos + d
        if not (0 <= npos < N) and not (d == 0):
            fault = t; break                    # head would leave the ring at step t -> t+1
        tape[pos] = w; pos = npos; q = q2
        traj.append((tuple(tape), pos, q))
    return traj, fault

def proj(cfg):
    heads = [(i, c[1]) for i, c in enumerate(cfg) if c[1] is not None]
    return tuple(c[0] for c in cfg), heads

rng = random.Random(1101)
# ---- Test 1: simulation, acceptance timing, ERR on boundary exit, no false acceptance
stats = dict(machines=0, steps=0, accepted=0, rejected=0, faulted=0, running=0, bad=0)
for trial in range(6000):
    Q = rng.randint(3, 6); S = rng.randint(2, 3); N = rng.randint(3, 9)
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    tape = [rng.randrange(S) for _ in range(N)]; pos = rng.choice((0, 0, rng.randrange(N)))
    T = 60
    traj, fault = tm_traj(delta, Q, tape, pos, T)
    cfg = init_cfg(tape, pos)
    first_acc0 = None; tacc = None
    for t, (tp, p, q) in enumerate(traj):
        if t > 0: cfg = step_ring(rule, cfg)
        pr_tape, heads = proj(cfg)
        ok = (pr_tape == tp and heads == [(p, q)] and all(c[2] in ('OK', 'ACC') for c in cfg))
        if not ok: stats['bad'] += 1; break
        if tacc is None and q == Q - 2: tacc, pacc = t, p
        if first_acc0 is None and cfg[0][2] == 'ACC': first_acc0 = t
        stats['steps'] += 1
    # continue CA beyond TM trajectory to reach ACC at cell 0 / ERR
    horizon = len(traj) + N + 3
    for t in range(len(traj), horizon):
        cfg = step_ring(rule, cfg)
        if first_acc0 is None and cfg[0][2] == 'ACC' and fault is None: first_acc0 = t
    stats['machines'] += 1
    if fault is not None:
        stats['faulted'] += 1
        if not any(c[2] == 'ERR' for c in cfg): stats['bad'] += 1                # ERR must be raised
        if tacc is not None and first_acc0 is not None and first_acc0 != tacc + 1 + min(pacc, N - pacc): stats['bad'] += 1
    elif tacc is not None:
        stats['accepted'] += 1
        if first_acc0 != tacc + 1 + min(pacc, N - pacc): stats['bad'] += 1                      # exact ACC arrival time at cell 0
    else:
        stats['rejected' if traj[-1][2] == Q - 1 else 'running'] += 1
        if first_acc0 is not None: stats['bad'] += 1                             # no false acceptance
print("Test 1 (simulation, ACC arrival t_acc+1+ring distance to cell 0, ERR on exit, no false ACC):", stats)

# ---- Test 2: exhaustive local checks over ALL neighbourhoods of a small alphabet
def all_cells(Q, S):
    return [(a, h, c, b) for a in range(S) for h in [None] + list(range(Q)) for c in ('OK', 'ACC', 'ERR') for b in ('L', 'I', 'R')]
Q, S = 4, 2
bad = 0; total = 0; made_ACC_from_nothing = 0
for trial in range(3):
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q); cells = all_cells(Q, S)
    for l in cells:
        for c in cells:
            for r in cells:
                total += 1
                o = rule(l, c, r)
                assert o in cells
                if o[2] == 'ACC' and not (l[2] == 'ACC' or c[2] == 'ACC' or r[2] == 'ACC' or c[1] == Q - 2): made_ACC_from_nothing += 1
                if 'ERR' in (l[2], c[2], r[2]) and o[2] != 'ERR': bad += 1           # ERR spreads at speed 1
                if o[3] != c[3]: bad += 1                                           # boundary markers static
                if c[2] == 'ACC' and o[2] != 'ACC' and not ('ERR' in (l[2], c[2], r[2]) or True and o[2] == 'ERR'): bad += 1
print(f"Test 2 (totality + local properties over {total} neighbourhoods): ACC created without source = {made_ACC_from_nothing}; violations = {bad}")

# ---- Test 3: exhaustive over all well-formed configurations of ring N=4 (single head, ctrl in {OK,ACC})
Q, S, N = 4, 2, 4
viol = 0; cnt = 0; faults = 0
for trial in range(5):
    delta = rand_delta(rng, Q, S); rule = make_rule(delta, Q)
    for tape in itertools.product(range(S), repeat=N):
        for pos in range(N):
            for q in range(Q):
                for ctrls in itertools.product(('OK', 'ACC'), repeat=N):
                    cfg = [(tape[i], q if i == pos else None, ctrls[i], 'L' if i == 0 else ('R' if i == N - 1 else 'I')) for i in range(N)]
                    nxt = step_ring(rule, cfg); cnt += 1
                    a2, w, d = delta[(q, tape[pos])]
                    exits = (d == -1 and pos == 0) or (d == 1 and pos == N - 1)
                    if exits:
                        faults += 1
                        if not any(c[2] == 'ERR' for c in nxt): viol += 1
                    else:
                        t2 = list(tape); t2[pos] = w
                        exp_pos = pos + d
                        heads = [(i, c[1]) for i, c in enumerate(nxt) if c[1] is not None]
                        if tuple(c[0] for c in nxt) != tuple(t2) or heads != [(exp_pos, a2)] or any(c[2] == 'ERR' for c in nxt): viol += 1
print(f"Test 3 (all {cnt} well-formed ring-4 configs x 5 machines): outward-move configs {faults} all raise ERR; violations = {viol}")
print("alphabet size |Sigma*| = S*(Q+1)*3*3 =", S * (Q + 1) * 9, "for S=2,Q=4 (head track includes 'no head')")
