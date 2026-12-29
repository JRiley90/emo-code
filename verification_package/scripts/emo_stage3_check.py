import random

# Random deterministic TM: states 0..Q-1 plus HALT=Q; symbols 0..S-1 (0 blank).
def rand_tm(rng, Q, S):
    return {(q, s): (rng.randrange(Q + 1), rng.randrange(S), rng.choice((-1, 1)))
            for q in range(Q) for s in range(S)}

def tm_run(delta, Q, tape0, head0, T):
    """tape as dict; yields (tape copy, head, state) after each step; stops at halt."""
    tape = dict(tape0); h = head0; q = 0
    traj = [(dict(tape), h, q)]
    for _ in range(T):
        if q == Q: break
        s = tape.get(h, 0)
        q2, w, d = delta[(q, s)]
        tape[h] = w; h += d; q = q2
        traj.append((dict(tape), h, q))
    return traj

# ---- Cellular automaton, radius 1, alphabet: ('s',x) plain, ('h',q,x) head cell, 'W' wall.
def ca_rule(delta, Q, l, c, r):
    if c == 'W': return 'W'
    if c[0] == 'h':
        q, x = c[1], c[2]
        if q == Q: return c                      # halted: frozen
        q2, w, d = delta[(q, x)]
        return ('s', w)
    # plain cell: does a neighbouring non-halted head move onto me?
    if l != 'W' and l[0] == 'h' and l[1] != Q:
        q, x = l[1], l[2]; q2, w, d = delta[(q, x)]
        if d == 1: return ('h', q2, c[1])
    if r != 'W' and r[0] == 'h' and r[1] != Q:
        q, x = r[1], r[2]; q2, w, d = delta[(q, x)]
        if d == -1: return ('h', q2, c[1])
    return c

def ca_step(delta, Q, cfg):
    n = len(cfg)
    return [ca_rule(delta, Q, cfg[i-1] if i > 0 else 'W', cfg[i], cfg[i+1] if i < n-1 else 'W') for i in range(n)]

def encode(tape, h, q, lo, hi):
    cfg = ['W']
    for i in range(lo, hi + 1):
        cfg.append(('h', q, tape.get(i, 0)) if i == h else ('s', tape.get(i, 0)))
    cfg.append('W')
    return cfg

# ---- Generalized shift: bi-infinite word, head-relative. State (word dict, origin implicit at head).
# Window [-1,1]; Phi = sigma^D o G with D chosen from the rewritten window. Head always at index 0.
def gs_encode(tape, h, q):
    return (q, {i - h: v for i, v in tape.items() if v != 0})
def gs_step(delta, Q, st):
    q, w = st
    if q == Q: return st
    x = w.get(0, 0)
    q2, wr, d = delta[(q, x)]
    w2 = dict(w)
    if wr != 0: w2[0] = wr
    else: w2.pop(0, None)
    # window rewrite G done (head cell replaced by written symbol, state carried in marker), then shift by d
    return (q2, {i - d: v for i, v in w2.items()})

rng = random.Random(20261101)
tm_cases = ca_cases = gs_cases = ca_steps = gs_steps = 0
bad = 0
for trial in range(4000):
    Q = rng.randint(1, 4); S = rng.randint(2, 3)
    delta = rand_tm(rng, Q, S)
    tape0 = {i: rng.randrange(S) for i in range(-3, 4) if rng.random() < 0.6}
    T = 40
    traj = tm_run(delta, Q, tape0, 0, T)
    tm_cases += 1
    # Generalized shift check (unbounded tape, no boundary issues)
    st = gs_encode(*traj[0][0:1], traj[0][1], traj[0][2]) if False else gs_encode(traj[0][0], traj[0][1], traj[0][2])
    for (tape, h, q) in traj[1:]:
        st = gs_step(delta, Q, st)
        if st != gs_encode(tape, h, q): bad += 1; break
        gs_steps += 1
    gs_cases += 1
    # CA check: only while head stays at least 1 inside the window
    lo, hi = -45, 45
    cfg = encode(*traj[0][0:3][:3][:0] or (traj[0][0], traj[0][1], traj[0][2]), lo, hi) if False else encode(traj[0][0], traj[0][1], traj[0][2], lo, hi)
    for (tape, h, q) in traj[1:]:
        cfg = ca_step(delta, Q, cfg)
        if cfg != encode(tape, h, q, lo, hi): bad += 1; break
        if sum(1 for c in cfg if c != 'W' and c[0] == 'h') != 1: bad += 1; break   # single-head invariant
        ca_steps += 1
    ca_cases += 1
print(f"machines tested: {tm_cases}; generalized-shift steps checked: {gs_steps}; CA steps checked: {ca_steps}; mismatches: {bad}")
