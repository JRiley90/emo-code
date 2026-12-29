"""Explicit deterministic Turing machine M_* for TQBF, its transition table, exhaustive verification, and embedding in the radius-1 CA rule.

Input format (all cells are tape cells; L = n + 1 + m(n+1) cells):
   V_0 ... V_{n-1}  '#'  R_1 '|' R_2 '|' ... '|' R_m '$'
 V_i  = quantifier of variable i, 'E' (exists) or 'A' (forall), in the order Q_0 x_0 Q_1 x_1 ... Q_{n-1} x_{n-1};
 R_j  = n column entries in {0, P, N} (variable absent / positive literal / negated literal): clause j; a clause with all entries 0 is the empty clause (false).
 The formula is the conjunction of the clauses; the QBF is true iff Q_0 x_0 ... Q_{n-1} x_{n-1} (AND_j OR_i literal) holds.
Algorithm: iterate assignments in binary-counter order (depth-first over the quantifier tree). At each leaf evaluate the CNF by a marker zig-zag between the variable cells and the clause row;
then back up the tree: if x_i = 0 (first child done) store the child's value in the cell's accumulator, set x_i = 1, clear x_{i+1..}, restart; if x_i = 1 combine the stored value with the child's value by OR (E) or AND (A) and move to level i-1.
Space: the tape never grows beyond the input (L cells); the head never moves left of cell 0 nor right of the last cell.
Python 3 standard library only (the CA part reads emo_ca_full.py from its own directory).
"""
import itertools, random, os, sys, csv, io

# ------------------------------------------------------------------ alphabet
VQ = ("E", "A")
def V(q, first=0, x=0, a=0, m=0): return ("V", q, first, x, a, m)
def C(c, m=0): return ("C", c, m)
def S(k, m=0): return ("S", k, m)
ALPHABET = [V(q, f, x, a, m) for q in VQ for f in (0, 1) for x in (0, 1) for a in (0, 1) for m in (0, 1)] + \
           [C(c, m) for c in "0PN" for m in (0, 1)] + [S(k, m) for k in "#|$" for m in (0, 1)]

# ------------------------------------------------------------------ transition rules: (state, symbol) -> (state', symbol', move)
# states are tuples (name, *params); ACC and REJ are absorbing.
ACC, REJ = ("ACC",), ("REJ",)
def delta(st, sym):
    name = st[0]; p = st[1:]
    kind = sym[0]
    if name == "START":                          # scan right from the left end to the '#', mark it
        if kind == "V": return (st, sym, +1)
        if sym == S("#", 0): return (("ROWS", 1), S("#", 1), 0)
    elif name == "FINDSEP":                      # scan right to the marked separator
        (v,) = p
        if sym[0] == "S" and sym[2] == 1: return (("ROWS", v), sym, 0)
        return (st, sym, +1)
    elif name == "ROWS":                         # at the marked separator
        (v,) = p
        if sym[0] == "S" and sym[2] == 1:
            if sym[1] == "$": return (("BTLEFT", v), S("$", 0), -1)
            return (("ROWMARK", v), S(sym[1], 0), +1)
    elif name == "ROWMARK":                      # mark first column cell of the new row, go find V_0
        (v,) = p
        if kind == "C": return (("FINDV0", v), C(sym[1], 1), -1)
    elif name == "FINDV0":
        (v,) = p
        if kind == "V" and sym[2] == 1: return (("READX", v, 0), V(sym[1], 1, sym[3], sym[4], 1), 0)
        return (st, sym, -1)
    elif name == "READX":                        # at a marked variable cell: read x, go right
        v, s = p
        if kind == "V" and sym[5] == 1: return (("GOC", v, s, sym[3]), sym, +1)
    elif name == "GOC":                          # scan right to the marked column cell
        v, s, x = p
        if kind == "C" and sym[2] == 1:
            s2 = 1 if (s == 1 or (sym[1] == "P" and x == 1) or (sym[1] == "N" and x == 0)) else 0
            return (("NEXTC", v, s2), C(sym[1], 0), +1)
        return (st, sym, +1)
    elif name == "NEXTC":                        # look at the right neighbour of the column just read
        v, s = p
        if kind == "C": return (("FINDVM", v, s), C(sym[1], 1), -1)
        if kind == "S": return (("FINDVMEND", 1 if (v == 1 and s == 1) else 0), S(sym[1], 1), -1)
    elif name == "FINDVM":                       # scan left to the marked variable cell, unmark, step right, mark next
        v, s = p
        if kind == "V" and sym[5] == 1: return (("MARKNEXTV", v, s), V(sym[1], sym[2], sym[3], sym[4], 0), +1)
        return (st, sym, -1)
    elif name == "MARKNEXTV":
        v, s = p
        if kind == "V" and sym[5] == 0: return (("READX", v, s), V(sym[1], sym[2], sym[3], sym[4], 1), 0)
    elif name == "FINDVMEND":                    # row finished: unmark variable marker, go find next marked separator
        (v,) = p
        if kind == "V" and sym[5] == 1: return (("FINDSEP", v), V(sym[1], sym[2], sym[3], sym[4], 0), +1)
        return (st, sym, -1)
    elif name == "BTLEFT":                       # after the last row: scan left to the last variable cell
        (v,) = p
        if kind == "V": return (("BTAT", v), sym, 0)
        return (st, sym, -1)
    elif name == "BTAT":                         # backtrack at variable cell V_i with leaf/child value v
        (v,) = p
        if kind == "V":
            q, first, x, a, m = sym[1:]
            if x == 0: return (("RESET",), V(q, first, 1, v, 0), +1)
            v2 = (1 if (a == 1 or v == 1) else 0) if q == "E" else (1 if (a == 1 and v == 1) else 0)
            if first == 1: return (ACC if v2 == 1 else REJ, sym, 0)
            return (("BTAT", v2), sym, -1)
    elif name == "RESET":                        # clear x on all variable cells to the right
        if kind == "V": return (st, V(sym[1], sym[2], 0, sym[4], 0), +1)
        if sym == S("#", 0): return (("RETURN",), sym, -1)
    elif name == "RETURN":                       # go back to V_0
        if kind == "V":
            if sym[2] == 1: return (("START",), sym, 0)
            return (st, sym, -1)
    elif name in ("ACC", "REJ"):
        return (st, sym, 0)
    return None

def build_table():
    """All (state, symbol) pairs on which delta is defined, found by enumerating the finite state set reachable from the parameter ranges."""
    states = [("START",), ("RESET",), ("RETURN",), ACC, REJ]
    for v in (0, 1):
        for nm in ("FINDSEP", "ROWS", "ROWMARK", "FINDV0", "FINDVMEND", "BTLEFT", "BTAT"): states.append((nm, v))
        for s in (0, 1):
            for nm in ("READX", "NEXTC", "FINDVM", "MARKNEXTV"): states.append((nm, v, s))
            for x in (0, 1): states.append(("GOC", v, s, x))
    table = {}
    for st in states:
        for sym in ALPHABET:
            r = delta(st, sym)
            if r is not None: table[(st, sym)] = r
    return states, table

STATES, TABLE = build_table()
def sname(st): return st[0] + ("(" + ",".join(map(str, st[1:])) + ")" if len(st) > 1 else "")
def yname(sym):
    if sym[0] == "V": return f"V[{sym[1]}{'f' if sym[2] else ''}x{sym[3]}a{sym[4]}{'*' if sym[5] else ''}]"
    if sym[0] == "C": return f"C[{sym[1]}{'*' if sym[2] else ''}]"
    return f"S[{sym[1]}{'*' if sym[2] else ''}]"

# ------------------------------------------------------------------ simulator and reference evaluator
def encode(prefix, clauses):
    n = len(prefix); tape = []
    for i, q in enumerate(prefix): tape.append(V(q, 1 if i == 0 else 0))
    tape.append(S("#"))
    for j, cl in enumerate(clauses):
        tape += [C(c) for c in cl]; tape.append(S("|" if j < len(clauses) - 1 else "$"))
    return tape

def run(tape, max_steps=10**7):
    tape = list(tape); L = len(tape); st = ("START",); pos = 0; steps = 0; lo = hi = 0; seen = set()
    while st not in (ACC, REJ):
        r = TABLE.get((st, tape[pos]))
        if r is None: return "STUCK", steps, (lo, hi), seen
        seen.add((st, tape[pos]))
        st, tape[pos], mv = r; pos += mv; steps += 1; lo = min(lo, pos); hi = max(hi, pos)
        if pos < 0 or pos >= L: return "OUT", steps, (lo, hi), seen
        if steps > max_steps: return "TIMEOUT", steps, (lo, hi), seen
    return ("T" if st == ACC else "F"), steps, (lo, hi), seen

def brute(prefix, clauses):
    n = len(prefix)
    def sat(assign):
        return all(any((c == "P" and assign[i]) or (c == "N" and not assign[i]) for i, c in enumerate(cl)) for cl in clauses)
    def rec(i, assign):
        if i == n: return sat(assign)
        r0, r1 = rec(i + 1, assign + [False]), rec(i + 1, assign + [True])
        return (r0 or r1) if prefix[i] == "E" else (r0 and r1)
    return rec(0, [])

if __name__ == "__main__":
    print(f"machine: {len(STATES)} control states (parameter instances), {len(ALPHABET)} tape symbols, {len(TABLE)} explicit transitions; "
          f"every other (state, symbol) pair is undefined (completed below by 'go to REJ' for the CA embedding)")
    bad = 0; total = 0; sizes = {}; maxspace = 0; used = set(); trues = 0
    def check(prefix, clauses):
        global bad, total, maxspace, trues
        tape = encode(prefix, clauses); out, steps, (lo, hi), seen = run(tape); used.update(seen); total += 1
        want = brute(prefix, clauses); trues += want
        if out not in ("T", "F") or (out == "T") != want or lo < 0 or hi > len(tape) - 1: bad += 1; print("BAD", prefix, clauses, out)
        maxspace = max(maxspace, hi - lo + 1)
    rows = lambda n: list(itertools.product("0PN", repeat=n))
    # exhaustive: n=1,2 with m<=3 clauses; n=3 with m<=2
    for n, mmax in ((1, 3), (2, 3), (3, 2)):
        cnt0 = total
        for prefix in itertools.product("EA", repeat=n):
            for m in range(1, mmax + 1):
                for cls in itertools.product(rows(n), repeat=m): check(prefix, list(cls))
        print(f"exhaustive n={n}, 1..{mmax} clauses (all prefixes, all clauses incl. the empty clause): {total - cnt0} instances")
    # sampled larger instances
    rng = random.Random(2026)
    for n, m, cnt in ((3, 3, 1500), (4, 2, 1500), (4, 4, 600), (5, 5, 300), (6, 4, 100)):
        for _ in range(cnt):
            prefix = [rng.choice("EA") for _ in range(n)]; cls = [[rng.choice("0PN") for _ in range(n)] for _ in range(m)]
            check(prefix, cls)
        print(f"sampled n={n}, m={m}: {cnt} instances")
    print(f"total instances {total}; mismatches or boundary violations: {bad}; true instances {trues}, false instances {total - trues}")
    print(f"transitions actually used in these runs: {len(used)} of {len(TABLE)}")
    # ------------------------------------------------------------ embedding in the CA rule
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "emo_ca_full.py")).read().split("rng = random.Random(1101)")[0]
    ns = {}; exec(src, ns); make_rule, init_cfg, step_ring, proj = (ns[k] for k in ("make_rule", "init_cfg", "step_ring", "proj"))
    sym_id = {s: i for i, s in enumerate(ALPHABET)}; sid = {s: i for i, s in enumerate([st for st in STATES if st not in (ACC, REJ)])}
    Qn = len(sid) + 2; qacc, qrej = Qn - 2, Qn - 1
    stid = lambda st: qacc if st == ACC else qrej if st == REJ else sid[st]
    D = {}
    for st in STATES:
        for sym in ALPHABET:
            r = TABLE.get((st, sym))
            if st in (ACC, REJ): D[(stid(st), sym_id[sym])] = (stid(st), sym_id[sym], 0)
            elif r is None: D[(stid(st), sym_id[sym])] = (qrej, sym_id[sym], 0)       # default: reject, no move
            else: D[(stid(st), sym_id[sym])] = (stid(r[0]), sym_id[r[1]], r[2])
    assert stid(("START",)) == 0
    rule = make_rule(D, Qn)
    def ca_check(prefix, clauses):
        tape = [sym_id[s] for s in encode(prefix, clauses)]; N = len(tape)
        # step both until the machine halts, compare projections every step
        cfg = init_cfg(tape, 0, q0=0); t = list(tape); q = 0; pos = 0; steps = 0; tacc = None
        while True:
            if q == qacc and tacc is None: tacc = (steps, pos)
            if q in (qacc, qrej): break
            q2, w, d = D[(q, t[pos])]; t[pos] = w; q = q2; pos += d; steps += 1
            cfg = step_ring(rule, cfg)
            if any(c[2] == 'ERR' for c in cfg): return "ERR"
            tape_ca, heads = proj(cfg)
            if list(tape_ca) != t or heads != [(pos, q)] and not (q in (qacc, qrej) and heads == [(pos, q)]): return "MISMATCH"
        # run on to see ACC arrive at cell 0
        out = None
        if tacc is not None:
            ta, p = tacc; need = ta + 1 + min(p, N - p)
            # replay from the start to the needed time
            cfg2 = init_cfg(tape, 0, q0=0)
            for k in range(need): cfg2 = step_ring(rule, cfg2)
            before = init_cfg(tape, 0, q0=0)
            for k in range(need - 1): before = step_ring(rule, before)
            out = ("ACC_OK" if cfg2[0][2] == 'ACC' and before[0][2] != 'ACC' else "ACC_TIME_BAD")
        else:
            cfg2 = cfg
            for k in range(2 * N + 3): cfg2 = step_ring(rule, cfg2)
            out = "NO_ACC" if all(c[2] != 'ACC' for c in cfg2) else "ACC_SPURIOUS"
        return out
    res = {}; ca_bad = 0; ca_total = 0
    def ca_run(prefix, clauses):
        global ca_bad, ca_total
        out = ca_check(prefix, clauses); want = brute(prefix, clauses); ca_total += 1
        ok = (out == "ACC_OK") if want else (out == "NO_ACC")
        res[out] = res.get(out, 0) + 1
        if not ok: ca_bad += 1; print("CA BAD", prefix, clauses, out)
    for n, mmax in ((1, 2), (2, 2)):
        for prefix in itertools.product("EA", repeat=n):
            for m in range(1, mmax + 1):
                for cls in itertools.product(rows(n), repeat=m): ca_run(prefix, list(cls))
    rng = random.Random(7)
    for _ in range(60):
        n = rng.randint(2, 3); m = rng.randint(1, 2)
        ca_run([rng.choice("EA") for _ in range(n)], [[rng.choice("0PN") for _ in range(n)] for _ in range(m)])
    print(f"CA embedding: {ca_total} instances (all n<=2, m<=2 plus 60 random n<=3); ring size N = n+1+m(n+1); outcomes {res}; failures {ca_bad}")
    print("  each instance: CA tape and head matched the machine at every step, no ERR, ACC reached cell 0 exactly at t_a+1+min(p,N-p) for true formulas, never for false ones")
    # machine-readable table (written to the current directory)
    with open("tqbf_machine_table.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["state", "read", "next_state", "write", "move"])
        for (st, sym), (st2, sym2, mv) in sorted(TABLE.items(), key=lambda kv: (sname(kv[0][0]), yname(kv[0][1]))):
            w.writerow([sname(st), yname(sym), sname(st2), yname(sym2), mv])
    print("wrote tqbf_machine_table.csv with", len(TABLE), "rows")
