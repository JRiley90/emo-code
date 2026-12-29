"""Explicit deterministic Turing machine M_SAT that decides CNF satisfiability from a LITERAL-LIST encoding of size Theta((n+m) log n), its table,
exhaustive and random verification, and its embedding in the radius-1 CA rule (Appendix M of the manuscript).

Input tape (L cells), k = max(1, ceil(log2 n)):
   block_0 block_1 ... block_{n-1}  '#'  clause_1 CE clause_2 CE ... clause_m CE  '$'
 block_j  = k index cells B(bit) (binary expansion of j, most significant first), then one value cell V(v), v = 0 initially;
            the very first cell of the tape carries the flag 'first'.
 clause   = a (possibly empty) sequence of literals;  literal = one sign cell S(neg) followed by k index cells L(bit) (binary index of the variable).
Algorithm: the value cells form a little-endian binary counter; for each assignment the machine checks every clause by, for each literal, comparing its
index bits with the index bits of block 0, 1, ... in turn (two marker bits alpha on the literal and beta on the block, moved bit by bit), reading the value
cell of the matching block; the first assignment that satisfies all clauses leads to ACC; an overflow of the counter leads to REJ.
Marks: B cells carry beta and the 'first' flag; S cells carry delta (the current literal) and sat (clause already satisfied); L cells carry alpha.
The tape never grows; the head never leaves cells 0..L-1.
Python 3 standard library only (the CA part reads emo_ca_full.py from its own directory).
"""
import itertools, random, os, csv, math

def Bc(b, beta=0, first=0): return ("B", b, beta, first)
def Vc(v): return ("V", v)
HASH, CE, END = ("H",), ("C",), ("E",)
def Sg(neg, d=0, sat=0): return ("S", neg, d, sat)
def Lb(b, a=0): return ("L", b, a)
ALPHABET = [Bc(b, be, f) for b in (0, 1) for be in (0, 1) for f in (0, 1)] + [Vc(0), Vc(1), HASH, CE, END] + \
           [Sg(n, d, s) for n in (0, 1) for d in (0, 1) for s in (0, 1)] + [Lb(b, a) for b in (0, 1) for a in (0, 1)]
ACC, REJ = ("ACC",), ("REJ",)

def delta(st, s):
    nm = st[0]; p = st[1:]; k = s[0]
    if nm == "START":
        if s == HASH: return (("AFTERHASH",), s, +1)
        return (st, s, +1)
    if nm == "AFTERHASH":
        if s == END: return (ACC, s, 0)
        if s == CE: return (("FAILLEFT",), s, -1)                      # empty first clause
        if k == "S": return (("LITSTART", s[1]), Sg(s[1], 1, 0), 0)
    elif nm == "LITSTART":
        (neg,) = p
        if k == "S" and s[2] == 1: return (("LIT1", neg), s, +1)
    elif nm == "LIT1":
        (neg,) = p
        if k == "L": return (("TOFIRST", neg), Lb(s[1], 1), -1)
    elif nm == "TOFIRST":
        (neg,) = p
        if k == "B" and s[3] == 1: return (("FINDA", neg, 1), Bc(s[1], 1, 1), +1)
        return (st, s, -1)
    elif nm == "FINDA":
        neg, eq = p
        if k == "L" and s[2] == 1: return (("PEEK", neg, s[1], eq), Lb(s[1], 0), +1)
        return (st, s, +1)
    elif nm == "PEEK":
        neg, x, eq = p
        if k == "L" and s[2] == 0: return (("FINDB", neg, x, 1, eq), Lb(s[1], 1), -1)
        return (("FINDB", neg, x, 0, eq), s, -1)
    elif nm == "FINDB":
        neg, x, more, eq = p
        if k == "B" and s[2] == 1:
            eq2 = 1 if (eq == 1 and x == s[1]) else 0
            return ((("SETB", neg, eq2) if more else ("ENDCMP", neg, eq2)), Bc(s[1], 0, s[3]), +1)
        return (st, s, -1)
    elif nm == "SETB":
        neg, eq = p
        if k == "B" and s[2] == 0: return (("FINDA", neg, eq), Bc(s[1], 1, s[3]), +1)
    elif nm == "ENDCMP":
        neg, eq = p
        if k == "V":
            if eq: return (("TOLIT", s[1] ^ neg), s, +1)
            return (("NEXTBLK", neg), s, +1)
    elif nm == "NEXTBLK":
        (neg,) = p
        if k == "B" and s[2] == 0: return (("RETRY", neg), Bc(s[1], 1, s[3]), +1)
        if s == HASH: return (REJ, s, 0)                                # index out of range: malformed input
    elif nm == "RETRY":
        (neg,) = p
        if k == "S" and s[2] == 1: return (("RETRY1", neg), s, +1)
        return (st, s, +1)
    elif nm == "RETRY1":
        (neg,) = p
        if k == "L" and s[2] == 0: return (("FINDA", neg, 1), Lb(s[1], 1), 0)
    elif nm == "TOLIT":
        (t,) = p
        if k == "S" and s[2] == 1: return (("SKIPLB", 1 if (s[3] == 1 or t == 1) else 0), Sg(s[1], 0, 0), +1)
        return (st, s, +1)
    elif nm == "SKIPLB":
        (sat,) = p
        if k == "L": return (st, s, +1)
        if k == "S" and s[2] == 0: return (("LITSTART", s[1]), Sg(s[1], 1, sat), 0)
        if s == CE: return ((("NEXTCL",) if sat else ("FAILLEFT",)), s, (+1 if sat else -1))
    elif nm == "NEXTCL":
        if s == END: return (ACC, s, 0)
        if s == CE: return (("FAILLEFT",), s, -1)
        if k == "S" and s[2] == 0: return (("LITSTART", s[1]), Sg(s[1], 1, 0), 0)
    elif nm == "FAILLEFT":
        if k == "B" and s[3] == 1: return (("INC",), s, +1)
        return (st, s, -1)
    elif nm == "INC":
        if k == "B": return (st, s, +1)
        if s == Vc(1): return (st, Vc(0), +1)
        if s == Vc(0): return (("START",), Vc(1), +1)
        if s == HASH: return (REJ, s, 0)
    return None

def build_table():
    T = {}; seen = {("START",)}; todo = [("START",)]
    while todo:
        st = todo.pop()
        if st in (ACC, REJ): continue
        for s in ALPHABET:
            r = delta(st, s)
            if r is not None:
                T[(st, s)] = r
                if r[0] not in seen: seen.add(r[0]); todo.append(r[0])
    return T, seen
TABLE, STATES = build_table()
STATES = sorted(STATES, key=str)

def kbits(n): return max(1, math.ceil(math.log2(n))) if n > 1 else 1
def encode(n, clauses):
    k = kbits(n); t = []
    for j in range(n):
        bits = [(j >> (k - 1 - i)) & 1 for i in range(k)]
        for i, b in enumerate(bits): t.append(Bc(b, 0, 1 if (j == 0 and i == 0) else 0))
        t.append(Vc(0))
    t.append(HASH)
    for cl in clauses:
        for (v, neg) in cl:
            t.append(Sg(neg, 0, 0))
            for i in range(k): t.append(Lb((v >> (k - 1 - i)) & 1, 0))
        t.append(CE)
    t.append(END)
    return t

def run(tape, max_steps=5 * 10**7):
    tape = list(tape); L = len(tape); st = ("START",); pos = 0; steps = 0; lo = hi = 0; seen = set()
    while st not in (ACC, REJ):
        r = TABLE.get((st, tape[pos]))
        if r is None: return "STUCK", steps, (lo, hi), seen
        seen.add((st, tape[pos])); st, tape[pos], mv = r; pos += mv; steps += 1; lo = min(lo, pos); hi = max(hi, pos)
        if pos < 0 or pos >= L: return "OUT", steps, (lo, hi), seen
        if steps > max_steps: return "TIMEOUT", steps, (lo, hi), seen
    return ("T" if st == ACC else "F"), steps, (lo, hi), seen

def brute(n, clauses):
    for a in range(2 ** n):
        if all(any(((a >> v) & 1) != neg for (v, neg) in cl) for cl in clauses): return True       # literal true iff value xor neg
    return False

def sname(s):
    return s[0] + ("(" + ",".join(map(str, s[1:])) + ")" if len(s) > 1 else "")
def yname(y):
    if y[0] == "B": return f"B[{y[1]}{'b' if y[2] else ''}{'f' if y[3] else ''}]"
    if y[0] == "V": return f"V[{y[1]}]"
    if y[0] == "S": return f"S[{'n' if y[1] else 'p'}{'d' if y[2] else ''}{'s' if y[3] else ''}]"
    if y[0] == "L": return f"L[{y[1]}{'a' if y[2] else ''}]"
    return {"H": "#", "C": "|", "E": "$"}[y[0]]

if __name__ == "__main__":
    print(f"machine: {len(STATES)} control states (parameter instances, including ACC and REJ), {len(ALPHABET)} tape symbols, {len(TABLE)} explicit transitions; every other (state, symbol) pair is undefined")
    bad = total = 0; maxsp = 0; used = set(); trues = 0; mx_steps = 0
    def check(n, cls):
        global bad, total, maxsp, trues, mx_steps
        tape = encode(n, cls); out, steps, (lo, hi), seen = run(tape); used.update(seen); total += 1; want = brute(n, cls); trues += want
        mx_steps = max(mx_steps, steps)
        if out not in ("T", "F") or (out == "T") != want or lo < 0 or hi > len(tape) - 1: bad += 1; print("BAD", n, cls, out)
    lits = lambda n: [(v, g) for v in range(n) for g in (0, 1)]
    def clauses_upto(n, maxlen): return [list(c) for ln in range(maxlen + 1) for c in itertools.product(lits(n), repeat=ln)]
    for n, mmax, ml in ((1, 3, 2), (2, 2, 2), (3, 1, 3)):
        c0 = total; cs = clauses_upto(n, ml)
        for m in range(0, mmax + 1):
            for cls in itertools.product(cs, repeat=m): check(n, list(cls))
        print(f"exhaustive n={n}: all formulas with 0..{mmax} clauses of length 0..{ml} (empty clause allowed): {total - c0} instances")
    rng = random.Random(4242)
    for n, m, cnt in ((3, 4, 1200), (4, 6, 1200), (5, 8, 800), (6, 10, 500), (7, 12, 300), (8, 14, 150)):
        for _ in range(cnt):
            cls = [[(rng.randrange(n), rng.randrange(2)) for _ in range(rng.randint(1, 3))] for _ in range(m)]; check(n, cls)
        print(f"random n={n}, m={m}, clauses of 1 to 3 literals (indices not a power of two for n=3,5,6,7): {cnt} instances")
    print(f"total instances {total}; mismatches, stuck runs or tape-boundary violations: {bad}; satisfiable {trues}, unsatisfiable {total - trues}; longest run {mx_steps} steps")
    print(f"transitions actually used in these runs: {len(used)} of {len(TABLE)}")
    # encoding size
    for n in (4, 16, 64, 256):
        m = 3 * n; cl = [[(i % n, 0), ((i * 7 + 1) % n, 1), ((i * 13 + 2) % n, 0)] for i in range(m)]
        print(f"encoding length for n={n}, m={m} three-literal clauses: L={len(encode(n, cl))}, L/(n log2 n)={len(encode(n, cl)) / (n * math.log2(n)):.2f}")
    # ---- embedding in the CA rule
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "emo_ca_full.py")).read().split("rng = random.Random(1101)")[0]
    ns = {}; exec(src, ns); make_rule, init_cfg, step_ring, proj = (ns[x] for x in ("make_rule", "init_cfg", "step_ring", "proj"))
    sym_id = {s: i for i, s in enumerate(ALPHABET)}; sid = {s: i for i, s in enumerate([("START",)] + [x for x in STATES if x not in (ACC, REJ, ("START",))])}
    Qn = len(sid) + 2; qacc, qrej = Qn - 2, Qn - 1
    stid = lambda x: qacc if x == ACC else qrej if x == REJ else sid[x]
    Dm = {}
    for x in STATES:
        for y in ALPHABET:
            r = TABLE.get((x, y))
            if x in (ACC, REJ): Dm[(stid(x), sym_id[y])] = (stid(x), sym_id[y], 0)
            elif r is None: Dm[(stid(x), sym_id[y])] = (qrej, sym_id[y], 0)
            else: Dm[(stid(x), sym_id[y])] = (stid(r[0]), sym_id[r[1]], r[2])
    assert stid(("START",)) == 0
    rule = make_rule(Dm, Qn)
    def ca_check(n, cls):
        tape = [sym_id[y] for y in encode(n, cls)]; N = len(tape)
        cfg = init_cfg(tape, 0, q0=0); t = list(tape); q = 0; pos = 0; steps = 0; tacc = None
        while True:
            if q == qacc and tacc is None: tacc = (steps, pos)
            if q in (qacc, qrej): break
            q2, w, d = Dm[(q, t[pos])]; t[pos] = w; q = q2; pos += d; steps += 1
            cfg = step_ring(rule, cfg)
            if any(c[2] == 'ERR' for c in cfg): return "ERR"
            tp, heads = proj(cfg)
            if list(tp) != t or heads != [(pos, q)]: return "MISMATCH"
        if tacc is not None:
            ta, pp = tacc; need = ta + 1 + min(pp, N - pp)
            c2 = init_cfg(tape, 0, q0=0)
            for _ in range(need - 1): c2 = step_ring(rule, c2)
            before_acc = c2[0][2] != 'ACC'; c2 = step_ring(rule, c2)
            return "ACC_OK" if (c2[0][2] == 'ACC' and before_acc) else "ACC_TIME_BAD"
        c2 = cfg
        for _ in range(2 * N + 3): c2 = step_ring(rule, c2)
        return "NO_ACC" if all(c[2] != 'ACC' for c in c2) else "ACC_SPURIOUS"
    res = {}; cabad = catot = 0
    def ca_run(n, cls):
        global cabad, catot
        out = ca_check(n, cls); want = brute(n, cls); catot += 1; res[out] = res.get(out, 0) + 1
        if not ((out == "ACC_OK") if want else (out == "NO_ACC")): cabad += 1; print("CA BAD", n, cls, out)
    for n, mmax, ml in ((1, 2, 2), (2, 1, 2)):
        cs = clauses_upto(n, ml)
        for m in range(0, mmax + 1):
            for cls in itertools.product(cs, repeat=m): ca_run(n, list(cls))
    rng = random.Random(8)
    for _ in range(40):
        n = rng.randint(2, 3); ca_run(n, [[(rng.randrange(n), rng.randrange(2)) for _ in range(rng.randint(1, 2))] for _ in range(rng.randint(1, 2))])
    print(f"CA embedding: {catot} instances (all formulas for n=1 with <=2 clauses, n=2 with <=1 clause, clause length <=2; 40 random with n<=3); outcomes {res}; failures {cabad}")
    print("  each instance: CA tape and head matched the machine at every step, no ERR, ACC reached cell 0 exactly at t_a+1+min(p,N-p) for satisfiable formulas, never for unsatisfiable ones")
    with open("sat_literal_machine_table.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["state", "read", "next_state", "write", "move"])
        for (x, y), (x2, y2, mv) in sorted(TABLE.items(), key=lambda kv: (sname(kv[0][0]), yname(kv[0][1]))): w.writerow([sname(x), yname(y), sname(x2), yname(y2), mv])
    print("wrote sat_literal_machine_table.csv with", len(TABLE), "rows")
