"""Independent M* generator, written from the S1 specification (sections 1-3 of
s1_spec.md) only. Structure: an explicit per-state dispatch table built from
the section 3 rules, not the filed generator's if-chain delta(). Its output is
diffed against the filed tqbf_machine_table.csv: an exact match shows the
specification, as written, determines the table completely. It does NOT show
that prose alone determines the table (see S1 section 9).

RECONSTRUCTION - 25 November 2026.
"""
import csv, io, sys

ACC, REJ = ("ACC",), ("REJ",)

# --- alphabet (S1 section 1) ---
def V(q, f=0, x=0, a=0, m=0): return ("V", q, f, x, a, m)
def C(c, m=0): return ("C", c, m)
def S(k, m=0): return ("S", k, m)
ALPHABET = [V(q, f, x, a, m) for q in ("E", "A") for f in (0, 1) for x in (0, 1) for a in (0, 1) for m in (0, 1)] + \
           [C(c, m) for c in "0PN" for m in (0, 1)] + \
           [S(k, m) for k in "#|$" for m in (0, 1)]

# --- name encodings (S1 section 1) ---
def sname(st):
    return st[0] + ("(" + ",".join(map(str, st[1:])) + ")" if len(st) > 1 else "")
def yname(sym):
    if sym[0] == "V": return f"V[{sym[1]}{'f' if sym[2] else ''}x{sym[3]}a{sym[4]}{'*' if sym[5] else ''}]"
    if sym[0] == "C": return f"C[{sym[1]}{'*' if sym[2] else ''}]"
    return f"S[{sym[1]}{'*' if sym[2] else ''}]"

# --- per-state rules (S1 section 3), as a dispatch table ---
def h_START(p, sym):
    if sym[0] == "V": return (("START",), sym, +1)
    if sym == S("#", 0): return (("ROWS", 1), S("#", 1), 0)
    return None
def h_FINDSEP(p, sym):
    (v,) = p
    if sym[0] == "S" and sym[2] == 1: return (("ROWS", v), sym, 0)
    return (("FINDSEP", v), sym, +1)
def h_ROWS(p, sym):
    (v,) = p
    if sym[0] == "S" and sym[2] == 1:
        if sym[1] == "$": return (("BTLEFT", v), S("$", 0), -1)
        return (("ROWMARK", v), S(sym[1], 0), +1)
    return None
def h_ROWMARK(p, sym):
    (v,) = p
    if sym[0] == "C": return (("FINDV0", v), C(sym[1], 1), -1)
    return None
def h_FINDV0(p, sym):
    (v,) = p
    if sym[0] == "V" and sym[2] == 1: return (("READX", v, 0), V(sym[1], 1, sym[3], sym[4], 1), 0)
    return (("FINDV0", v), sym, -1)
def h_READX(p, sym):
    v, s = p
    if sym[0] == "V" and sym[5] == 1: return (("GOC", v, s, sym[3]), sym, +1)
    return None
def h_GOC(p, sym):
    v, s, x = p
    if sym[0] == "C" and sym[2] == 1:
        s2 = 1 if (s == 1 or (sym[1] == "P" and x == 1) or (sym[1] == "N" and x == 0)) else 0
        return (("NEXTC", v, s2), C(sym[1], 0), +1)
    return (("GOC", v, s, x), sym, +1)
def h_NEXTC(p, sym):
    v, s = p
    if sym[0] == "C": return (("FINDVM", v, s), C(sym[1], 1), -1)
    if sym[0] == "S": return (("FINDVMEND", 1 if (v == 1 and s == 1) else 0), S(sym[1], 1), -1)
    return None
def h_FINDVM(p, sym):
    v, s = p
    if sym[0] == "V" and sym[5] == 1: return (("MARKNEXTV", v, s), V(sym[1], sym[2], sym[3], sym[4], 0), +1)
    return (("FINDVM", v, s), sym, -1)
def h_MARKNEXTV(p, sym):
    v, s = p
    if sym[0] == "V" and sym[5] == 0: return (("READX", v, s), V(sym[1], sym[2], sym[3], sym[4], 1), 0)
    return None
def h_FINDVMEND(p, sym):
    (v,) = p
    if sym[0] == "V" and sym[5] == 1: return (("FINDSEP", v), V(sym[1], sym[2], sym[3], sym[4], 0), +1)
    return (("FINDVMEND", v), sym, -1)
def h_BTLEFT(p, sym):
    (v,) = p
    if sym[0] == "V": return (("BTAT", v), sym, 0)
    return (("BTLEFT", v), sym, -1)
def h_BTAT(p, sym):
    (v,) = p
    if sym[0] == "V":
        q, first, x, a, m = sym[1:]
        if x == 0: return (("RESET",), V(q, first, 1, v, 0), +1)
        v2 = (1 if (a == 1 or v == 1) else 0) if q == "E" else (1 if (a == 1 and v == 1) else 0)
        if first == 1: return (ACC if v2 == 1 else REJ, sym, 0)
        return (("BTAT", v2), sym, -1)
    return None
def h_RESET(p, sym):
    if sym[0] == "V": return (("RESET",), V(sym[1], sym[2], 0, sym[4], 0), +1)
    if sym == S("#", 0): return (("RETURN",), sym, -1)
    return None
def h_RETURN(p, sym):
    if sym[0] == "V":
        if sym[2] == 1: return (("START",), sym, 0)
        return (("RETURN",), sym, -1)
    return None
def h_HALT(p, sym):
    return None  # replaced below: ACC/REJ self-loop is handled in delta()

HANDLERS = {"START": h_START, "FINDSEP": h_FINDSEP, "ROWS": h_ROWS, "ROWMARK": h_ROWMARK,
            "FINDV0": h_FINDV0, "READX": h_READX, "GOC": h_GOC, "NEXTC": h_NEXTC,
            "FINDVM": h_FINDVM, "MARKNEXTV": h_MARKNEXTV, "FINDVMEND": h_FINDVMEND,
            "BTLEFT": h_BTLEFT, "BTAT": h_BTAT, "RESET": h_RESET, "RETURN": h_RETURN}

def delta(st, sym):
    if st in (ACC, REJ): return (st, sym, 0)
    return HANDLERS[st[0]](st[1:], sym)

def build_states():
    states = [("START",), ("RESET",), ("RETURN",), ACC, REJ]
    for v in (0, 1):
        for nm in ("FINDSEP", "ROWS", "ROWMARK", "FINDV0", "FINDVMEND", "BTLEFT", "BTAT"):
            states.append((nm, v))
        for s in (0, 1):
            for nm in ("READX", "NEXTC", "FINDVM", "MARKNEXTV"):
                states.append((nm, v, s))
            for x in (0, 1):
                states.append(("GOC", v, s, x))
    return states

if __name__ == "__main__":
    states = build_states()
    table = {}
    for st in states:
        for sym in ALPHABET:
            r = delta(st, sym)
            if r is not None: table[(st, sym)] = r
    print(f"states: {len(states)}, symbols: {len(ALPHABET)}, transitions: {len(table)}")
    buf = io.StringIO(newline="")
    w = csv.writer(buf, lineterminator="\r\n")
    w.writerow(["state", "read", "next_state", "write", "move"])
    for (st, sym), (st2, sym2, mv) in sorted(table.items(), key=lambda kv: (sname(kv[0][0]), yname(kv[0][1]))):
        w.writerow([sname(st), yname(sym), sname(st2), yname(sym2), mv])
    out = buf.getvalue().encode()
    filed = open("tqbf_machine_table.csv", "rb").read()
    print("generated bytes:", len(out), "filed bytes:", len(filed))
    print("BYTE-IDENTICAL" if out == filed else "DIFFERS")
    if out != filed:
        import difflib
        a = filed.decode().splitlines(); b = out.decode().splitlines()
        for line in list(difflib.unified_diff(a, b, "filed", "generated", lineterm=""))[:40]:
            print(line)
    with open("tqbf_machine_table_s1.csv", "wb") as fh:
        fh.write(out)
