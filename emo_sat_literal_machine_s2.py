#!/usr/bin/env python3
"""Independent re-implementation of the M_SAT transition table, written from
the S2 specification prose (sections 1-3) only — 25 Nov 2026.

RECONSTRUCTION — 25 November 2026. This generator was written from the S2
specification, not by copying the filed generator `emo_sat_literal_machine.py`.
Its code structure is deliberately different (a per-state handler dispatch
table over the section-3 rules, rather than the filed generator's if-chains),
so that agreement with the filed 999-row CSV is genuine evidence that the
specification determines the table. If the original S2 specification or
generator is found, the original governs.

Usage: python3 emo_sat_literal_machine_s2.py > sat_table_s2.csv
"""
import csv
import itertools
import sys

# ---- Section 1: state space (59 instances, parameterised as in S2-1) ----
def states():
    out = [("START",), ("AFTERHASH",), ("NEXTCL",), ("FAILLEFT",), ("INC",),
           ("ACC",), ("REJ",)]
    for neg in (0, 1):
        out += [("LITSTART", neg), ("LIT1", neg), ("TOFIRST", neg),
                ("NEXTBLK", neg), ("RETRY", neg), ("RETRY1", neg)]
        for eq in (0, 1):
            out += [("FINDA", neg, eq), ("SETB", neg, eq), ("ENDCMP", neg, eq)]
            for x in (0, 1):
                out += [("PEEK", neg, x, eq)]
                for more in (0, 1):
                    out += [("FINDB", neg, x, more, eq)]
    for t in (0, 1):
        out += [("TOLIT", t), ("SKIPLB", t)]
    return out

# ---- Section 1: tape alphabet (25 symbols) ----
def symbols():
    out = []
    for b, beta, f in itertools.product((0, 1), repeat=3):
        out.append(("B", b, beta, f))
    for v in (0, 1):
        out.append(("V", v))
    out += [("HASH",), ("CE",), ("END",)]
    for neg, d, sat in itertools.product((0, 1), repeat=3):
        out.append(("S", neg, d, sat))
    for b, a in itertools.product((0, 1), repeat=2):
        out.append(("L", b, a))
    return out

# ---- Name encodings (S2-6) ----
def sname(st):
    return st[0] + ("(" + ",".join(map(str, st[1:])) + ")" if len(st) > 1 else "")

def yname(s):
    if s[0] == "B":
        return "B[%d%s%s]" % (s[1], "b" if s[2] else "", "f" if s[3] else "")
    if s[0] == "V":
        return "V[%d]" % s[1]
    if s[0] == "HASH":
        return "#"
    if s[0] == "CE":
        return "|"
    if s[0] == "END":
        return "$"
    if s[0] == "S":
        return "S[%s%s%s]" % ("n" if s[1] else "p", "d" if s[2] else "", "s" if s[3] else "")
    if s[0] == "L":
        return "L[%d%s]" % (s[1], "a" if s[2] else "")
    raise ValueError(s)

# ---- Section 3: per-state rules.
# Each handler takes (state_params, symbol) and returns (next_state, write, move)
# or None for an undefined pair. ----

def h_START(p, s):
    if s == ("HASH",):
        return ("AFTERHASH",), s, 1
    return ("START",), s, 1

def h_AFTERHASH(p, s):
    if s == ("END",):
        return ("ACC",), s, 0
    if s == ("CE",):
        return ("FAILLEFT",), s, -1
    if s[0] == "S":
        return ("LITSTART", s[1]), ("S", s[1], 1, 0), 0
    return None

def h_LITSTART(p, s):
    (neg,) = p
    if s[0] == "S" and s[2] == 1:
        return ("LIT1", neg), s, 1
    return None

def h_LIT1(p, s):
    (neg,) = p
    if s[0] == "L":
        return ("TOFIRST", neg), ("L", s[1], 1), -1
    return None

def h_TOFIRST(p, s):
    (neg,) = p
    if s[0] == "B" and s[3] == 1:
        return ("FINDA", neg, 1), ("B", s[1], 1, 1), 1
    return ("TOFIRST", neg), s, -1

def h_FINDA(p, s):
    (neg, eq) = p
    if s[0] == "L" and s[2] == 1:
        return ("PEEK", neg, s[1], eq), ("L", s[1], 0), 1
    return ("FINDA", neg, eq), s, 1

def h_PEEK(p, s):
    (neg, x, eq) = p
    if s[0] == "L" and s[2] == 0:
        return ("FINDB", neg, x, 1, eq), ("L", s[1], 1), -1
    return ("FINDB", neg, x, 0, eq), s, -1

def h_FINDB(p, s):
    (neg, x, more, eq) = p
    if s[0] == "B" and s[2] == 1:
        eq2 = 1 if (eq == 1 and x == s[1]) else 0
        nxt = ("SETB", neg, eq2) if more == 1 else ("ENDCMP", neg, eq2)
        return nxt, ("B", s[1], 0, s[3]), 1
    return ("FINDB", neg, x, more, eq), s, -1

def h_SETB(p, s):
    (neg, eq) = p
    if s[0] == "B" and s[2] == 0:
        return ("FINDA", neg, eq), ("B", s[1], 1, s[3]), 1
    return None

def h_ENDCMP(p, s):
    (neg, eq) = p
    if s[0] == "V":
        if eq == 1:
            return ("TOLIT", s[1] ^ neg), s, 1
        return ("NEXTBLK", neg), s, 1
    return None

def h_NEXTBLK(p, s):
    (neg,) = p
    if s[0] == "B" and s[2] == 0:
        return ("RETRY", neg), ("B", s[1], 1, s[3]), 1
    if s == ("HASH",):
        return ("REJ",), s, 0
    return None

def h_RETRY(p, s):
    (neg,) = p
    if s[0] == "S" and s[2] == 1:
        return ("RETRY1", neg), s, 1
    return ("RETRY", neg), s, 1

def h_RETRY1(p, s):
    (neg,) = p
    if s[0] == "L" and s[2] == 0:
        return ("FINDA", neg, 1), ("L", s[1], 1), 0
    return None

def h_TOLIT(p, s):
    (t,) = p
    if s[0] == "S" and s[2] == 1:
        sat = 1 if (s[3] == 1 or t == 1) else 0
        return ("SKIPLB", sat), ("S", s[1], 0, 0), 1
    return ("TOLIT", t), s, 1

def h_SKIPLB(p, s):
    (sat,) = p
    if s[0] == "L":
        return ("SKIPLB", sat), s, 1
    if s[0] == "S" and s[2] == 0:
        return ("LITSTART", s[1]), ("S", s[1], 1, sat), 0
    if s == ("CE",):
        if sat == 1:
            return ("NEXTCL",), s, 1
        return ("FAILLEFT",), s, -1
    return None

def h_NEXTCL(p, s):
    if s == ("END",):
        return ("ACC",), s, 0
    if s == ("CE",):
        return ("FAILLEFT",), s, -1
    if s[0] == "S" and s[2] == 0:
        return ("LITSTART", s[1]), ("S", s[1], 1, 0), 0
    return None

def h_FAILLEFT(p, s):
    if s[0] == "B" and s[3] == 1:
        return ("INC",), s, 1
    return ("FAILLEFT",), s, -1

def h_INC(p, s):
    if s[0] == "B":
        return ("INC",), s, 1
    if s[0] == "V":
        if s[1] == 1:
            return ("INC",), ("V", 0), 1
        return ("START",), ("V", 1), 1
    if s == ("HASH",):
        return ("REJ",), s, 0
    return None

HANDLERS = {
    "START": h_START, "AFTERHASH": h_AFTERHASH, "LITSTART": h_LITSTART,
    "LIT1": h_LIT1, "TOFIRST": h_TOFIRST, "FINDA": h_FINDA, "PEEK": h_PEEK,
    "FINDB": h_FINDB, "SETB": h_SETB, "ENDCMP": h_ENDCMP, "NEXTBLK": h_NEXTBLK,
    "RETRY": h_RETRY, "RETRY1": h_RETRY1, "TOLIT": h_TOLIT, "SKIPLB": h_SKIPLB,
    "NEXTCL": h_NEXTCL, "FAILLEFT": h_FAILLEFT, "INC": h_INC,
}

def build_rows():
    rows = []
    for st in states():
        if st[0] in ("ACC", "REJ"):
            continue
        h = HANDLERS[st[0]]
        for s in symbols():
            r = h(st[1:], s)
            if r is None:
                continue
            nxt, w, mv = r
            rows.append((sname(st), yname(s), sname(nxt), yname(w), str(mv)))
    rows.sort()
    return rows

if __name__ == "__main__":
    rows = build_rows()
    w = csv.writer(sys.stdout, lineterminator="\r\n")
    w.writerow(["state", "read", "next_state", "write", "move"])
    w.writerows(rows)
    print("ROWS: %d" % len(rows), file=sys.stderr)
