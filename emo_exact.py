import os, sys
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verification_package", "scripts", "emo_resource.py")).read()
exec(src.split('def f(x)')[0])   # reuse model + decoder code, skip the printing section

rows = []
for r in (1, 2, 3, 4):
    for k in (None, 4, 2, 1):
        l, d = evaluate("full", r, k)
        rows.append(("full", r, "inf" if k is None else k, l, d))
for d_, r in (("win1", 1), ("win2", 1), ("win2", 2), ("win3", 1), ("win3", 2), ("win3", 3), ("noisy1", 1)):
    l, d = evaluate(d_, r, None)
    rows.append((d_, r, "inf", l, d))

print("design,read_r,output_k,belief_loss_exact,decision_disagreement_exact")
for d_, r, k, l, d in rows:
    print(f"{d_},{r},{k},{l},{d}")

print("--- checks ---")
dec = {(r, k): evaluate("full", r, k)[1] for r in (1, 2, 3, 4) for k in (None, 4, 2, 1)}
print("decision(k=4) == decision(k=inf) for r=1..4:", all(dec[(r, 4)] == dec[(r, None)] for r in (1, 2, 3, 4)))
print("decision(k=2) == decision(k=inf) for r=1..4:", all(dec[(r, 2)] == dec[(r, None)] for r in (1, 2, 3, 4)))
print("decision(k=1) values:", {str(dec[(r, 1)]) for r in (1, 2, 3, 4)})
fl = {(d_, r): (l, d) for d_, r, k, l, d in rows if k == "inf"}
print("win1 r1 == win2 r1 == win3 r1 == full r1:", fl[("win1", 1)] == fl[("win2", 1)] == fl[("win3", 1)] == fl[("full", 1)])
print("win2 r2 == win3 r2 == full r2:", fl[("win2", 2)] == fl[("win3", 2)] == fl[("full", 2)])
print("win3 r3 == full r3:", fl[("win3", 3)] == fl[("full", 3)])
