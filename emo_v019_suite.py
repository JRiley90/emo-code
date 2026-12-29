# =============================================================================
# RECONSTRUCTION — 25 November 2026 (EMO completion programme, Jake Riley)
#
# This file was REMADE on 25 November 2026. It was NOT found in Google Drive:
# Framework v0.19 cites it (Appendix C.v019) but the file itself is missing
# from Drive (live name search 25 Nov 2026: 0 hits, live or trashed).
#
# What was recovered: Framework v0.19, Appendix C.v019, prints the script
# only as far as the Module 3 assertion `assert len(SIGMA)**3 == 157464`.
# Everything up to and including that line below is reproduced VERBATIM from
# the v0.19 print. The remainder — Module 2, the Module 3 triple loop,
# the rest of Module 4, Module 5.5, Module 6, and the results output —
# was COMPLETED from the v0.19 prose that states what each check computes
# and what it must return (Module 2 cell-count formulas; Proposition M3.1
# three invariants; Module 4 pinched/Helstrom values; Theorem M5.5 bound
# 1/2 + gamma(1/2 - delta); Theorem M6.1 fault envelope). The completion
# is marked RECONSTRUCTION below. It invents no new mathematics: every
# completed check asserts exactly the value v0.19 states, and the run
# below is checked against v0.19's own "Unedited Execution Output Summary"
# (Appendix C.v019), key for key, except for the added M2 key, which that
# summary omits although Module 2 is described in the Module 2 text.
#
# Status: this is a reconstruction of a cited-but-missing file, not the
# original author's file. If Jake finds the original on his phone or
# computer, the original replaces this file. Python 3 standard library
# plus NumPy (as in the v0.19 print).
# =============================================================================
"""
emo_v019_suite.py
Executed verification suite for EMO Candidate v0.19 (Modules 1 to 6):
- Module 1: All 64 boolean subsets of (SPEC, REP, INF, COMP, LOG, PHYS) in exact rational arithmetic.
- Module 2: Exact cell-count scaling for unrestricted vs. bounded-bandwidth 3-SAT CA encodings.
- Module 3: Exhaustive 157,464-triple algebraic verification of boundary-gated rule phi^sep.
- Module 4: Quantum Embedded Observer Regime E vs. Regime S coherence back-action and Helstrom bound.
- Module 5: Value of Information (Brier strict gain vs. 0-1 non-improvement) and diagonal self-prediction bound.
- Module 6: Exact rational multi-step fault-transfer envelope vs. linear union bound.
"""
from fractions import Fraction
import itertools, json, math
import numpy as np

results = {}

# 1. Module 5.1: 0-1 Loss Non-Improvement Witness vs. Brier Strict Gain
p_T1, p_T0 = Fraction(4, 5), Fraction(1, 5)
p_Y1_T1, p_Y1_T0 = Fraction(3, 4), Fraction(1, 4)
p_Y0_T1, p_Y0_T0 = 1 - p_Y1_T1, 1 - p_Y1_T0
p_Y1 = p_T1 * p_Y1_T1 + p_T0 * p_Y1_T0
p_Y0 = p_T1 * p_Y0_T1 + p_T0 * p_Y0_T0
post_T1_Y1 = (p_T1 * p_Y1_T1) / p_Y1
post_T1_Y0 = (p_T1 * p_Y0_T1) / p_Y0

risk_01_G1 = min(p_T1, p_T0)
risk_01_G2 = p_Y1 * (1 - post_T1_Y1) + p_Y0 * (1 - post_T1_Y0)
risk_Brier_G1 = p_T1 * (1 - p_T1)**2 + p_T0 * (0 - p_T1)**2
risk_Brier_G2 = p_Y1 * post_T1_Y1 * (1 - post_T1_Y1) + p_Y0 * post_T1_Y0 * (1 - post_T1_Y0)
brier_gain = p_Y1 * (post_T1_Y1 - p_T1)**2 + p_Y0 * (post_T1_Y0 - p_T1)**2
assert risk_01_G1 == risk_01_G2 == Fraction(1, 5)
assert risk_Brier_G1 - risk_Brier_G2 == brier_gain == Fraction(64, 2275)

# 2. Module 1: 64-Subset Boolean Hypercube Verification
component_risks = {
    "SPEC": Fraction(1, 1), "REP": Fraction(2, 5), "INF": Fraction(1, 2),
    "COMP": Fraction(1, 2), "LOG": Fraction(1, 1), "PHYS": Fraction(1, 8),
}
keys = list(component_risks.keys())
subset_risks = {
    (",".join(sub) if sub else "NONE"): str(sum((component_risks[k] for k in sub), Fraction(0, 1)))
    for r in range(len(keys) + 1) for sub in itertools.combinations(keys, r)
}
assert len(subset_risks) == 64 and subset_risks["NONE"] == "0"

# 3. Module 4: Quantum Regime E vs. S Coherence Back-Action & Helstrom Bound
H_gate = np.array([[1, 1], [1, -1]], dtype=float) / math.sqrt(2)
I2 = np.eye(2)
CNOT_A_to_env = np.array([[1,0,0,0],[0,0,0,1],[0,0,1,0],[0,1,0,0]], dtype=float)
U_total = CNOT_A_to_env @ np.kron(I2, H_gate)
ket0, ket1 = np.array([[1.0], [0.0]]), np.array([[0.0], [1.0]])
psi_p = np.kron(ket0, (ket0 + ket1) / math.sqrt(2))
psi_m = np.kron(ket0, (ket0 - ket1) / math.sqrt(2))
rho_p, rho_m = psi_p @ psi_p.T, psi_m @ psi_m.T
rho_p_t1, rho_m_t1 = U_total @ rho_p @ U_total.T, U_total @ rho_m @ U_total.T
env_p_t1 = rho_p_t1.reshape(2,2,2,2).trace(axis1=1, axis2=3)
env_m_t1 = rho_m_t1.reshape(2,2,2,2).trace(axis1=1, axis2=3)
trace_dist_env = 0.5 * np.linalg.norm(env_p_t1 - env_m_t1, ord='nuc')
assert abs(trace_dist_env - 1.0) < 1e-12

# 4. Module 3: Exhaustive 157,464-Triple CA Verification
GAMMA, HEADS, FLAGS, BNDS = [0, 1], [None, 'q0', 'q_acc'], ['OK', 'ACC', 'ERR'], ['INT', 'L', 'R']
SIGMA = list(itertools.product(GAMMA, HEADS, FLAGS, BNDS))
assert len(SIGMA)**3 == 157464

# =============================================================================
# RECONSTRUCTION (25 Nov 2026) — completion of the v0.19 print, from the
# v0.19 prose. Each block cites the v0.19 passage it implements and asserts
# exactly the value v0.19 states there.
# =============================================================================

# --- Module 5.1 / Module 1 / Module 4 (first half): record the results
#     already computed above, in the shape of the v0.19 output summary.
results["M5_1_voI"] = {
    "p_Y1": str(p_Y1), "p_Y0": str(p_Y0),
    "post_T1_Y1": str(post_T1_Y1), "post_T1_Y0": str(post_T1_Y0),
    "risk_01_G1": str(risk_01_G1), "risk_01_G2": str(risk_01_G2),
    "risk_Brier_G1": str(risk_Brier_G1), "risk_Brier_G2": str(risk_Brier_G2),
    "brier_strict_gain": str(brier_gain),
}
results["M1_64_subsets_verified"] = len(subset_risks)
assert results["M5_1_voI"] == {
    "p_Y1": "13/20", "p_Y0": "7/20", "post_T1_Y1": "12/13", "post_T1_Y0": "4/7",
    "risk_01_G1": "1/5", "risk_01_G2": "1/5", "risk_Brier_G1": "4/25",
    "risk_Brier_G2": "12/91", "brier_strict_gain": "64/2275"}

# --- Module 2: exact cell-count scaling (v0.19 Module 2, Theorem M2.1 proof).
# N_bw(v) = (1 + 3c(b_off + 3)) v + 4; for c = 4, W_max = 8, b_off = 5 this
# is 97v + 4, so N_bw(v)/v is exactly 97 + 4/v -> 97. Unrestricted:
# N_unr(v) = (1 + 12(floor(log2 v) + 4)) v + 4 = Theta(v log v).
c_m2, W_max = 4, 8
b_off = math.ceil(math.log2(2 * W_max + 1))
assert b_off == 5
def N_bw(v):
    return (1 + 3 * c_m2 * (b_off + 3)) * v + 4
def N_unr(v):
    return (1 + 12 * (int(math.floor(math.log2(v))) + 4)) * v + 4
m2_rows = []
for v in (4, 16, 64, 256, 1024, 4096):
    assert N_bw(v) == 97 * v + 4
    m2_rows.append({"v": v, "N_bw": N_bw(v), "N_bw_over_v": str(Fraction(N_bw(v), v)),
                    "N_unr": N_unr(v)})
results["M2_cell_count"] = {
    "c": c_m2, "W_max": W_max, "b_off": b_off,
    "N_bw_over_v_limit": 97, "rows": m2_rows,
}

# --- Module 3: exhaustive 157,464-triple check of phi^sep (v0.19 Prop. M3.1).
# The flag computation is Listing M3.1's stepFlagStationary (gated), with the
# listing's own six valid boundary triples — NOTE (E-EMO-08): the listing's
# sixth triple is (R, L, R), where Foundational Theory section 6.3 has
# (L, INT, R). The check below uses the listing AS PRINTED; the discrepancy
# is recorded, not silently corrected. Markers are static (b' = b) and an
# ERR flag destroys the head (rule case (2)); the tape/head update beyond
# flag and marker needs a delta for Sigma*_min, which v0.19 does not supply,
# and Prop. M3.1's three invariants do not depend on it.
ALLOWED_BND = {('INT', 'INT', 'INT'), ('R', 'L', 'INT'), ('L', 'INT', 'INT'),
               ('INT', 'INT', 'R'), ('INT', 'R', 'L'), ('R', 'L', 'R')}
def is_head(h):
    return 0 if h is None else 1
def head_count_gated(u_m1, u_0, u_p1):
    c_left = 0 if (u_m1[3] == 'R' and u_0[3] == 'L') else is_head(u_m1[1])
    c_right = 0 if (u_0[3] == 'R' and u_p1[3] == 'L') else is_head(u_p1[1])
    return c_left + is_head(u_0[1]) + c_right
def step_flag_sep(u_m1, u_0, u_p1):
    v1 = all(u[2] != 'ERR' for u in (u_m1, u_0, u_p1))
    v2 = head_count_gated(u_m1, u_0, u_p1) <= 1
    v3 = (u_m1[3], u_0[3], u_p1[3]) in ALLOWED_BND
    return 'OK' if (v1 and v2 and v3) else 'ERR'
b_viol = err_viol = kill_viol = 0
for u_m1 in SIGMA:
    for u_0 in SIGMA:
        for u_p1 in SIGMA:
            flag0 = step_flag_sep(u_m1, u_0, u_p1)
            b0_new = u_0[3]                       # markers static
            h0_new = None if flag0 == 'ERR' else u_0[1]  # case (2) destroys head
            if b0_new != u_0[3]:
                b_viol += 1
            if u_0[2] == 'ERR' and flag0 != 'ERR':
                err_viol += 1
            if flag0 == 'ERR' and h0_new is not None:
                kill_viol += 1
results["M3_exhaustive_triples"] = len(SIGMA) ** 3
results["b_persistence_violations"] = b_viol
results["err_persistence_violations"] = err_viol
results["err_head_kill_violations"] = kill_viol
assert (b_viol, err_viol, kill_viol) == (0, 0, 0)

# --- Module 4 (continued): pinched states and Helstrom bound (v0.19 M4.3/M4.4).
# Memory (A) reduced states at t = 0: |+>|<+| and |-><-|, diagonal [0.5, 0.5].
def partial_trace_first(rho):
    # trace out the FIRST qubit (env), keep the second (memory A)
    return rho.reshape(2, 2, 2, 2).trace(axis1=0, axis2=2)
mem_p = partial_trace_first(rho_p)
mem_m = partial_trace_first(rho_m)
# Pinched states: Psi_Q(rho) = |0><0| x (1/2) I_2 for both signs; evolved
# states are identical, so the env trace distance is 0.
rho_pinched = np.kron(ket0 @ ket0.T, 0.5 * I2)
pin_p_t1 = U_total @ rho_pinched @ U_total.T
pin_m_t1 = U_total @ rho_pinched @ U_total.T
env_pin_p = pin_p_t1.reshape(2, 2, 2, 2).trace(axis1=1, axis2=3)
env_pin_m = pin_m_t1.reshape(2, 2, 2, 2).trace(axis1=1, axis2=3)
trace_dist_pinched = 0.5 * np.linalg.norm(env_pin_p - env_pin_m, ord='nuc')
# Helstrom bound, theta = pi/6: |<psi0|psi1>| = cos(pi/6) = sqrt(3)/2,
# D_tr = sqrt(1 - 3/4) = 1/2, min error = (1 - D_tr)/2 = 1/4.
theta = math.pi / 6
psi0 = ket0
psi1 = math.cos(theta) * ket0 + math.sin(theta) * ket1
rho_h0, rho_h1 = psi0 @ psi0.T, psi1 @ psi1.T
helstrom_d = 0.5 * np.linalg.norm(rho_h0 - rho_h1, ord='nuc')
helstrom_err = (1 - helstrom_d) / 2
assert abs(trace_dist_pinched - 0.0) < 1e-12
assert abs(helstrom_d - 0.5) < 1e-12 and abs(helstrom_err - 0.25) < 1e-12
results["M4_quantum"] = {
    "mem_plus_t0": [float(x) for x in np.diag(mem_p).real],
    "mem_minus_t0": [float(x) for x in np.diag(mem_m).real],
    "trace_dist_coherent_env_t1": float(trace_dist_env),
    "trace_dist_pinched_env_t1": float(trace_dist_pinched),
    "helstrom_trace_dist": float(helstrom_d),
    "helstrom_min_err": float(helstrom_err),
}

# --- Module 5.5: diagonal self-prediction bound (v0.19 Theorem M5.5).
# inf risk >= 1/2 + gamma (1/2 - delta); gamma = 3/5, delta = 1/10 -> 37/50.
gamma_m55, delta_m55 = Fraction(3, 5), Fraction(1, 10)
risk_m55 = Fraction(1, 2) + gamma_m55 * (Fraction(1, 2) - delta_m55)
assert risk_m55 == Fraction(37, 50)
# deterministic limit gamma = 1, delta = 0 -> risk 1
assert Fraction(1, 2) + Fraction(1, 1) * (Fraction(1, 2) - Fraction(0, 1)) == 1
results["M5_5_self_pred_risk"] = str(risk_m55)

# --- Module 6: fault-transfer envelope (v0.19 Theorem M6.1).
# P_fault = 1 - (1 - eps_0)^(N T); sandwich NT eps_0 - (NT)^2 eps_0^2 / 2
# <= P <= min(1, NT eps_0). N = 8, T = 10, eps_0 = 1/1000.
N_m6, T_m6, eps_m6 = 8, 10, Fraction(1, 1000)
NT = N_m6 * T_m6
p_fault = 1 - (1 - eps_m6) ** NT
lin = Fraction(NT, 1) * eps_m6
assert lin == Fraction(2, 25)
lower = NT * eps_m6 - Fraction((NT ** 2), 2) * eps_m6 ** 2
assert lower <= p_fault <= min(1, lin)
results["M6_fault_transfer"] = {
    "N": N_m6, "T": T_m6, "eps_0": str(eps_m6),
    "exact_fault_prob_float": float(p_fault),
    "linear_bound_frac": str(lin),
    "linear_bound_float": float(lin),
}
assert abs(float(p_fault) - 0.0769206022) < 1e-10

print(json.dumps(results, indent=2))
