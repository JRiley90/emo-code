# emo-code

EMO Python scripts, one Lean file, and the scripts from `emo_verification_package.zip` (in `verification_package/`, Python and JavaScript).

**Status: UNVERIFIED.** `EMO_Stage1_and_CA.lean` is a reconstruction (its Drive title says "RECONSTRUCTION 25 Nov 2026"), so it is marked UNVERIFIED. The files `emo_sat_literal_machine_s2.py`, `emo_tqbf_machine_s1.py` and `emo_v019_suite.py` also carry "RECONSTRUCTION" in their Drive titles. Nothing here was run or compiled in this job. `py_compile` was run on the .py files as a syntax check only, which is not verification.

Notes:
- `verification_package/scripts/emo_sat_literal_machine.py` and `emo_tqbf_machine.py` are byte-identical to the top-level copies.
- `verification_package/scripts/emo_exact.py` differs from the top-level `emo_exact.py`. Its hard-coded `/tmp/...` path was changed on 29 Dec 2026 to `emo_resource.py` in the same folder (see CHANGES.md).
- Top-level `emo_exact.py` now reads `emo_resource.py` from `verification_package/scripts/` by a relative path (changed 29 Dec 2026, see CHANGES.md).
- The package's outputs, results register and CSV tables were not copied; only the scripts were.

## Files

| File | Language | Purpose | Dependencies (imports) |
|---|---|---|---|
| EMO_Stage1_and_CA.lean | Lean 4 | EMO Stage 1 and cellular automaton Lean source. The file header says it is a reconstruction made on 25 Nov 2026 from Framework Development v0.19, Listing M3.1. | none imported (no import line in the file) |
| emo_exact.py | Python | Reuses the model and decoder code from emo_resource.py (read from verification_package/scripts/) and prints exact belief-loss and decision-disagreement values (from the code; no docstring). | standard library only |
| emo_sat_literal_machine.py | Python | Explicit deterministic Turing machine M_SAT that decides CNF satisfiability from a LITERAL-LIST encoding of size Theta((n+m) log n), its table, exhaustive and random verification, and its embedding in the radius-1 CA rul | standard library only |
| emo_sat_literal_machine_s2.py | Python | Independent re-implementation of the M_SAT transition table, written from the S2 specification prose (sections 1-3) only — 25 Nov 2026. | standard library only |
| emo_tqbf_machine.py | Python | Explicit deterministic Turing machine M_* for TQBF, its transition table, exhaustive verification, and embedding in the radius-1 CA rule. | standard library only |
| emo_tqbf_machine_s1.py | Python | Independent M* generator, written from the S1 specification (sections 1-3 of s1_spec.md) only. | standard library only |
| emo_v019_suite.py | Python | emo_v019_suite.py Executed verification suite for EMO Candidate v0.19 (Modules 1 to 6): - Module 1: All 64 boolean subsets of (SPEC, REP, INF, COMP, LOG, PHYS) in exact rational arithmetic. | numpy |
| verification_package/scripts_js/indep_moore.js | JavaScript | Independent JavaScript check of the hypotheses of Theorem J.1, by a route different from emo_s303b_*.py. | none beyond Node.js |
| verification_package/scripts_js/indep_tqbf_table.js | JavaScript | Independent JavaScript test of the data file tqbf_machine_table.csv, with a fresh table-driven interpreter and a fresh QBF evaluator. | Node.js built-ins only |
| verification_package/scripts_js/indep_waves.js | JavaScript | Independent JavaScript re-implementation of the signal-wave rule phi+ of Appendix J.2. | none beyond Node.js |
| verification_package/scripts_js/indep_witness.js | JavaScript | Independent JavaScript re-implementation of the Stage 8 witness W1 by integer min-cost flow. | none beyond Node.js |
| verification_package/scripts/emo_additions.py | Python | Additions: (L2c) CTMC generator intertwining, (L3c) set-valued compatibility, (002a) regime E/S, (S7-03) barrier scaling. | numpy, scipy |
| verification_package/scripts/emo_audit_check.py | Python | Audit CE-S1-01 and valid-chain checks with exact rationals (from printed headings; no docstring). The package README lists it as "REP witness fractions (valid and altered chains)". | standard library only |
| verification_package/scripts/emo_bounds_check.py | Python | Exact check of the best accuracy of any adaptive decision tree of depth d over n uniform bits, target = parity (from code comment; no docstring). | standard library only |
| verification_package/scripts/emo_ca_full.py | Python | Full radius-1 CA rule simulating a TM on a ring with boundary markers, ERR trap and ACC latch. | standard library only |
| verification_package/scripts/emo_ca_global.py | Python | EMO-S3-04g: head-count soundness by signal waves, and the covering obstruction. | standard library only |
| verification_package/scripts/emo_credal_check.py | Python | EMO-S8-02 (imprecise kernels): numerical check of Theorem 11.4 (Lipschitz propagation for credal / upper-expectation kernels). | numpy, scipy |
| verification_package/scripts/emo_ct.py | Python | Coherence tests CT-1 onwards on finite chains, with exact rationals (from code comments; no docstring). | standard library only |
| verification_package/scripts/emo_ctimm_check.py | Python | EMO-S8-02 continuous time (Theorem J.6): imprecise continuous-time chain on a finite metric space. | numpy, scipy |
| verification_package/scripts/emo_exact.py | Python | Same design as emo-code/emo_exact.py; reads emo_resource.py from its own folder (path made relative on 29 Dec 2026; originally a hard-coded /tmp path) (from the code; no docstring). | standard library only |
| verification_package/scripts/emo_extra.py | Python | Compares a recursive filter with a brute-force joint posterior by full enumeration (from code comments; no docstring). | standard library only |
| verification_package/scripts/emo_joint_bound.py | Python | S8-01 corrected: exact-rational check of the three-layer risk bound on joint (state, memory) laws. | standard library only |
| verification_package/scripts/emo_noise_extension.py | Python | (C) noisy lattice contraction, (D-ext) affine pieces of the Moore-type embedding, (E) Le Cam / output-budget bounds. | numpy, scipy |
| verification_package/scripts/emo_partIV_check.py | Python | Independent exact re-computation of the step-by-step workings (CT-1, CT-2/B.3, CT-3) printed in the v1.0 text, compared claim by claim with the numbers parsed from that text (path given as argv[1], optional), and generat | standard library only |
| verification_package/scripts/emo_pl_triangulation.py | Python | EMO-S3-03b: explicit piecewise-linear homeomorphism of the square with an exact certificate, for the seven (b,w) cases of emo_s303b_windows.py. | numpy, scipy |
| verification_package/scripts/emo_resource.py | Python | Resource experiment on the same HMM as CT-2, printing tables of L2 and decision disagreement (from code comments; no docstring). | standard library only |
| verification_package/scripts/emo_review_checks.py | Python | Review checks for the Master Directive items: A. | numpy, scipy |
| verification_package/scripts/emo_s303b_check.py | Python | EMO-S3-03b: geometric hypotheses of the connected-square extension, checked exactly for an explicit bijective generalized shift. | standard library only |
| verification_package/scripts/emo_s303b_general.py | Python | EMO-S3-03b, general statement: for MANY injective window maps, the depth-(p,q) rectangle pieces have pairwise disjoint domain and image rectangles inside the open square, with orientation-preserving affine branches (the  | standard library only |
| verification_package/scripts/emo_s303b_windows.py | Python | EMO-S3-03b, other window sizes and alphabets: exact check of the Moore-rectangle hypotheses of Theorem J.1 for bijective generalized shifts Phi = sigma^D o G on Gamma^Z with window positions {-(w-1),...,0}, alphabet size | standard library only |
| verification_package/scripts/emo_sat_literal_machine.py | Python | Explicit deterministic Turing machine M_SAT that decides CNF satisfiability from a LITERAL-LIST encoding of size Theta((n+m) log n), its table, exhaustive and random verification, and its embedding in the radius-1 CA rul | standard library only |
| verification_package/scripts/emo_stage3_check.py | Python | Generates random deterministic Turing machines (from code comment; no docstring). The package README lists it as "Turing machine versus generalized shift (4000 machines)". | standard library only |
| verification_package/scripts/emo_survival_check.py | Python | EMO-S8-02 survival bound for imprecise (credal) continuous-time chains on a finite space (Theorem N.3 of the manuscript). | standard library only |
| verification_package/scripts/emo_tqbf_machine.py | Python | Explicit deterministic Turing machine M_* for TQBF, its transition table, exhaustive verification, and embedding in the radius-1 CA rule. | standard library only |

Third-party Python packages imported: numpy, scipy.

See SOURCES.md for the Drive file ID of each file.
