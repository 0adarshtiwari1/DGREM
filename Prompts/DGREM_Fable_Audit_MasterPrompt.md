# DGREM Engine — FABLE Forensic Audit (Master Prompt)

## Mission
Do a **full physics-and-Mathematica correctness audit of the DGREM engine**, the same way the KV engine
was audited (`KERR-VAIDYA/.../KerrVaidya_Fable5_Audit_Report.md` is the template for shape and rigor).
Output **one report that Opus can act on directly** to fix issues. **Physics is FROZEN: FLAG every defect
with an exact location + a proposed *unapplied* fix; change nothing.** The most likely culprits are stated
up front: **index gymnastics (raise/lower/contract, slot order, transpose)** and the **hatted (orthonormal
tetrad frame) vs unhatted (coordinate frame) distinction.** Hunt those first and hardest.

## EFFICIENCY MANDATE (Fable credits are scarce — obey strictly)
- **Read each file at most once.** Hold everything in working memory. Do not re-open files.
- **Use the built-in oracle instead of re-deriving from scratch.** The Mathematica engine and the Python
  `DGREM.py` SymPy engine are **two independent implementations of the same formalism**. Their agreement on
  the same spacetime is the cheapest, strongest correctness test. **Diff their outputs first**; only
  re-derive a quantity from scratch where the two engines DISAGREE or a convention is genuinely ambiguous.
- **Reuse, don't rebuild.** Run the *existing* `.wl` smoketests/suites as-is; do not write new framework
  code or a new engine.
- **Batch tool calls.** One `python3` script for all SymPy checks; one `wolframscript` invocation per suite;
  one `rg` pass for all index/frame scans. Prefer Terminal MCP over interactive back-and-forth.
- **One-pass report.** Produce the final report in a single structured write; do not iterate drafts.
- **Skip:** every `.nb` file, the `Notebooks/` folder, the `Generated/` folder, and remediation of any kind.

## What to read (Filesystem MCP; ONE pass, in this order)
1. **`DGREM/Documentation/` — FULLY**, but lead with the convention-defining docs:
   `DGREM_Mathematical_Definitions.md` (+ `_v1.0`), `DGREM_Architecture.md`, `DGREM_Reference_Description.md`,
   `DGREM_mathematica_v_python.md`, `DGREM_Mathematical_Audit.md`, `DGREM_Hodge_Orientation_Proof.md`,
   `DGREM_Paper_Reconciliation_Report.md`, `DGREM_Geometric_vs_Constitutive_Consistency_Audit.md`,
   `DGREM_SourceSector_*_Audit.md`; skim the Phase reports for known-issue history.
2. **`DGREM/Documentation/Papers/*.pdf` (+ any session-attached papers)** — `2022 PRD Olivares et al.pdf`
   and `2025 PRL Boyeneni et al.pdf`. **These papers are the ground truth for the formalism**, especially
   the *hatted* charge/current definitions (the code has a `calculate_PRL_charges_and_currents` — reconcile
   it against the PRL).
3. **`DGREM/Mathematica/` — FULLY** (all 16 `.wl`): `DGREMCore, DGREMMetric, DGREMTetrad, DGREMFoliation,
   DGREMSpinConnection, DGREMFieldStrength, DGREMFields, DGREMConstitutive, DGREMCharges, DGREMConstraints,
   DGREMMaxwellSystem, DGREMGeometry, DGREMMatter, DGREMNesterWitten, DGREMSparling, DGREMExplore`.
4. **`DGREM/PythonReference/DGREM.py` — FULLY** (the independent SymPy engine: metric presets,
   `calculate_automated_fields`, `constitutive_relations`, `calculate_charges_and_currents`,
   `calculate_PRL_charges_and_currents`, `contract_alpha`, tetrad projection, `E/B/D/H_hat`, `rho/s/q/j_hat`).
5. **`DGREM/Tests/` — ONLY the `.wl` files** (`DGREMExplore_SmokeTest.wl`, `DGREM_Phase1to4_FullSuite.wl`,
   and any other `.wl`), for cross-referencing expected values and oracle numbers. **Ignore all `.nb`.**

## Focus checklist (the stated culprits — audit these first)
- **Indices (every occurrence):** raise/lower with the right metric (g vs η vs tetrad); contraction slot
  order; transpose conventions in matrix products; symmetry/antisymmetry of the objects that should have it
  (F_{μν} antisymmetric, stress symmetric); index balance in every defining equation vs the papers.
- **Hatted vs unhatted (the crux):** the tetrad projection (e.g. `E_hat[a,i_hat] = Σ E_Results[a][μ]
  A[i_hat,μ]`) — is the **frame index on the correct slot**, and is the tetrad `A` the right one (frame↔
  coordinate, up vs down)? Are hatted (orthonormal) and unhatted (coordinate) objects **never silently
  mixed**? Which frame carries the Levi-Civita symbol (flat `η`-normalized `ε_hat` vs `√-g` coordinate ε)?
  Do quantities that should be **frame scalars/invariants** come out tetrad-independent?
- **Constitutive relations** (D,H from E,B — the ε,μ "medium"): sign, trace term, and the Levi-Civita cross
  term, checked against the definitions doc and the papers.
- **Charges & currents — the two definitions:** reconcile `calculate_charges_and_currents` vs
  `calculate_PRL_charges_and_currents` (the `√γ` / `sqrt_gamma` weighting). Which matches the 2025 PRL? Are
  both internally consistent, or is one a superseded convention? (`ρ_hat`, `q_hat`, `s_hat`, `j_hat`.)
- **Nester–Witten & Sparling forms:** index structure, Hodge duals, and **orientation/sign** (cross-check
  `DGREM_Hodge_Orientation_Proof.md`).
- **Maxwell system / constraints:** does the engine reproduce the intended source structure (spacetime
  charge/current), and are the DGREM constraints (`DGREMConstraints`) satisfied on the test spacetimes?

## Method (independent verification — cheapest first)
1. **Mathematica ⟷ Python diff (PRIMARY oracle).** Via Terminal MCP, run both engines on the SAME 3–4
   spacetimes — **Schwarzschild, Kerr, Reissner–Nordström, one regular BH (Hayward or Bardeen)** — and diff
   `E, B, D, H, ρ, q, s, j` (hatted). Any mismatch **localizes a bug fast**. **Agreement is necessary, not
   sufficient** — the two engines can share the *same* convention bug — so for the load-bearing quantities
   (charges/currents, constitutive D/H, the Levi-Civita frame, the hatted projection) ALSO anchor the agreed
   value to the paper equation or a known limit (item 2).
2. **Targeted SymPy from-scratch** — ONLY where (1) disagrees or a convention is ambiguous: e.g. the
   gravito-electric `E` from the connection for Schwarzschild (should track the tidal/Weyl electric part,
   ~M/r³), the constitutive `D` from `E`, and the `√γ` charge weighting. One batched `python3` script.
3. **Physics completeness (run the plethora).** Via Terminal MCP `wolframscript`, run
   `DGREMExplore_SmokeTest.wl` and `DGREM_Phase1to4_FullSuite.wl`; **report ACTUAL pass/fail counts.** Then
   sanity-anchor against known physics: flat/Minkowski ⇒ all fields 0; Schwarzschild ⇒ B=0, E≠0; Kerr ⇒ B≠0
   (rotation/frame-dragging); RN ⇒ genuine EM charge appears; regular BH ⇒ core-finite behavior. State
   plainly **whether the engine is physically complete** (every intended DGREM quantity defined, consistent,
   and reproducing known limits) or where it is not.
4. **Frame-invariance spot check:** confirm any quantity claimed to be an invariant is tetrad-independent
   (rotate the tetrad numerically at one point; the scalar must not change).

### Self-adjudication of every discrepancy (cheap AND fully accurate — do NOT just flag "they differ")
Whenever a check disagrees (Mathematica ≠ Python, or an engine ≠ paper/known limit), **resolve it yourself
with ONE decisive tie-breaker** so the report says *which side is wrong and why* — not merely *that they
differ*. Keep it bounded and batched:
- **Tie-breaker source, cheapest-first:** (a) compute the quantity **directly from the metric via the paper's
  defining equation** in SymPy (the neutral third implementation); (b) if ambiguous, evaluate at a
  **deterministic exact rational point** (e.g. M=2, a=1, r=7, θ=π/3) — exact algebra, so a zero is exact, not
  numeric-fuzzy; (c) fall back to a **known-physics anchor** (flat⇒0, Schwarzschild E∼M/r³, Kerr B from spin,
  RN EM charge). Whichever engine the neutral third source matches is CORRECT; the other carries the defect.
- **Bounded loop:** at most **one tie-breaker attempt per discrepancy**, and **batch all discrepancies into a
  single `python3` adjudication script** (one Terminal call). If one attempt cannot decide, record the
  discrepancy as **`UNRESOLVED — for Opus`** with both candidate expressions and the exact point tried — do
  **not** iterate further (credit discipline).
- **Trace to the line:** once the wrong engine is identified, locate the exact offending expression
  (`rg` the operation) and state the minimal edit that would make it match the neutral third source.
Every DEFECT in the report is thus **self-adjudicated**: attributed to a specific engine + line, justified by
an independent third computation, with the corrected form already worked out for Opus.

## Output — a single report Opus can act on
Write **`DGREM/Documentation/DGREM_Fable_Audit_Report.md`**, same shape as the KV Fable-5 report:
- **Overall verdict** (physics defect found? Y/N) + one-paragraph summary.
- **Per-area tables** (Core/indices · tetrad & hatted-unhatted · field strength · constitutive · charges &
  currents · Nester–Witten/Sparling · constraints/Maxwell · metrics · tests): each row *Item · Source/Expected
  (paper §/eq or definitions doc) · Computed (independent cross-check) · Residual · Status (PASS / DEFECT /
  FLAG)*. Every PASS must cite the cross-check that produced it.
- **Consolidated defect ledger** — `D1, D2, …` (defects) and `F1, F2, …` (flags/preconditions): each with
**exact file + line**, the **precise issue** (state clearly if it is an index or hatted/unhatted error),
the **paper/definition it violates**, **which engine is wrong and the neutral third-source residual that
proves it** (the self-adjudication result — or `UNRESOLVED — for Opus` with both candidates if one
   tie-breaker could not decide), and a **proposed UNAPPLIED fix** worked out so Opus can apply it directly.
   Include a recommended **resolution order** for Opus.
- **Cross-check inventory:** what proves what (which Mathematica↔Python diffs, which SymPy scripts, which
  suite runs with actual counts).
- **GATE:** nothing was changed; all defects await Opus. Distinguish structural (Mathematica) bugs from
  physics-convention (paper-reconciliation) issues, and flag the index / hatted-unhatted findings most
  prominently — they are the expected root causes.

## Tooling
- **Filesystem MCP** for all reads/writes. **Terminal MCP** for: `python3` (SymPy + running `DGREM.py`),
  `wolframscript -file …` (running the `.wl` smoketests/suites; report real output), and `rg` (index/frame/
  leak scans). No live kernel is assumed — drive Mathematica via `wolframscript`.
- Keep it to **one batched call per tool per purpose.** Do not remediate. Do not touch `.nb`/`Notebooks/`.
