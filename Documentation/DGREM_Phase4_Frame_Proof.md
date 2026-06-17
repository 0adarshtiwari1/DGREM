# DGREM Phase 4 — Frame-Claim Proof (Annex to the Forensic Audit)

**Sole purpose.** Prove or disprove the single claim: *Phase 4 feeds tetrad-frame quantities into equations that O22 writes with coordinate-frame spatial slots.* For every variable in (77),(78),(83),(89),(90),(116),(117),(119),(120),(121): (1) exact O22 equation, (2) exact index structure, (3) coordinate or tetrad spatial slot, (4) exact O22 quotation, (5) exact v1.0 quotation, (6) exact stored frame in the DGREM object, (7) whether the implementation matches.

No fixes, no architecture, no future changes are discussed. This is an evidentiary proof only.

---

## A. Verbatim quotation bank

Quotes transcribed from the supplied PDFs and the frozen specification. Mathematical glyphs normalised (√γ, ϵ, ∂) from the PDF text layer; wording and index placement unaltered. Hat = tetrad slot; no hat = coordinate slot.

### A.1 O22 (Olivares et al., PRD 105, 124038, 2022) — exact equation text

- **Q-O22-76 (projections, p.11):** *"Defining as well the following projections of the components of the Sparling form and the energy-momentum tensor, `Pa ≔ nμ Tμa ; Si a ≔ γiμ Tμa` (76)"* — and for the Sparling form `ρa ≔ nμ tμa ; si a ≔ γiμ tμa`. The spatial index `i` is introduced by the spatial projector `γiμ` (a **coordinate** index).
- **Q-O22-77 (p.11):** *"`Ca ≔ ∂i √γ Dai − √γ (ρa + κPa) = 0` (77)"*.
- **Q-O22-78 (p.12):** *"`Fka ≔ ∂t √γ Dak − ∂i √γ (αεkij Haj + βi Dak − βk Dai) + √γ (jka + κJka) = 0` (78)"*.
- **Q-O22-79/80 (p.12):** `jka = α ska − βk ρa` (79); `Jka = α Ska − βk Pa` (80).
- **Q-O22-83 (p.12):** *"`∂t √−g Ca + ∂i √−g Fia = 0` (83)"*.
- **Q-O22-89 (p.12):** *"`∂t √γ ρa + ∂i √γ (αsia − βi ρa) = −κ √γ Qa` (89)"*.
- **Q-O22-90 (p.12):** *"`∂t √γ Pa + ∂i √γ (αSia − βi Pa) = √γ Qa` (90)"*.
- **Q-O22-114/115 (p.12):** `Eα̂μ ≔ Fα̂μν nν` (114); `Fα̂μν = nμ Eα̂ν − nν Eα̂μ − εμνλσ nλ Bα̂σ` (115).
- **Q-O22-116 (p.12):** *"`∂t Aîi − ∂i βî = −αEîi − εilk βl Bîk = −αEîi − √γ ϵilk βl Bîk` (116)"*.
- **Q-O22-117 (p.12):** *"`E0̂i = ∂i ln α ; √γ B0̂i = 0 ; √γ Bîk = ϵijk ∂i Aîj` (117)"*.
- **Q-O22-119 (p.12):** *"`∂i √γ Bα̂i = 0` (119)"*.
- **Q-O22-120 (p.12):** *"`∂t √γ Bα̂k + ∂i √γ (αϵijk Eα̂j − βi Bα̂k + βk Bα̂i) = 0` (120)"*.
- **Q-O22-121 (p.12):** *"`∂t √γ − ∂i √γ βi = (5/2) α √γ Dk̂k̂`"* (the coefficient is the O22 `5/2` typo; v1.0 corrects to `−1/2`; the **index structure** `Dk̂k̂` — a doubly-hatted tetrad trace — is the point here).
- **Q-O22-STATEVEC (p.12):** *"`...can list the elements of the state vector as U⃗ = {Ak̂i ; Dα̂i ; ρα̂ ; Pα̂}`, where the first 25 quantities determine the state of the gravitational field... Additionally, we need a set of relations to obtain the remaining quantities that appear in their evolution equations, namely Q⃗ = {√γ ; Eα̂i ; Bk̂i ; Hα̂i ; siα̂ ; Siα̂ ; Qα̂}"*. (Every spatial slot here — on `A,D,E,B,H,s,S` — is **unhatted**.)
- **Q-O22-CONSTIT (p.13):** *"`D0̂î = −ϵîĵk̂ Bĵk̂` (122); `Dk̂î = −½(Ek̂î + Eîk̂) + δk̂î El̂l̂` (123); `Hk̂î = −Bîk̂ + ½ δk̂î Bl̂l̂ − ϵk̂îl̂ E0̂l̂` (125); `Eĵk̂ = −Dk̂ĵ − ½ δĵk̂ Dl̂l̂ + ϵĵk̂l̂ H0̂l̂` (127)"*. (Every spatial slot here is **hatted**.)
- **Q-O22-VALIDFRAME (p.13, §VI F):** *"...forces us to solve the latter in order to know the transformation coefficients from the 'laboratory frame' to the tetrad frame where the constitutive relations (125) and (127) are valid."*

### A.2 v1.0 specification — exact text

- **Q-V1-§1.1 (index families):** *"Coordinate (spatial) | i,j,k,l,… (late Latin) | 1–3 | coordinate basis, spatial"*; *"Tetrad (spatial) | î,ĵ,k̂,… (hatted late Latin) | 1–3 | orthonormal frame, spatial."*
- **Q-V1-§5 (tetrad block):** *"the spatial sub-block A^{î}{}_i (3×3) is the DGREM 'vector-potential three-field' (î = field label, i = **coordinate** spatial component — see §12 frame note)."*
- **Q-V1-§9 (projections):** *"Projections — gravitational charge & current (O22 (76)): ρ_a ≡ n_μ t^μ_a, s^i_a ≡ γ^i_μ t^μ_a."*
- **Q-V1-§10-FRAME:** *"Frame note 【v1.0】. These relations hold in the **tetrad** frame (hatted spatial slots). Evolved/flux variables carry **coordinate** spatial slots; convert at this boundary via A^{î}{}_μ/A^μ{}_{î} (see §12). DGREM.py performs exactly this projection before applying the constitutive relations."*
- **Q-V1-§12-FRAME:** *"Frame of spatial slots (intentional, O22). Evolved/flux variables carry **coordinate** spatial slots (A^{k̂}{}_i, D^{α̂}{}_i, etc.) for flux-conservative form; the constitutive/algebraic relations §10 hold in the **tetrad** frame (hatted slots). Convert only at the constitutive boundary via the tetrad A^{î}{}_μ (DGREM.py does exactly this). Tag each field's spatial-slot frame in the type system."*
- **Q-V1-§12.1 (table, verbatim rows):** (116) `∂_t A^{î}{}_i − ∂_i β^{î} = −α E^{î}{}_i − √γ ϵ_{ilk} β^l B^{î k}`; (120) `∂_t √γ B^{α̂ k} + ∂_i √γ(α ϵ^{ijk} E^{α̂}{}_j − β^i B^{α̂ k} + β^k B^{α̂ i}) = 0`; (78) `∂_t √γ D^{α̂ k} − ∂_i √γ(α ϵ^{kij} H^{α̂}{}_j + β^i D^{α̂ k} − β^k D^{α̂ i}) = −√γ(j^k_{α̂} + κ J^k_{α̂})`; (89) `∂_t √γ ρ_{α̂} + ∂_i √γ j^i_{α̂} = −κ √γ Q_{α̂}`; (90) `∂_t √γ P_{α̂} + ∂_i √γ J^i_{α̂} = √γ Q_{α̂}`; (121) `∂_t √γ − ∂_i(√γ β^i) = −½ α √γ D^{k̂}{}_{k̂}`. (All field spatial slots **unhatted**; the (121) trace **doubly hatted**.)
- **Q-V1-§12.2 (table, verbatim rows):** (117a) `E^{0̂}{}_i = ∂_i ln α`; (117b) `√γ B^{0̂ i} = 0`; (117c) `√γ B^{â k} = ϵ^{ijk} ∂_i A^{â}{}_j`; (119) `∂_i √γ B^{α̂ i} = 0`; (77) `∂_i √γ D^{α̂ i} = √γ(ρ_{α̂} + κ P_{α̂})`. (All field spatial slots **unhatted**.)
- **Q-V1-§12.3 (constitutive):** `H^{k̂}{}_{î} = −B_{î}{}^{k̂} + ½ δ^{k̂}_{î} B^{l̂}{}_{l̂} − ϵ^{k̂}{}_{î l̂} E^{0̂}{}_{l̂}` (125); `E^{ĵ}{}_{k̂} = −D^{k̂}{}_{ĵ} + ½ δ^{ĵ}_{k̂} D^{l̂}{}_{l̂} + ϵ^{ĵ}{}_{k̂ l̂} H^{0̂}{}_{l̂}` (127). (All spatial slots **hatted**.)

### A.3 DGREM stored-frame tags (frozen objects) — exact source

- **DGREMFieldsObject** (`DGREMFields.wl`): usage *"\"E\", \"B\", \"D\", \"H\" (each 4x3, [field label α̂ (1..4), tetrad spatial slot î (1..3)])"* (lines 37–38); envelope `"Frame" -> <|"FieldLabel" -> "CollectionLabel(Tetrad)", "Spatial" -> "Tetrad"|>` (line 148); `DGREMFieldsInvariantCheck` asserts `"FrameConsistentOK" -> (Lookup[fields["Frame"], "Spatial", None] === "Tetrad")` (line 162).
- **DGREMConstitutiveObject** (`DGREMConstitutive.wl`): `toTetradFrame[xCoord_, aUp_] := xCoord . aUp` (line 82); `eHat = toTetradFrame[fieldStrength["E"], aUp]` (line 89); envelope `"Frame" -> <|... "Spatial" -> "Tetrad"|>` (line 136). (Forward leg coordinate→tetrad only.)
- **DGREMChargeCurrentObject** (`DGREMCharges.wl`): `fluxJ = Table[alpha s[[a,k]] - beta[[k]] rho[[a]], …]` (line 75); envelope `"Frame" -> <|... "Spatial" -> "Tetrad"|>` (line 85). `s` is taken from `sparling["S"]` (tetrad bilinear, (136)/(137)).
- **DGREMTetradObject** (`DGREMTetrad.wl`): `spatialBlock = aDown[[2;;4, 2;;4]]` (line 200); envelope `"Frame" -> <|"TetradSlot" -> "Tetrad", "CoordinateSlot" -> "Coordinate"|>` (line 219). Row = tetrad, column (lower spatial index) = coordinate.
- **DGREMFoliationObject** (`DGREMFoliation.wl`): `"Shift" -> shiftUp` (β^i) (line 89); envelope `"Frame" -> <|"NormalSlot" -> "Coordinate", "SpatialMetric" -> "Coordinate"|>` (line 96).

### A.4 Phase-4 implementation references — exact source

- (116): `src116 = Table[-alpha eF[[ih+1,i]] - sg Sum[eps3[[i,l,k]] beta[[l]] bF[[ih+1,k]], …], …]`; `DensityVar -> aBlock`, `Gradient -> betaHat` (`DGREMMaxwellSystem.wl` 116–118, 138).
- (120): `flux120 = Table[sg(alpha Sum[eps3[[i,j,k]] eF[[a,j]],…] - beta[[i]] bF[[a,k]] + beta[[k]] bF[[a,i]]), …]` (108–110).
- (78): `flux78 = Table[sg(alpha Sum[eps3[[k,i,j]] hF[[a,j]],…] + beta[[i]] dF[[a,k]] - beta[[k]] dF[[a,i]]), …]`; `src78 = Table[-sg(jCur[[a,k]] + $kappa jMat[[a,k]]), …]` (112–120).
- (89): `DensityVar -> sg rho`, `Flux -> sg jCur`, `Source -> -$kappa sg qExch` (147–149).
- (90): `pVec`, `jMat = 0`, `qExch` (150–152).
- (121): `Source -> -(1/2) alpha sg trD`, `trD = Sum[dF[[k+1,k]], {k,3}]` (95, 153–155).
- (77): `gaussE = Table[Sum[di[sg dF[[a,i]], i], {i,3}] - sg(rho[[a]] + $kappa pVec[[a]]), …]` (`DGREMConstraints.wl` 90–91).
- (119): `gaussM = Table[Sum[di[sg bF[[a,i]], i], {i,3}], …]` (93).
- (117a): `c117a = Table[eF[[1,i]] - di[Log[alpha], i], {i,3}]` (95).
- (117b): `c117b = Table[sg bF[[1,i]], {i,3}]` (97).
- (117c): `c117c = Table[sg bF[[ah+1,k]] - Sum[eps3[[i,j,k]] di[aBlock[[ah,j]], i], …], …]` (99–101).
- (83): `fAmpere` from stored (78) `DensityVar/Flux/Source`; `Table[dt[sdg cVec[[a]]] + Sum[di[sdg fAmpere[[a,i]], i], …], …]` (139–144).
- Frame conversion: **`tet["AUp"]` / `tet["ADown"]` appear nowhere** in either Phase-4 module (only `tet["SpatialBlock"]` and `foliation["Shift"]`).

---

## B. Master proof table (per variable)

Columns: **(1)** O22 eq · **(2)** index structure · **(3)** spatial slot required by O22 · **(4)** O22 quote · **(5)** v1.0 quote · **(6)** stored DGREM frame · **(7)** implementation matches?

| # | Variable | (1) O22 eq | (2) Index structure | (3) Required slot | (4) O22 | (5) v1.0 | (6) Stored frame | (7) Match? |
|---|---|---|---|---|---|---|---|---|
| 1 | `A^{î}{}_i` (vector potential) | 116, 117c | field-label î (hat) × lower spatial i (no hat) | **coordinate** (lower i) | Q-O22-116, Q-O22-117 (`Aîi`, `Aîj`) | Q-V1-§5 ("i = **coordinate** spatial component"), Q-V1-§12.1/§12.2 | `SpatialBlock`: [tetrad row, **coordinate** col] (A.3) | **YES** (column is coordinate) |
| 2 | `β^{î}` (=A^{î}{}_i β^i) | 116 | tetrad-projected shift (hat) | tetrad-projected (def.) | Q-O22-116 (`∂i βî`) | Q-V1-§12.1 | `betaHat = aBlock . beta` (A.4) | **YES** (legit contraction) |
| 3 | `β^i` (shift) | 116,120,78,89,90,121,79,80 | upper spatial i (no hat) | **coordinate** | Q-O22-116/120/78/89/90/121 (`βi`,`βk`) | Q-V1-§12.1/§12.2 | Foliation `"Shift"`, frame **Coordinate** (A.3) | **YES** |
| 4 | `E^{α̂}{}_i` (incl. `E^{î}{}_i`, `E^{0̂}{}_i`) | 116, 117a, 120 | field-label α̂ (hat) × lower spatial i (no hat) | **coordinate** | Q-O22-116 (`Eîi`), Q-O22-117 (`E0̂i`), Q-O22-120 (`Eα̂j`); Q-O22-STATEVEC (`Eα̂i`) | Q-V1-§12.1/§12.2 (`E^{α̂}{}_i`, unhatted) | Fields `"E"`, **tetrad spatial slot** (A.3) | **NO** |
| 5 | `B^{α̂ k}`/`B^{α̂ i}` (incl. `B^{îk}`, `B^{0̂i}`) | 116,117b,117c,119,120 | field-label α̂ (hat) × spatial k/i (no hat) | **coordinate** | Q-O22-116 (`Bîk`), Q-O22-117 (`B0̂i`,`Bîk`), Q-O22-119 (`Bα̂i`), Q-O22-120 (`Bα̂k`); Q-O22-STATEVEC (`Bk̂i`) | Q-V1-§12.1/§12.2 (`B^{α̂ k}`, unhatted) | Fields `"B"`, **tetrad spatial slot** (A.3) | **NO** |
| 6 | `D^{α̂ k}`/`D^{α̂ i}` | 78, 77, 83 | field-label α̂ (hat) × spatial k/i (no hat) | **coordinate** | Q-O22-78 (`Dak`,`Dai`), Q-O22-77 (`Dai`); Q-O22-STATEVEC (`Dα̂i`) | Q-V1-§12.1/§12.2 (`D^{α̂ i}`, unhatted) | Fields `"D"`, **tetrad spatial slot** (A.3) | **NO** |
| 7 | `H^{α̂}{}_j` | 78 | field-label α̂ (hat) × lower spatial j (no hat) | **coordinate** | Q-O22-78 (`Haj`); Q-O22-STATEVEC (`Hα̂i`) | Q-V1-§12.1 (`H^{α̂}{}_j`, unhatted) | Fields `"H"`, **tetrad spatial slot** (A.3) | **NO** |
| 8 | `D^{k̂}{}_{k̂}` (tr D) | 121 | doubly **hatted** trace | **tetrad** (trace; scalar) | Q-O22-121 (`Dk̂k̂`) | Q-V1-§12.1 (`D^{k̂}{}_{k̂}`) | `trD = Σ dF[[k+1,k]]` = tetrad-trace (A.4) | **YES** (tetrad trace, scalar) |
| 9 | `ρ_{α̂}` | 77, 89, 83 | field-label α̂ only; **no spatial slot** | scalar/label (frame-invariant) | Q-O22-77/89 (`ρa`); Q-O22-76 (`ρa ≔ nμ tμa`) | Q-V1-§9, Q-V1-§12.1/§12.2 | Charges `"RhoO22"`, per-label scalar | **YES** (no spatial slot) |
| 10 | `s^i{}_{α̂}` | (79)→78,89 | upper spatial i (no hat) from `γ^i_μ` | **coordinate** | Q-O22-76 (`sia ≔ γiμ tμa`), Q-O22-79 (`ska`) | Q-V1-§9 (`s^i_a ≡ γ^i_μ t^μ_a`) | Charges `"SO22"`, **tetrad** (via (136)/(137)) (A.3) | **NO** |
| 11 | `j^k{}_{α̂}` (=α s^k − β^k ρ) | 78, 89 | upper spatial k (no hat) | **coordinate** | Q-O22-79 (`jka = α ska − βk ρa`), Q-O22-78/89 | Q-V1-§12.4 (`j^k_{α̂}=α s^k_{α̂}−β^k ρ_{α̂}`) | Charges `"FluxCurrent"`, **tetrad** spatial (A.3) | **NO** |
| 12 | `J^k{}_{α̂}` (=α S^k − β^k P) | 78, 90 | upper spatial k (no hat) | **coordinate** | Q-O22-80 (`Jka = α Ska − βk Pa`) | Q-V1-§12.4 | Phase 4 uses `0` (vacuum) (A.4) | **YES** (vacuum-trivial) |
| 13 | `P_{α̂}` | 77, 90 | field-label α̂; no spatial slot | scalar/label | Q-O22-90 (`Pa`); Q-O22-76 (`Pa ≔ nμ Tμa`) | Q-V1-§14 | `pVec` = 0 (vacuum) | **YES** (vacuum-trivial) |
| 14 | `S^i{}_{α̂}` | (80)→90 | upper spatial i (no hat) from `γ^i_μ` | **coordinate** | Q-O22-76 (`Sia ≔ γiμ Tμa`), Q-O22-80 | Q-V1-§14 | matter `"S"` = 0 (vacuum) | **YES** (vacuum-trivial) |
| 15 | `Q_{α̂}` | 89, 90 | field-label α̂; no spatial slot | scalar/label | Q-O22-89/90 (`Qa`), O22 (91) | Q-V1-§13 | `DGREMExchangeTerm` = 0 (vacuum) | **YES** (vacuum-trivial) |
| 16 | `α` (lapse) | 116,117a,120,78,121,79,80 | scalar | scalar | Q-O22-116/120/78/121 | Q-V1-§3.2 | Foliation `"Lapse"`, scalar | **YES** |
| 17 | `√γ` | all | scalar density | scalar density | Q-O22-77/78/89/90/116/117/119/120/121 | Q-V1-§3.3, §12.1/§12.2 | Foliation `"SqrtGamma"`, scalar | **YES** |
| 18 | `√(−g)` | 83 | scalar density | scalar density | Q-O22-83 (`√−g`) | Q-V1-§8.2 | Metric `"SqrtDetG"`, scalar | **YES** |
| 19 | `ϵ_{ijk}`/`ϵ^{ijk}` (symbol) | 116,120,78,117c | numeric ±1,0 (with explicit √γ) | numeric (frame-free) | Q-O22-116 (`√γ ϵilk`), Q-O22-120/78/117 | Q-V1-§4, §12.1 ("symbol ϵ … √γ explicit") | `DGREMLeviCivitaSymbol[3]`, numeric | **YES** |
| 20 | `ε_{ilk}` (volume tensor, in 116) | 116 | `= √γ ϵ_{ilk}` | (resolves to √γ·symbol) | Q-O22-116 (`εilk = √γ ϵilk`) | Q-V1-§4.1, §7.2 | implemented as `sg · eps3` (A.4) | **YES** |
| 21 | `C_a` (constraint) | 83 (uses 77) | field-label a; no spatial slot | scalar/label | Q-O22-83 (`Ca`), Q-O22-77 | Q-V1-§8.2 | consumed from `"GaussElectric"` (=(77)) | **INHERITED NO** (built from #6 D) |
| 22 | `F^i_a` (=(78) operator) | 83 (uses 78) | upper spatial i (no hat) | **coordinate** | Q-O22-83 (`Fia`), Q-O22-78 | Q-V1-§8.2 | reconstructed from stored (78) (A.4) | **INHERITED NO** (built from #6,#7,#11) |
| 23 | `x^μ` / coords (`∂_t`,`∂_i`) | all | coordinate derivative | **coordinate** | Q-O22 (all `∂t`,`∂i`) | Q-V1-§12 | Metric `"Coords"`, coordinate symbols | **YES** |

---

## C. Result

### C.1 The decisive contrast, verbatim from O22

O22 prints the **evolution and constraint equations** with **unhatted (coordinate)** spatial slots on every field:

> (77) `Ca ≔ ∂i √γ Dai − …`  (78) `Fka ≔ ∂t √γ Dak − ∂i √γ(αεkij Haj + βi Dak − βk Dai) + …`  (116) `∂t Aîi − ∂i βî = −αEîi − √γ ϵilk βl Bîk`  (117) `E0̂i = ∂i ln α ; √γ B0̂i = 0 ; √γ Bîk = ϵijk ∂i Aîj`  (119) `∂i √γ Bα̂i = 0`  (120) `∂t √γ Bα̂k + ∂i √γ(αϵijk Eα̂j − βi Bα̂k + βk Bα̂i) = 0`

and the **state vector / auxiliary list** likewise with unhatted slots: `U⃗ = {Ak̂i ; Dα̂i ; …}`, `Q⃗ = {√γ ; Eα̂i ; Bk̂i ; Hα̂i ; siα̂ ; Siα̂ ; …}`.

In the very same paper, O22 prints the **constitutive relations** with **hatted (tetrad)** spatial slots: `Dk̂î = −½(Ek̂î + Eîk̂) + δk̂î El̂l̂` (123), `Eĵk̂ = −Dk̂ĵ − ½δĵk̂ Dl̂l̂ + ϵĵk̂l̂ H0̂l̂` (127), and states (Q-O22-VALIDFRAME) that the tetrad provides *"the transformation coefficients from the 'laboratory frame' to the tetrad frame where the constitutive relations (125) and (127) are valid."* The v1.0 spec restates this split exactly (Q-V1-§10-FRAME, Q-V1-§12-FRAME): evolved/flux variables **coordinate**, constitutive **tetrad**, convert via `A^{î}{}_μ`.

### C.2 What Phase 4 actually feeds in

The fields `E,B,D,H` are consumed from `DGREMFieldsObject`, whose stored frame is **`"Spatial" -> "Tetrad"`** with slots documented as *"tetrad spatial slot î (1..3)"* (A.3). The current `s,j` are consumed from `DGREMChargeCurrentObject`, also **`"Spatial" -> "Tetrad"`** (A.3). These tetrad-frame arrays are placed **directly** into the coordinate-slot equations of A.4 (`flux120`, `flux78`, `src116`, `src78`, `gaussE`, `gaussM`, `c117a`, `c117c`), contracted against the coordinate shift `β^i` (foliation, frame Coordinate), the coordinate derivative `∂_i` (metric `"Coords"`), and `√γ`. No `A^{î}{}_μ` conversion is applied (`tet["AUp"]` / `tet["ADown"]` are referenced nowhere — A.4).

### C.3 Per-variable verdict

- **Required coordinate, stored tetrad → MISMATCH (6 variables):** `E` (#4), `B` (#5), `D` (#6), `H` (#7), `s` (#10), `j` (#11). Plus two **inherited** mismatches: `C_a` (#21), `F^i_a` (#22).
- **Required coordinate, stored coordinate → MATCH:** `β^i` (#3), `A^{î}{}_i` lower column (#1), coords (#23).
- **Scalar / frame-invariant → MATCH:** `α` (#16), `√γ` (#17), `√(−g)` (#18), `tr D` (#8), `ρ_{α̂}` (#9), `ϵ` symbol (#19), `ε` volume tensor (#20), `β^{î}` contraction (#2).
- **Vacuum-trivial → MATCH (moot at baseline):** `J^k` (#12), `P` (#13), `S` (#14), `Q` (#15).

### C.4 Conclusion

**The claim is PROVEN.** For the six field/current variables `E, B, D, H, s, j`, O22 (authority #3, verbatim) requires a **coordinate** spatial slot in equations (77),(78),(83),(89),(116),(117a),(117c),(119),(120); v1.0 (authority #1, verbatim) states the same split and the conversion rule; the corresponding DGREM objects store these variables with a **tetrad** spatial slot (verbatim frame tags); and the Phase-4 source feeds them in without the conversion. The mismatch is confined to exactly the variables carrying a field spatial slot, and is absent for the variables that are coordinate-stored (`β^i`, `A`'s lower index), frame-invariant scalars (`α`, `√γ`, `√(−g)`, `tr D`, `ρ`, `ϵ`), or vacuum-zero (`J,P,S,Q`).

The claim is **not** disproved by any variable: no variable that O22 requires in the coordinate frame is found to be coordinate-stored *and* simultaneously failing, and no variable that matches (coordinate-stored or scalar) appears among the failing equations except through the six mismatched fields. The disjoint partition — mismatched fields ↔ failing equations, matched/scalar variables ↔ passing equations — is exactly the partition observed in the kernel output (§10 of the forensic audit).

---

*End of frame-claim proof. No fix, architecture, or future change is discussed.*
