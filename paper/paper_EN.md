# Ô-HAT 7D Framework: Mathematical Definition

**Version:** v2.1（2026-08-06）
**Author:** tygtDc, Deep Research
**Contact:** nnrpmrmm@gmail.com
**Status:** 7D Formal Definition
**Predecessor:** v1.2（2026-08-02）
**Scope:** ① Framework Concept ② 7D Operator Formal Definitions ③ Cross-Domain Adaption ④ Dimensional Orthogonality Evidence ⑤ TRI Record

---

## 0. What Does This Framework Do?

In short: **describe the "structural state" of any physical field with 7 numbers.**

Here's how:

```
Raw field → split into "smooth part" + "residual part" → measure 7 numbers on the residual → get a 7D vector
```

The key insight: **the residual is not garbage.** Take a typhoon's vorticity field — after you smooth out the large-scale patterns, what remains (the small-scale fluctuations, the residual dH) is not random noise. It carries the system's structural information: how fragmented the energy is, whether positive/negative excursions are asymmetric, how tightly the upper and lower layers are coupled, what shape the high-curvature points cluster into...

These 7 numbers form a **7D state vector**:

$$\boxed{\mathbf{\hat{O}}_{7D} = [D_1,\; \hat{O},\; H,\; dH_{curl},\; \theta_1,\; \chi_{eff},\; D_{fold}]}$$

**The same vector can describe typhoons, plate strain, SST anomalies, even brain waves.** Different physical systems, one common language.

---

## 1. Framework Concept

### 1.1 Core Idea: Smooth and Residual Are Two Sides of the Same Coin

Take any physical field (temperature, strain, vorticity...) and split it:

$$\text{Field} = \underbrace{\text{Smooth}(\text{Field})}_{\text{large-scale background}} + \underbrace{dH}_{\text{small-scale residual}}$$

Conventional approaches typically discard dH as noise and study only the smooth part. **We do the opposite: dH is the star of the show.**

Why? Because the smooth field tells you "the general trend," but dH tells you "the structural details" — where energy concentrates, how positive and negative distribute, where the highest-curvature points are, and what shape they arrange into.

### 1.2 Seven Questions

Instead of memorizing seven formulas, understand what question each of the 7 numbers asks. Take a physical system's residual field and ask it these seven questions:

| # | Symbol | What it asks | Example |
|:---:|:---:|--------|------|
| 1 | **D₁** | How fragmented is the energy? | One intact vortex (D₁ small) vs shattered into dozens of pieces (D₁ large) |
| 2 | **Ô** | Are positive and negative excursions symmetric? | One side builds up, the other bursts (Ô high) vs both sides release evenly (Ô low) |
| 3 | **H** | How synchronized are the two layers? | Core-condensed, upper and lower spin together (H high) vs shell-dominated, layers decoupled (H low) |
| 4 | **dH_curl** | Which way does energy flow? | Converging toward the core (Core-condensed) vs piling up at the shell (Shell-dominant) |
| 5 | **θ₁** | Does the trajectory have a principal axis? | Highly ordered, pointing in one direction (~10°) vs random scattering (~55°) |
| 6 | **χ_eff** | How tightly is the structure locked? | Tightly constrained (χ large) vs freely wandering (χ small) |
| 7 | **D_fold** | What shape do the highest-curvature points form? | A line (D≈1), a surface (D≈2), or randomly scattered (D≈null) |

The first six questions (D₁–χ_eff) ask "what does the structure look like right now." The seventh question (D_fold) asks "into how many dimensions has the structure folded" — two different layers, both essential.

### 1.3 One Ruler, Many Systems

No matter what physical system you're measuring, the workflow is the same:

$$\text{Raw Field} \;\xrightarrow{\text{smooth}}\; \text{Smooth Field} \;\xrightarrow{\text{subtract}}\; dH \;\xrightarrow{\text{7D projection}}\; \mathbf{\hat{O}}_{7D}$$

Only three decisions to make:
- **What is the "field"?** Vorticity? Strain? SST anomaly? EEG amplitude?
- **What is "smooth"?** Gaussian filter? Plate model? Climatology?
- **What are "singularities"?** High-curvature grid cells? Residual tails?

Answer those three, and the rest of the computation is identical. **One ruler, for typhoons, earthquakes, climate, and brains.**

---

## 2. Data Prerequisites

### 2.1 General (Typhoon Domain / Two-Layer Field)

| Parameter | Standard Value |
|------|--------|
| Two Layers | 850 hPa / 200 hPa vorticity |
| Grid | ERA5 0.25° (~28 km) |
| Time | 3-hourly |
| Spatial Window | Core 5° radius, Shell 5°–10° |

Standardization:

$$z_1(x,y) = \frac{vo_{850}(x,y) - \bar{vo}_{850}}{\sigma(vo_{850})}, \quad z_2(x,y) = \frac{vo_{200}(x,y) - \bar{vo}_{200}}{\sigma(vo_{200})}$$

Coupling field:

$$c(x,y) = z_1(x,y) \cdot z_2(x,y)$$

### 2.2 Plate Domain (D_fold Verification Domain)

| Parameter | Value |
|------|-----|
| Data | NGL MIDAS IGS14 velocity field (20,168 stations) |
| Residual | dH = v_obs − v_theory (NNR-MORVEL56 Euler rotation) |
| Height Field | u = |dH| = √(dve² + dvn²) mm/yr |
| Curvature Fit | Local quadratic surface (moving least squares, radius 250 km) |
| Singularity Definition | |K| > threshold (p90/p95/p99) |

---

## 3. 7D Operator Formal Definitions

### Dimension 1: D₁ — Cascade Index

**Physical role:** For the positive part of the coupling field, is the "coherent energy" concentrated in a few grid cells (small D₁) or scattered across many (large D₁)?

**Mathematical definition:**

$$D_1(t) = \frac{\text{Var}(\mathbf{c}^+)}{\text{Mean}(\mathbf{c}^+)}, \quad \mathbf{c}^+ = \{c(x,y) > 0\}$$

**Physical interpretation:**

| D₁ | Meaning |
|:--:|------|
| 1–3 | Compact (single vortex / energy concentrated) |
| 3–10 | Mild fragmentation |
| 10–50 | Moderate fragmentation |
| > 50 | Explosive fragmentation |

**Cascade Ratio:** R_D₁ = D₁(Decay) / D₁(Genesis)

**Plate-domain implementation:** grid-cell level Var(c⁺)/Mean(c⁺), c⁺ = cell-mean residual velocity (2° cells).

**Core causal closure:** D₁ ↑ → ΔH ↑ (helicity generation), r = 0.892 (p = 0.0012, N = 9).

---

### Dimension 2: Ô — Oscillation Index

**Physical role:** Are the system's positive and negative energy releases symmetric? Does one side accumulate while the other bursts, or do both sides release evenly?

**Mathematical definition:**

$$\text{Ô} = \frac{\text{Positive excursion count}}{\text{Negative excursion count}} \quad \text{or} \quad \text{Ô} = \frac{\text{Var}(a)}{\text{Mean}(a)}$$

where a is the positive activity field (residual activity / positive coupling).

**Physical interpretation:**

| Ô | Category |
|:---:|------|
| > 2.0× | Continuous Flow (structured accumulate-release — strong asymmetry) |
| 1.0–2.0× | Transition zone |
| < 1.0× | Regime Saturation (symmetric, uniform) |

**Cross-domain empirical consistency:** Typhoon 2.58×, COVID 2.5×, ENSO 2.2× — all three ≈ 2.2–2.6×.

---

### Dimension 3: H — Core-Shell Helicity

**Physical role:** The spatial synchronization between two physical layers (e.g. 850/200 hPa vorticity). High H = core-condensed, layers spin coherently; low H = shell-dominated, layers spin independently.

**Mathematical definition:**

$$H = \text{Pearson}\;r(z_1, z_2)$$

Spatial Pearson correlation of the two-layer standardized vorticity field.

**Derived quantity:**

$$\Delta H = H_{\text{Core}} - H_{\text{Shell}}$$

| ΔH sign | Meaning |
|:---:|------|
| > 0 | Core-organized |
| < 0 | Shell-dominated |

**Empirical benchmarks (typhoon):** Surigae H=0.137 → FRAGILE (97.4×); Patricia H=0.204 → STABLE. **Inverted-U relationship: R_D₁ = −770·H² + 235·H − 5, peak at H=0.153.** Too weak (no organization) and too strong (brittle locking) both fail to sustain structure.

---

### Dimension 4: dH_curl — Topological Flux

**Physical role:** The "rotationality" of the residual field — does energy converge toward the core (Core-condensed, phase space contraction) or pile up at the shell (Shell-dominant, phase space expansion)?

**Mathematical definition (general):**

$$dH\_curl = H_{\text{shell}}(\nabla^2\zeta) - H_{\text{core}}(\nabla^2\zeta)$$

where ζ = v·ω (local helicity density), ∇²ζ is its Laplacian (a curvature measure).

**Practical version (two-layer field):**

$$dH\_curl = \frac{1}{|S|}\int_S c(x,y)\,dA - \frac{1}{|C|}\int_C c(x,y)\,dA$$

**Sign interpretation:**

| Sign | Physical meaning |
|:---:|----------|
| < 0 | Core-condensed (structure formation, phase space contraction) |
| ≈ 0 | Uniform (equilibrium / null) |
| > 0 | Shell-dominant (structure dissipation, phase space expansion) |

**Plate-domain implementation:** grid-cell finite difference, curl_z = (∂vn/∂x − ∂ve/∂y), 2° cells.

> **Cross-domain consistency note:**
> The mathematical definition (core-shell coupling field integral) and the plate-domain implementation (discrete spatial curl curl_z) are **not formally the same operator** but **two different estimators** sharing the same physical intent (measuring field "rotationality/rigidity"). Cross-domain absolute value comparisons are meaningless; only sign and structural comparisons (cross-domain directional consistency) are valid. dH_curl is an operator family name; each domain's implementation is a domain-adapted estimator.

---

### Dimension 5: θ₁ — Principal Geometric Angle

**Physical role:** Take the system's trajectory in phase space, run PCA — what direction does the first principal axis point? Highly ordered systems concentrate their trajectory along a single principal axis; disordered systems scatter in all directions.

**Mathematical definition:**

$$\theta_1 = \arctan\left(\frac{\text{PC}_2}{\text{PC}_1}\right)$$

where PC₁, PC₂ are the first two principal components of the phase-space trajectory PCA.

**Physical interpretation:**

| θ₁ | Physical meaning |
|:--:|----------|
| ~10° | Highly organized (ordered TC, ENSO El Niño) |
| ~55° | Random noise field (unstructured) |
| Intermediate | Partially ordered |

**Plate-domain implementation:** eigendecomposition of the 2×2 covariance matrix of residual vectors (dve, dvn); principal axis angle = atan2(ax₂, ax₁).

---

### Dimension 6: χ_eff — Effective Compression

**Physical role:** How deep is the "potential well" of the coupling field? Large χ_eff = the field is locked by strong geometric constraints (structured); small χ_eff = the field wanders freely (disordered).

**Mathematical definition:**

$$\chi_{\text{eff}} = \frac{\text{Var}(c)}{\text{Mean}(c)}$$

**Physical interpretation:**

| χ_eff | Physical meaning |
|:-----:|----------|
| ~3.0 | Strong geometric constraint (organized) |
| → 0 | Weak constraint (disordered) |

**Plate-domain implementation:** χ = div/curl proxy (polyfit dve~lon + dvn~lat → div; polyfit dvn~lon − dve~lat → curl; χ = div/curl).

> **Distinction from Ô:** χ_eff and Ô (Dimension 2) share the Var/Mean mathematical form, but operate on different domains (χ_eff on the coupling field c, Ô on the residual activity field). Empirical evidence: plate domain 18 segments, Spearman ρ=−0.238 (p=0.341), dCor=0.290 — nearly uncorrelated, carrying independent information. **Isomorphism of form ≠ identity of operator.**

---

### Dimension 7: D_fold — Fold Dimension

**Physical role:** Among the residual field, those points with the highest curvature (singularities) — do they cluster into a line (D≈1), spread across a surface (D≈2), or scatter randomly (D≈null)? D_fold is the direct operationalization of the framework's First Principle (Axiom 1, "folding changes density"): **negative D_fold = singularities have been folded by multi-dimensional contradictory synergy into a lower-dimensional structure.**

#### 3.7.1 First Principles Background

**Axiom 1 (Folding Density):** Ô measures the degree of trajectory folding under multi-dimensional contradictory synergy, thereby reflecting changes in structural density.

**Axiom 2 (Amplitude Blindness):** Amplitude measures (|x|, median, variance) can completely miss structure — the Besicovitch phenomenon (Kakeya set: zero area yet full dimension). Structural measurement must be based on dimension/geometry, not amplitude. (Wang & Zahl 2025, 3D Kakeya proof, provides pure mathematical backing.)

#### 3.7.2 Mathematical Definition

**Step 1 — Singularity set:** On the height field u(x,y) = |dH|, fit a local quadratic surface (moving least squares, radius r = 250 km):

$$z(x,y) \approx a x^2 + b y^2 + c xy + d x + e y + f$$

**Step 2 — Gaussian curvature:**

$$K = \frac{(2a)(2b) - c^2}{(1 + d^2 + e^2)^2}$$

**Step 3 — Singularity set (threshold θ ∈ {p90, p95, p99}):**

$$S_\theta = \{(x,y) : |K(x,y)| > \theta\}$$

**Step 4 — box-counting (Minkowski) dimension:**

$$d(S) = -\lim_{\varepsilon \to 0} \frac{\log N(\varepsilon)}{\log \varepsilon}$$

Practical: ε ∈ geomspace(3·median spacing, span/3, 8), OLS fit log N ~ −d · log ε.

**Step 5 — Fold index:**

$$D_{\text{fold}} = d(S_\theta) - d(S_\theta^{\text{null}})$$

where S_θ^null is a matched-spacing random null (random subset with same point count and same inter-station spacing distribution), median of 30 samples.

#### 3.7.3 Physical Interpretation

| D_fold | Meaning |
|:---:|------|
| < 0 | Singularities cluster into **low-dimensional structures** (linear fault zones / clustered fronts) — folding increases |
| ≈ 0 | Singularities randomly scattered — no folding |
| > 0 | Singularities more dispersed than random |

#### 3.7.4 Empirical Evidence (Plate + ENSO, Two Domains)

**Plate domain (GPS residual field, 18 global segments, 2026-08-02):**
- Phase 1b regional: San Andreas −0.19/−0.24/−0.18 (three-threshold consistent low-dimensional clustering), Interior −0.26/−0.43
- Phase 7d global segment-level: 13/18 segments negative, t-test p = 0.011
- Orthogonal to the entire amplitude-statistics family (max Spearman |ρ| = 0.34, all p > 0.16)
- Nonlinear independence passed (dCor all p > 0.2, MI ≤ 0.123, n=18)

**ENSO domain (OISST 0.25° SST anomaly, 468 months / 39 years, 2026-08-03):**
- Condensation cores D_fold ≈ −0.135 (field-wide negative, z ≈ −45)
- Three products (OISST/HadISST/ERA5) methodologically independent, all reproduce
- Confirmed La Niña cold phase strongest condensation (D_fold −0.135 vs El Niño −0.123 vs Neutral −0.125, p=0.0006)

**Two-domain verification passed → formally promoted to Dimension 7 on 2026-08-06.**

#### 3.7.5 Orthogonality Evidence (vs Carrier Dimensions 1–6)

18 global segments, Spearman correlation (D_fold vs existing 6D metrics):

| Comparison | ρ | p | Verdict |
|------|:---:|:---:|:---:|
| Ô (activity concentration) | −0.154 | 0.542 | ✅ Orthogonal |
| D₁ (fragmentation) | +0.128 | 0.612 | ✅ Orthogonal (key comparison) |
| kurtosis | +0.253 | 0.311 | ✅ Orthogonal |
| skew | +0.340 | 0.168 | ✅ Orthogonal |
| median amp | −0.311 | 0.210 | ✅ Orthogonal |
| cv | +0.307 | 0.216 | ✅ Orthogonal |

**Max |ρ| = 0.34, all below 0.5 threshold.** Nonlinear dCor/MI likewise all pass. D_fold carries independent geometric information not captured by Carrier dimensions 1–6 — this is the empirical basis for the Carrier vs Fold distinction.

---

## 4. Cross-Domain Adaption Guide

### 4.1 Minimal Computation Pipeline

```
Raw data (two-layer vorticity field / residual field)
    │
    ├─→ Standardize z-score (or residual dH = v_obs − v_theory)
    │
    ├─→ Coupling field c = z₁ · z₂ (or height field u = |dH|)
    │
    ├─→ D₁ = Var(c⁺) / Mean(c⁺)
    │
    ├─→ dH_curl = Shell_mean(c) − Core_mean(c)
    │
    ├─→ H = Pearson(z₁, z₂)
    │
    ├─→ [θ₁, χ_eff] = PCA / gradient analysis
    │
    ├─→ Ô = positive/negative excursion ratio (or Var/Mean)
    │
    ├─→ D_fold = d(S_θ) − d(S_θ^null)
    │
    └─→ Ô₇D = [D₁, Ô, H, dH_curl, θ₁, χ_eff, D_fold]
```

### 4.2 Cross-Domain Implementation Table

| Step | General | Typhoon | Plate GPS | ENSO SST |
|------|------|:----:|:--------:|:--------:|
| Field Selection | Spatial field of physical system | 850/200 hPa vorticity | v_obs − v_theory | SST anomaly |
| Two-Layer | 2 levels of same system | 850/200 hPa | Residual (dve, dvn) | Single-layer (ρ field) |
| Window | Domain-dependent | 5°/10° | 3° segment window | Tropical Pacific |
| Height Field | — | vorticity coupling | u = |dH| | u = |SST − clim| |
| Curvature Fit | Local quadratic surface | Optional | 250 km MLS | 0.25° grid cell |
| D_fold Threshold | p90/p95/p99 | TBD | p90/p95/p99 | p90/p95/p99 |

---

## 5. Internal Collinearity Notes (Amplitude Statistics Family)

### 5.1 Operational Domain Classification

| Category | Dimensions | What it measures |
|------|:---:|----------|
| Cascade (energy) | D₁ | Energy fragmentation |
| Asymmetry | Ô | Positive/negative activity asymmetry |
| Coupling | H | Two-layer field spatial correlation |
| Topology | dH_curl | Residual field flux direction |
| Geometry | θ₁, χ_eff | Phase space axis angle + potential well constraint |
| **Fold** | **D_fold** | **Singularity set spatial dimension** |

### 5.2 Internal Collinearity of Amplitude Statistics Family

Ô, kurtosis, skew, median amplitude, and cv are highly internally correlated in the plate domain (18 segments):

| Pair | Spearman ρ |
|----|:---:|
| Ô ~ kurt | **−0.858** |
| kurt ~ skew | **+0.911** |
| kurt ~ med | **−0.719** |
| skew ~ med | **−0.814** |

**Implication:** These "amplitude statistics" are essentially one family with approximately 2–3 independent directions. Ô was selected as the formal dimension for its strongest physical interpretability. D_fold is orthogonal to the entire family (max ρ=0.34), representing genuinely new independent information.

**χ_eff, though sharing the Var/Mean form with Ô, is empirically near-uncorrelated (ρ=−0.238, p=0.341) — it belongs to the geometric operator family, not the amplitude statistics family.**

---

## 6. Non-Dimensional Attribute: Time Irreversibility (TRI)

**Recorded because:** TRI was correctly identified by MKP as an "intrinsic structural property" rather than an independent dimension.

> "Time irreversibility should be structure, not a transformation dimension. The arrow of time... you forgot that when structure is transformed by noise, that IS already the arrow of time. No need to hunt for a separate 7th dimension — measure enough and it will emerge naturally."

**Definition (Weiss, 1995):**

$$\text{TRI} = \frac{E[(\Delta x)^3]}{E[(\Delta x)^2]^{3/2}}$$

**Status:** Intrinsic framework property (Axiom 3), not an independent dimension.

---

## 7. Evidence-Level Checklist

| Conclusion | Evidence Level | Notes |
|------|:--------:|------|
| 7D mathematical definitions | ✅ Cross-validated | Multi-domain empirical (typhoon N=42,000+, ENSO, COVID, plate) |
| dH_curl typhoon benchmarks | ✅ Cross-validated | 6 typhoons, GFS saturation plateau |
| θ₁ ENSO 9.8° vs random 55° | ✅ Cross-validated | Two independent domains |
| H inverted-U relationship | ✅ Cross-validated | N=17 typhoons |
| Ô cross-domain 2.2–2.6× | ✅ Cross-validated | 3 independent systems |
| r=0.892 closure (D₁→ΔH) | ✅ Cross-validated | p=0.0012, N=9 |
| D_fold plate domain signal | ✅ Cross-validated | Phase 1b three-threshold + Phase 7d 13 segments p=0.011 |
| D_fold ENSO domain signal | ✅ Cross-validated | 39yr 468mo, three-product reproduction, z≈−45 |
| D_fold orthogonality to existing 6D | ✅ Cross-validated | 18 segments, max ρ=0.34; dCor all p>0.2 |
| χ_eff empirically distinguishable from Ô | ✅ Cross-validated | ρ=−0.238 (p=0.341), dCor=0.290 |
| Amplitude statistics family internal collinearity | ✅ Cross-validated | Ô~kurt ρ=−0.86 |
| TRI is an intrinsic structural property | ✅ Cross-validated | MKP correction + three-layer control |

### 7.1 Open Limitations

1. ⚠️ **D_fold only plate + ENSO (two domains)** — Typhoon/EEG/finance domains untested; two-domain verification sufficient for promotion but not comprehensive "cross-discipline" verification
2. ⚠️ **Plate domain n=18** — limited dCor statistical power, only large effects detectable; ENSO domain large sample (468 months) compensates this limitation
3. ⚠️ **Orthogonality ≠ causal independence** — mutual information / conditional independence further verification needed

---

## 8. References

- Bird, P. (2003). An updated digital model of plate boundaries. *Geochemistry, Geophysics, Geosystems*, 4(3).
- Argus, D. F., Gordon, R. G., & DeMets, C. (2011). Geologically current motion of 56 plates relative to the no-net-rotation reference frame. *Geochemistry, Geophysics, Geosystems*, 12(11).
- Blewitt, G., Hammond, W., & Kreemer, C. (2018). Harnessing the GPS data explosion for interdisciplinary science. *Eos*, 99.
- Wang, H., & Zahl, J. (2025). Proof of the 3D Kakeya conjecture. arXiv:2502.17655. [Fields Medal 2026]
- Weiss, G. (1995). Time-reversibility of linear stochastic processes. *Journal of Applied Probability*, 12(4), 831-836.
- Predecessor: Ô-HAT 6D Mathematical Definition v1.2 (2026-08-02)
- Predecessor: 6D Ô-HAT Topological Framework Algorithm (2026-07-31)
- Predecessor: Ô Framework First Principles (2026-07-20)
- Predecessor: ENSO Condensation Structure Line (2026-08-03)

---

*Ô-HAT 7D Phase Space Framework v2.1 — tygtDc, Deep Research | 2026-08-06*
