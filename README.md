# Ô-HAT: 7D Phase Space Framework — Mathematical Definition

**Ô-HAT：七維相空間框架 — 數學定義**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21824283.svg)](https://doi.org/10.5281/zenodo.21824283)
[![PyPI](https://img.shields.io/pypi/v/ohat-framework.svg)](https://pypi.org/project/ohat-framework/)

A rigorous mathematical definition of the Ô-HAT framework: 7 formal dimensions, first-principles axioms, cross-domain empirical validation. D_fold is now a formal 7th dimension (plate + ENSO two-domain verified).

---

## Python Package / Python 套件

The framework ships as a PyPI package — **`ohat-framework`** (v1.2.0):

```bash
pip install ohat-framework
```

```python
import numpy as np
from ohat import OHATEngine

z1 = np.random.default_rng(0).normal(size=(20, 20))
z2 = np.random.default_rng(0).normal(size=(20, 20))
core = np.zeros((20, 20), bool); core[7:13, 7:13] = True
shell = ~core

vec = OHATEngine().compute(z1, z2, core_mask=core, shell_mask=shell)
print(vec)  # {'dH_curl', 'theta_1', 'chi_eff', 'H', 'delta_H', 'O', 'D1'}
```

Full source in [`python-package/`](python-package/) — 6D operators (`dH_curl`,
`θ₁`, `χ_eff`, `H`, `Ô`, `D₁`), candidate `D_fold`, and 16 passing tests.


---

## Abstract / 摘要

Ô-HAT 將動態系統的結構狀態編碼為一個向量，核心哲學是「密度 = 維數，不是幅度」（Density is Dimension, not Amplitude）。本文檔給出 6D 框架（dH_curl, θ₁, χ_eff, H, Ô, D₁）每個算子的嚴格數學定義、框架公理、跨域實測基準與誠實的共線性記錄，並提出**第 7 維候選 D_fold（奇點集維數差 / 折疊指數）**。

The Ô-HAT framework encodes the structural state of a dynamical system into a vector, built on the philosophy **"Density is Dimension, not Amplitude."** This document provides rigorous mathematical definitions of every operator in the 6D framework (dH_curl, θ₁, χ_eff, H, Ô, D₁), framework axioms, cross-domain empirical baselines, honest collinearity records, and a **candidate 7th dimension: D_fold (singularity-set dimension difference / folding index)**.

---

## Key Numbers / 核心數據

| Metric | Value | Evidence |
|---|---|---|
| **Ô cross-domain consistency** | 2.58× / 2.5× / 2.2× | Typhoon / COVID / ENSO |
| **D₁ → ΔH causal closure** | r = 0.892 | p = 0.0012, N = 9 |
| **θ₁ organization** | 9.8° vs random 55° | ENSO vs noise |
| **D_fold plate signal** | 13 segments, 10 negative | t-test p = 0.011 |
| **D_fold linear orthogonality** | max \|ρ\| = 0.34 | 18 segments, all p > 0.16 |
| **D_fold nonlinear independence** | dCor all p > 0.2, MI ≤ 0.123 | Phase 8c, n = 18 |
| **χ_eff vs Ô empirical distinction** | ρ = -0.238 (p = 0.341) | Phase 8d, n = 18 |
| **Amplitude-family collinearity** | Ô~kurt ρ = -0.858 | 18 segments |

---

## Framework Axioms / 框架公理

1. **Axiom 1 — Folding Density (折疊密度):** multi-dimensional contradictory synergy folds trajectories, changing structural density. Single-direction amplitude change → no Ô signal (blind zone).
2. **Axiom 2 — Amplitude Blind Zone (幅度盲區):** amplitude measures can completely miss structure (Besicovitch / Kakeya phenomenon). Structure must be measured by dimension/geometry, not amplitude. (Wang & Zahl 2025 3D Kakeya proof)
3. **Axiom 3 — Structure ↔ Noise (結構↔雜訊):** residuals are structured physical quantities: dH = H − smooth(H). The structure→noise transformation is itself the arrow of time.

## The 6D Vector / 六維向量

$$\mathbf{Ô_{6D}} = [\text{dH\_curl},\; \theta_1,\; \chi_{\text{eff}},\; H,\; \text{Ô},\; D_1]$$

| Dim | Operator | Meaning |
|:---:|---|---|
| 1 | dH_curl | noise curl / rigidity (core-shell coupling difference) |
| 2 | θ₁ | principal geometric angle (PCA) |
| 3 | χ_eff | effective compressibility (Var/Mean of coupling field) |
| 4 | H | core-shell helicity (Pearson r of two-level fields) |
| 5 | Ô | oscillation / cumulative-release index |
| 6 | D₁ | fragmentation / cascade index |

## Candidate 7th Dimension / 第 7 維候選

**D_fold** = d(S_θ) − d(S_θ^null): box-counting dimension of the high-curvature singularity set minus matched-spacing random null. Negative D_fold = "folding changes density" — singularities condensed into low-dimensional structures (fault zones / hotspots).

**Position:** candidate only — validated in the plate-GPS domain (18 segments), NOT cross-domain. Upgrade requires cross-domain validation. Non-linear independence (dCor/MI) already verified (Phase 8c).

---

## Repository Structure / 檔案結構

```
├── README.md                 # 本文件
├── paper_EN.md               # 英文論文 v1.2
├── paper_ZH.md               # 中文論文 v1.2
├── scripts/                  # 可重現 scripts
│   ├── phase8c_nonlinear_independence.py    # D_fold 非線性獨立性（dCor/MI）
│   └── sf_phase8d_chi_eff_correlation.py    # χ_eff 落地 + χ_eff~Ô 實證
└── output/                   # 結果 JSON
    ├── phase7d_segments_delta.json          # 18 segments D_fold（delta）
    ├── phase8b_orthogonality_d7_full.json   # 線性正交性
    ├── phase8c_nonlinear_independence.json  # 非線性獨立性結果
    ├── phase8d_chi_eff_correlation.json     # χ_eff 每段計算
    └── phase8d_chi_eff_summary.json         # χ_eff~Ô 相關摘要
```

## Data Provenance / 數據出處

- **NGL MIDAS velocity field** (20,168 stations): Nevada Geodetic Laboratory — http://geodesy.unr.edu/NGLStationPages/ (MIDAS IGS14)
- **Plate model:** NNR-MORVEL56 Euler rotations (Argus, Gordon & DeMets 2011, G3 12(11))
- **Plate boundaries:** PB2002 (Bird 2003, G3 4(3))
- Raw data is NOT bundled (large); scripts download/consume from the above public sources.

## Reproducibility / 可重現性

All scripts are self-contained given the public data sources above. Phase 8c/8d consume the phase8b output JSON (which itself derives from the NGL MIDAS velocity field + MORVEL56/PB2002). Every number in the paper can be recomputed from these scripts.

---

## License / 授權

CC BY 4.0 — free to share and adapt with attribution: **tygtDc, Deep Research**（聯絡: nnrpmrmm@gmail.com）

*Ô-HAT 6D Mathematical Definition v1.2 — tygtDc, Deep Research | 2026-08-02*
