**Version:** v2.1（2026-08-06）
**Author:** tygtDc, Deep Research
**Contact:** nnrpmrmm@gmail.com
**Status:** 7D 正式定義
**Predecessor:** v2.0（2026-08-06）
**Scope:** ① 框架概念 ② 7D 算子嚴格數學定義 ③ 跨域 adaption ④ 維度正交性實證 ⑤ TRI 記錄

---

## 0. 這框架在做什麼？

簡單說：**把任何物理場的「結構狀態」，用 7 個數字來描述。**

做法是這樣的：

```
原始場 → 拆成「平滑部分」+「殘差部分」→ 對殘差部分量 7 個數 → 得到一個 7D 向量
```

關鍵想法：**殘差不是垃圾。** 一個颱風的渦度場，你把大尺度平滑掉之後，剩下的小尺度起伏（殘差）不是隨機噪聲——它攜帶著系統的結構信息：能量碎成幾塊、正負向對不對稱、上下層耦合緊不緊、高曲率點聚成什麼形狀……

7 個量構成一個 **7D 狀態向量**：

$$\boxed{\mathbf{\hat{O}}_{7D} = [D_1,\; \hat{O},\; H,\; dH_{curl},\; \theta_1,\; \chi_{eff},\; D_{fold}]}$$

**同一個向量，可以用來描述颱風、板塊應變、SST 異常、甚至腦電波。** 不同物理系統，用同一種語言對話。

---

## 1. 框架概念

### 1.1 核心想法：平滑和殘差是同一枚硬幣的兩面

一個物理場（溫度、應變、渦度…），我們把它拆開：

$$\text{場} = \underbrace{\text{平滑}(場)}_{\text{大尺度背景}} + \underbrace{dH}_{\text{小尺度殘差}}$$

主流做法通常把 dH 當噪聲丟掉，只研究平滑部分。**我們反過來：dH 才是主角。**

為什麼？因為平滑場告訴你「大致趨勢」，但 dH 告訴你「結構細節」——能量在哪裡集中、正負向怎麼分佈、曲率最高的點在哪裡、它們排列成什麼形狀。

### 1.2 7 個問題

與其背公式，不如理解這 7 個量各自在問什麼。把一個物理系統的殘差場拿來，問它這 7 條問題：

| # | 符號 | 問的是 | 例子 |
|:---:|:---:|--------|------|
| 1 | **D₁** | 能量碎成幾塊？ | 一片完整渦旋（D₁ 小） vs 碎成幾十團（D₁ 大） |
| 2 | **Ô** | 正負向對稱嗎？ | 一邊蓄力一邊爆（Ô 高） vs 兩邊均勻釋放（Ô 低） |
| 3 | **H** | 上下層同步嗎？ | 核心凝聚、上下一致轉（H 高） vs 外圍主導、各轉各的（H 低） |
| 4 | **dH_curl** | 能量往哪流？ | 往核心收縮 vs 往外圍堆積 |
| 5 | **θ₁** | 軌跡有主軸嗎？ | 高度有序指同一個方向（~10°）vs 隨機亂指（~55°） |
| 6 | **χ_eff** | 結構被鎖得多死？ | 死死鎖著（χ 大） vs 隨意亂跑（χ 小） |
| 7 | **D_fold** | 最高曲率的點聚成什麼？ | 一條線（D≈1）、一面（D≈2）、還是隨機散開（D≈null） |

前 6 個問題（D₁–χ_eff）問的是「結構此刻長什麼樣」。第 7 個問題（D_fold）問的是「結構摺疊到幾維」——這是兩個不同的層面，缺一不可。

### 1.3 同一把尺，量不同系統

不管你量的是什麼物理系統，流程都是同一套：

$$\text{原始場} \;\xrightarrow{\text{平滑}}\; \text{平滑場} \;\xrightarrow{\text{相減}}\; dH \;\xrightarrow{\text{7D 投影}}\; \mathbf{\hat{O}}_{7D}$$

唯一要決定的只有三件事：
- **什麼是「場」**：渦度？應變？SST 異常？腦電振幅？
- **什麼是「平滑」**：Gaussian 濾波？板塊模型？氣候平均？
- **什麼是「奇點」**：高曲率格點？殘差尾部？

答完這三條，剩下的計算完全一樣。**同一把尺，量颱風、量地震、量氣候、量大腦。**

---

## 2. 數據前提

### 2.1 通用（颱風域 / 雙層場）

| 參數 | 標準值 |
|------|--------|
| 雙層 | 850 hPa / 200 hPa vorticity |
| 網格 | ERA5 0.25°（~28 km）|
| 時間 | 3-hourly |
| 空間窗口 | Core 5° 半徑, Shell 5°–10° |

標準化：

$$z_1(x,y) = \frac{vo_{850}(x,y) - \bar{vo}_{850}}{\sigma(vo_{850})}, \quad z_2(x,y) = \frac{vo_{200}(x,y) - \bar{vo}_{200}}{\sigma(vo_{200})}$$

耦合場：

$$c(x,y) = z_1(x,y) \cdot z_2(x,y)$$

### 2.2 板塊域（D_fold 驗證域）

| 參數 | 值 |
|------|-----|
| 數據 | NGL MIDAS IGS14 速度場（20,168 站）|
| 殘差 | dH = v_obs − v_theory（NNR-MORVEL56 Euler 旋轉）|
| 高度場 | u = |dH| = √(dve² + dvn²) mm/yr |
| 曲率擬合 | 局部二次曲面（移動最小二乘，半徑 250 km）|
| 奇點定義 | |K| > 閾值（p90/p95/p99）|

---

## 3. 7D 算子正式定義

### 維度 1：D₁ — Cascade Index（能量碎裂度）

**物理角色：** 耦合場的正值部分，其「相干能量」是集中在少數格點（D₁ 小），還是被打散到很多格點（D₁ 大）？

**數學定義：**

$$D_1(t) = \frac{\text{Var}(\mathbf{c}^+)}{\text{Mean}(\mathbf{c}^+)}, \quad \mathbf{c}^+ = \{c(x,y) > 0\}$$

**物理意義：**

| D₁ | 含義 |
|:--:|------|
| 1–3 | Compact（單一渦旋 / 能量集中）|
| 3–10 | 輕微碎裂 |
| 10–50 | 中等碎裂 |
| > 50 | 爆炸性碎裂 |

**Cascade Ratio：** R_D₁ = D₁(Decay) / D₁(Genesis)

**板塊域落地：** grid-cell 層級 Var(c⁺)/Mean(c⁺)，c⁺ = cell-mean 殘差速度（2° cells）。

**核心因果閉環：** D₁ ↑ → ΔH ↑（helicity 生成），r = 0.892（p = 0.0012, N = 9）。

---

### 維度 2：Ô — Oscillation Index（振盪不對稱性）

**物理角色：** 系統的正負向能量釋放對稱嗎？一側壓著蓄力、另一側爆發，還是兩側均勻活動？

**數學定義：**

$$\text{Ô} = \frac{\text{Positive excursion count}}{\text{Negative excursion count}} \quad \text{或} \quad \text{Ô} = \frac{\text{Var}(a)}{\text{Mean}(a)}$$

其中 a 為正活動場（殘差活動 / 正耦合）。

**物理意義：**

| Ô | 類別 |
|:---:|------|
| > 2.0× | Continuous Flow（結構化 accumulate-release — 不對稱明顯）|
| 1.0–2.0× | 過渡區 |
| < 1.0× | Regime Saturation（對稱均勻）|

**跨域實測一致性：** 颱風 2.58×、COVID 2.5×、ENSO 2.2× — 三者 ≈ 2.2–2.6×。

---

### 維度 3：H — Core-Shell Helicity（上下層耦合強度）

**物理角色：** 兩層物理場（如 850/200 hPa 渦度）在空間上的同步程度。H 高 = 核心凝聚、上下層一致轉；H 低 = 外圍主導、兩層各轉各的。

**數學定義：**

$$H = \text{Pearson}\;r(z_1, z_2)$$

雙層標準化 vorticity 的空間 Pearson 相關。

**衍生量：**

$$\Delta H = H_{\text{Core}} - H_{\text{Shell}}$$

| ΔH sign | 含義 |
|:---:|------|
| > 0 | Core-organized（核心主導）|
| < 0 | Shell-dominated（外圍主導）|

**實測基準（颱風）：** Surigae H=0.137 → FRAGILE（97.4×）；Patricia H=0.204 → STABLE。**倒 U 關係：R_D₁ = −770·H² + 235·H − 5，峰值 H=0.153。** 太弱（無組織）和太強（脆性鎖定）都不利於維持結構。

---

### 維度 4：dH_curl — Topological Flux（殘差場拓撲通量）

**物理角色：** 殘差場的「旋性」——能量是往核心匯聚（Core-condensed，相空間收縮），還是在外圍堆積（Shell-dominant，相空間膨脹）？

**數學定義（通用）：**

$$dH\_curl = H_{\text{shell}}(\nabla^2\zeta) - H_{\text{core}}(\nabla^2\zeta)$$

其中 ζ = v·ω（local helicity density），∇²ζ 為其 Laplacian（曲率量度）。

**實用版（雙層場）：**

$$dH\_curl = \frac{1}{|S|}\int_S c(x,y)\,dA - \frac{1}{|C|}\int_C c(x,y)\,dA$$

**符號意義：**

| 符號 | 物理含義 |
|:---:|----------|
| < 0 | Core-condensed（結構形成，相空間收縮）|
| ≈ 0 | Uniform（平衡 / null）|
| > 0 | Shell-dominant（結構耗散，相空間膨脹）|

**板塊域落地：** grid-cell finite difference，curl_z = (∂vn/∂x − ∂ve/∂y)，2° cells。

> **跨域一致性註記：**
> 數學定義（core-shell 耦合場積分）與板塊域落地（離散空間旋度 curl_z）**形式上唔係同一個算子**，而係共享同一物理意圖（量度場嘅「旋性/剛性」）嘅**兩個唔同 estimator**。跨域絕對值比較無意義；僅 sign 與結構比較有效。dH_curl 為家族名（operator family），各域落地為 domain-adapted estimator。

---

### 維度 5：θ₁ — Principal Geometric Angle（主幾何軸角）

**物理角色：** 將系統在相空間中的運動軌跡做 PCA，第一主軸的指向是什麼？高度有序的系統，軌跡集中在一個主軸上；無序系統，軌跡亂指。

**數學定義：**

$$\theta_1 = \arctan\left(\frac{\text{PC}_2}{\text{PC}_1}\right)$$

其中 PC₁, PC₂ 為相空間軌跡 PCA 前兩個主成分方向。

**物理意義：**

| θ₁ | 物理含義 |
|:--:|----------|
| ~10° | 高度組織化（有序 TC、ENSO El Niño）|
| ~55° | 隨機噪聲場（無結構）|
| 中間值 | 部分有序 |

**板塊域落地：** 殘差向量 (dve, dvn) 的 2×2 協方差矩陣特徵分解，主軸角 = atan2(ax₂, ax₁)。

---

### 維度 6：χ_eff — Effective Compression（勢阱幾何約束）

**物理角色：** 耦合場的「勢阱」有多深？χ_eff 大 = 場被強幾何約束鎖住（結構化）；χ_eff 小 = 場隨意散開（無序）。

**數學定義：**

$$\chi_{\text{eff}} = \frac{\text{Var}(c)}{\text{Mean}(c)}$$

**物理意義：**

| χ_eff | 物理含義 |
|:-----:|----------|
| ~3.0 | 強幾何約束（組織化）|
| → 0 | 弱約束（無序）|

**板塊域落地：** χ = div/curl proxy（polyfit dve~lon + dvn~lat 為 div；polyfit dvn~lon − dve~lat 為 curl；χ = div/curl）。

> **與 Ô 的區分：** χ_eff 與 Ô（維度 2）共享 Var/Mean 數學形式，但作用域不同（χ_eff 作用於耦合場 c，Ô 作用於殘差活動場）。實證：板塊域 18 segments，Spearman ρ=−0.238（p=0.341），dCor=0.290——幾乎無關，承載獨立信息。**形式同構 ≠ 算子同構。**

---

### 維度 7：D_fold — Fold Dimension（奇點集空間維數 / 摺疊指數）

**物理角色：** 殘差場中曲率最高的那些點（奇點），它們在空間中是聚成一條線（D≈1）、散成一面（D≈2），還是隨機亂撒（D≈null）？D_fold 是框架第一原理（Axiom 1「摺疊改變密度」）的直接操作化：**負 D_fold = 奇點被多維度矛盾協同摺疊進更低維的結構。**

#### 3.7.1 第一原理背景

**Axiom 1（摺疊密度）：** Ô 量度軌跡在多維矛盾協同下的摺疊程度，從而反映結構密度的變化。

**Axiom 2（幅度盲區）：** 幅度測量（|x|, median, variance）可完全錯失結構——Besicovitch 現象（Kakeya set 面積為零但維數滿）。結構測量必須基於維數/幾何而非幅度。（王虹 & Zahl 2025 三維 Kakeya 證明為純數學背書）

#### 3.7.2 數學定義

**Step 1 — 奇點集：** 對高度場 u(x,y) = |dH| 做局部二次曲面擬合（移動最小二乘，半徑 r = 250 km）：

$$z(x,y) \approx a x^2 + b y^2 + c xy + d x + e y + f$$

**Step 2 — 高斯曲率：**

$$K = \frac{(2a)(2b) - c^2}{(1 + d^2 + e^2)^2}$$

**Step 3 — 奇點集（閾值 θ ∈ {p90, p95, p99}）：**

$$S_\theta = \{(x,y) : |K(x,y)| > \theta\}$$

**Step 4 — box-counting（Minkowski）維數：**

$$d(S) = -\lim_{\varepsilon \to 0} \frac{\log N(\varepsilon)}{\log \varepsilon}$$

實用：ε ∈ geomspace(3·median spacing, span/3, 8)，OLS 擬合 log N ~ −d · log ε。

**Step 5 — 摺疊指數：**

$$D_{\text{fold}} = d(S_\theta) - d(S_\theta^{\text{null}})$$

其中 S_θ^null 為 matched-spacing 隨機 null（同點數、同站間距分佈的隨機子集），取 30 次抽樣中位。

#### 3.7.3 物理意義

| D_fold | 含義 |
|:---:|------|
| < 0 | 奇點聚成**低維結構**（線狀斷層帶 / 簇狀鋒面）— 摺疊增加 |
| ≈ 0 | 奇點隨機散佈 — 無摺疊 |
| > 0 | 奇點比隨機更擴散 |

#### 3.7.4 實證（板塊 + ENSO 兩域）

**板塊域（GPS 殘差場，18 個全球 segments，2026-08-02）：**
- Phase 1b 區域級：San Andreas −0.19/−0.24/−0.18（三閾值一致低維聚簇）、Interior −0.26/−0.43
- Phase 7d 全球段級：13/18 段負，t-test p = 0.011
- 對整個幅度統計家族正交（max Spearman |ρ| = 0.34，全部 p > 0.16）
- 非線性獨立性通過（dCor 全 p > 0.2、MI ≤ 0.123，n=18）

**ENSO 域（OISST 0.25° SST 異常，468 月 / 39 年，2026-08-03）：**
- 凝結核心 D_fold ≈ −0.135（全場負，z ≈ −45）
- 三產品（OISST/HadISST/ERA5）方法學獨立全部重現
- 證實 La Niña 冷相位凝結最強（D_fold −0.135 vs El Niño −0.123 vs Neutral −0.125, p=0.0006）

**兩域驗證通過 → 2026-08-06 正式升格為第 7 維。**

#### 3.7.5 正交性實證（對 Carrier 1–6 維）

18 個全球 segments，Spearman 相關（D_fold vs 現有 6D 指標）：

| 對照 | ρ | p | 判決 |
|------|:---:|:---:|:---:|
| Ô（活動集中度）| −0.154 | 0.542 | ✅ 正交 |
| D₁（碎裂化）| +0.128 | 0.612 | ✅ 正交（關鍵對照）|
| kurtosis | +0.253 | 0.311 | ✅ 正交 |
| skew | +0.340 | 0.168 | ✅ 正交 |
| median amp | −0.311 | 0.210 | ✅ 正交 |
| cv | +0.307 | 0.216 | ✅ 正交 |

**最大 |ρ| = 0.34，全部 < 0.5 閾值。** 非線性 dCor/MI 同樣全部通過。D_fold 承載 Carrier 1–6 捕捉不到的獨立幾何信息——這正是 Carrier vs Fold 區分的實證基礎。

---

## 4. 跨域 Adaption 指引

### 4.1 最小計算流程

```
Raw 數據（雙層 vorticity 場 / 殘差場）
    │
    ├─→ 標準化 z-score（或殘差 dH = v_obs − v_theory）
    │
    ├─→ 耦合場 c = z₁ · z₂（或高度場 u = |dH|）
    │
    ├─→ D₁ = Var(c⁺) / Mean(c⁺)
    │
    ├─→ dH_curl = Shell_mean(c) − Core_mean(c)
    │
    ├─→ H = Pearson(z₁, z₂)
    │
    ├─→ [θ₁, χ_eff] = PCA / 梯度分析
    │
    ├─→ Ô = 正/負 excursion 比（或 Var/Mean）
    │
    ├─→ D_fold = d(S_θ) − d(S_θ^null)
    │
    └─→ Ô₇D = [D₁, Ô, H, dH_curl, θ₁, χ_eff, D_fold]
```

### 4.2 跨域落地表

| step | 通用 | 颱風 | 板塊 GPS | ENSO SST |
|------|------|:----:|:--------:|:--------:|
| 場選取 | 物理系統的空間場 | 850/200 hPa vorticity | v_obs − v_theory | SST anomaly |
| 雙層 | 2 level of same system | 850/200 hPa | 殘差 (dve, dvn) | 單層（ρ 場） |
| 窗口 | Domain-dependent | 5°/10° | 3° segment window | 熱帶太平洋 |
| 高度場 | — | vorticity 耦合 | u = |dH| | u = |SST − clim| |
| 曲率擬合 | 局部二次曲面 | 可選 | 250 km MLS | 0.25° grid cell |
| D_fold 閾值 | p90/p95/p99 | 待測 | p90/p95/p99 | p90/p95/p99 |

---

## 5. 內部共線性說明（幅度統計家族）

### 5.1 操作域分類

| 類別 | 維度 | 量度對象 |
|------|:---:|----------|
| Cascade（能量）| D₁ | 能量碎裂度 |
| Asymmetry（不對稱）| Ô | 正負向活動不對稱 |
| Coupling（耦合）| H | 雙層場空間相關 |
| Topology（拓撲）| dH_curl | 殘差場通量方向 |
| Geometry（幾何）| θ₁, χ_eff | 相空間軸角 + 勢阱約束 |
| **Fold（摺疊）** | **D_fold** | **奇點集空間維數** |

### 5.2 幅度統計家族內部共線性

Ô、kurtosis、skew、median amplitude、cv 五者在板塊域（18 segments）高度內部相關：

| 對 | Spearman ρ |
|----|:---:|
| Ô ~ kurt | **−0.858** |
| kurt ~ skew | **+0.911** |
| kurt ~ med | **−0.719** |
| skew ~ med | **−0.814** |

**含義：** 這些「幅度統計」實質上是同一個家族，約 2–3 個獨立方向。Ô 在其中最具物理可解釋性，故選為正式維度。D_fold 對整個家族正交（max ρ=0.34），是真正新增的獨立信息方向。

**χ_eff 雖與 Ô 共享 Var/Mean 形式，但實證相關極弱（ρ=−0.238, p=0.341）——屬幾何算子族而非幅度統計家族。**

---

## 6. 非維度屬性：時間不可逆性（TRI）

**記錄理由：** TRI 經 MKP 指正確認為「結構固有屬性」而非獨立維度。

> 「時間不可逆性應該是結構，而不是轉換維度。時間箭頭…你忘了結構被雜訊轉換時已經是時間箭頭了，不用特別再找第 7 維了，只要測得多自然就會見到了。」

**定義（Weiss, 1995）：**

$$\text{TRI} = \frac{E[(\Delta x)^3]}{E[(\Delta x)^2]^{3/2}}$$

**定位：** 框架固有屬性（Axiom 3），非獨立維度。

---

## 7. 證據等級檢查表

| 結論 | 證據等級 | 說明 |
|------|:--------:|------|
| 7D 數學定義 | ✅ 已交叉驗證 | 多域實測（颱風 N=42,000+、ENSO、COVID、板塊）|
| dH_curl 颱風基準 | ✅ 已交叉驗證 | 6 颱風，GFS 飽和平台 |
| θ₁ ENSO 9.8° vs random 55° | ✅ 已交叉驗證 | 兩域獨立 |
| H 倒 U 關係 | ✅ 已交叉驗證 | N=17 颱風 |
| Ô 跨域 2.2–2.6× | ✅ 已交叉驗證 | 3 個獨立系統 |
| r=0.892 closure (D₁→ΔH) | ✅ 已交叉驗證 | p=0.0012, N=9 |
| D_fold 板塊域信號 | ✅ 已交叉驗證 | phase1b 三閾值 + phase7d 13 段 p=0.011 |
| D_fold ENSO 域信號 | ✅ 已交叉驗證 | 39 年 468 月、三產品重現、z≈−45 |
| D_fold 與現有 6D 正交 | ✅ 已交叉驗證 | 18 segments，最大 ρ=0.34；dCor 全 p>0.2 |
| χ_eff 與 Ô 實證可區分 | ✅ 已交叉驗證 | ρ=−0.238 (p=0.341), dCor=0.290 |
| 幅度統計家族內部共線性 | ✅ 已交叉驗證 | Ô~kurt ρ=−0.86 |
| TRI 為結構固有屬性 | ✅ 已交叉驗證 | MKP 指正 + 三層 control |

### 7.1 待解決限制

1. ⚠️ **D_fold 僅板塊 + ENSO 兩域** — 颱風/EEG/金融等域未測，兩域驗證可升格但非「跨科」全面驗證
2. ⚠️ **板塊域樣本 n=18** — dCor 檢驗力有限，大效應先被捉到；跨域大樣本（ENSO 468 月）已補此限制
3. ⚠️ **正交性 ≠ 因果獨立** — 需 mutual information / conditional independence 進一步驗證

---

## 8. 參考文獻

- Bird, P. (2003). An updated digital model of plate boundaries. *Geochemistry, Geophysics, Geosystems*, 4(3).
- Argus, D. F., Gordon, R. G., & DeMets, C. (2011). Geologically current motion of 56 plates relative to the no-net-rotation reference frame. *Geochemistry, Geophysics, Geosystems*, 12(11).
- Blewitt, G., Hammond, W., & Kreemer, C. (2018). Harnessing the GPS data explosion for interdisciplinary science. *Eos*, 99.
- Wang, H., & Zahl, J. (2025). Proof of the 3D Kakeya conjecture. arXiv:2502.17655. [Fields Medal 2026]
- Weiss, G. (1995). Time-reversibility of linear stochastic processes. *Journal of Applied Probability*, 12(4), 831-836.
- 前序：Ô-HAT 6D Mathematical Definition v1.2（2026-08-02）
- 前序：6D Ô-HAT Topological Framework Algorithm（2026-07-31）
- 前序：Ô Framework First Principles（2026-07-20）
- 前序：ENSO 凝結結構線（2026-08-03）

---

*Ô-HAT 7D Phase Space Framework v2.0 — tygtDc, Deep Research | 2026-08-06*
