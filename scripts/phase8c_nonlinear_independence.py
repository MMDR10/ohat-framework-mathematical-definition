#!/usr/bin/env python3
"""
Phase 8c: D_fold 非線性獨立性 pilot — Distance Correlation + Mutual Information
回應外部審稿意見（GEMINI 2026-08-02）：正交性僅線性 Spearman，需補非線性檢驗。
數據：phase8b_orthogonality_d7_full.json（18 全球板塊 segments）
"""
import json
import numpy as np
from scipy.stats import pearsonr, spearmanr

def dcor(x, y):
    """Distance correlation (Székely et al. 2007), unbiased-ish version."""
    x = np.asarray(x, float).reshape(-1, 1)
    y = np.asarray(y, float).reshape(-1, 1)
    n = len(x)
    a = np.abs(x[:, None] - x[None, :])
    b = np.abs(y[:, None] - y[None, :])
    A = a - a.mean(axis=0, keepdims=True) - a.mean(axis=1, keepdims=True) + a.mean()
    B = b - b.mean(axis=0, keepdims=True) - b.mean(axis=1, keepdims=True) + b.mean()
    dcov2 = (A * B).sum() / (n * n)
    dvarx2 = (A * A).sum() / (n * n)
    dvary2 = (B * B).sum() / (n * n)
    denom = np.sqrt(dvarx2 * dvary2)
    if denom == 0:
        return 0.0
    return float(np.sqrt(max(dcov2, 0)) / np.sqrt(denom))

def dcor_perm_p(x, y, n_perm=5000, seed=42):
    """Permutation p-value for distance correlation."""
    rng = np.random.default_rng(seed)
    obs = dcor(x, y)
    y = np.asarray(y, float)
    count = 0
    for _ in range(n_perm):
        yp = rng.permutation(y)
        if dcor(x, yp) >= obs:
            count += 1
    return obs, (count + 1) / (n_perm + 1)

def main():
    with open('projects/plate-motion/surface-fused/output/phase8b_orthogonality_d7_full.json') as f:
        data = json.load(f)
    n = len(data)
    print(f"樣本：{n} segments\n")

    d_fold = np.array([d['delta'] for d in data])   # D_fold = d_sing - d_null
    metrics = {
        'Ô (O_amp)':      [d['O_amp'] for d in data],
        'D₁ (D1_grid)':   [d['D1_grid'] for d in data],
        'kurtosis':       [d['kurt_amp'] for d in data],
        'skew':           [d['skew_amp'] for d in data],
        'median amp':     [d['med_amp'] for d in data],
        'cv':             [d['cv_amp'] for d in data],
    }

    print(f"{'指標':<14} {'Pearson ρ':>9} {'Spearman ρ':>10} {'dCor':>8} {'dCor p':>7} {'MI (nat)':>9}")
    print("-" * 70)
    rows = []
    for name, vals in metrics.items():
        y = np.array(vals, float)
        pr, _ = pearsonr(d_fold, y)
        sr, _ = spearmanr(d_fold, y)
        dc, dp = dcor_perm_p(d_fold, y, n_perm=3000)
        # MI via scipy: use mutual_info_regression (kNN) from sklearn
        from sklearn.feature_selection import mutual_info_regression
        mi = mutual_info_regression(d_fold.reshape(-1, 1), y, random_state=42)[0]
        rows.append((name, pr, sr, dc, dp, mi))
        print(f"{name:<14} {pr:>9.3f} {sr:>10.3f} {dc:>8.3f} {dp:>7.3f} {mi:>9.3f}")

    print("\n判讀標準：")
    print("- dCor 顯著（p<0.05）→ 存在非線性依賴，正交性受損")
    print("- MI 相對其他 pair 明顯高 → 存在信息冗餘")

    # 內部對照：Ô vs kurt（已知高共線 ρ=-0.858）嘅 dCor/MI，做 benchmark
    print("\n--- 內部對照（已知高共線 pair Ô~kurt）---")
    yk = np.array(metrics['kurtosis'], float)
    yo = np.array(metrics['Ô (O_amp)'], float)
    dc, dp = dcor_perm_p(yo, yk, n_perm=3000)
    mi = mutual_info_regression(yo.reshape(-1, 1), yk, random_state=42)[0]
    print(f"Ô~kurt: Pearson={pearsonr(yo,yk)[0]:.3f} dCor={dc:.3f} (p={dp:.3f}) MI={mi:.3f}")

    # 存檔
    out = {
        'n_segments': n,
        'results': [
            {'metric': name, 'pearson': float(pr), 'spearman': float(sr),
             'dcor': float(dc), 'dcor_p': float(dp), 'mi': float(mi)}
            for name, pr, sr, dc, dp, mi in rows
        ],
        'benchmark_o_kurt': {
            'pearson': float(pearsonr(yo, yk)[0]),
            'dcor': float(dcor(yo, yk)),
            'mi': float(mutual_info_regression(yo.reshape(-1,1), yk, random_state=42)[0])
        },
        'interpretation': 'dCor p<0.05 or 高 MI => 非線性依賴存在',
        'date': '2026-08-02'
    }
    with open('projects/plate-motion/surface-fused/output/phase8c_nonlinear_independence.json', 'w') as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\n✅ 已存檔: projects/plate-motion/surface-fused/output/phase8c_nonlinear_independence.json")

if __name__ == '__main__':
    main()
