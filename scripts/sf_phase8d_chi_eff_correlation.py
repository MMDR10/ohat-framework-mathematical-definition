#!/usr/bin/env python3
"""
Surface-Fused Ô-HAT — Phase 8d: χ_eff 落地 + χ_eff~Ô 實證相關
================================================================
補 GEMINI 最終審稿唯一剩餘瑕疵（2026-08-02）：
文件 §3 維度 3 註記「χ_eff 與 Ô 共享 Var/Mean 結構，但實證相關性未直接測量」。
本 script 喺同一 18 segments（3° window）上計算 χ_eff（div/curl proxy），
並測 χ_eff vs Ô（及 vs 其他 6D 指標）嘅 Spearman ρ 同 dCor。
"""
import json
import numpy as np
from scipy.spatial import cKDTree
from scipy import stats

R_EARTH = 6371.0
DEG = np.pi / 180.0
PLATE_DATA = 'projects/plate-motion/data'
OUT = 'projects/plate-motion/surface-fused/output'

poles = json.load(open(f'{PLATE_DATA}/nnr_morvel56_euler.json'))
plates = json.load(open(f'{PLATE_DATA}/PB2002_plates.json'))
code2name = {f['properties']['Code']: f['properties']['PlateName'] for f in plates['features']}

def morvel_name(code):
    nm = code2name.get(code, '')
    m = nm.lower().replace(' ', '_')
    aliases = {'africa': 'nubia', 'arabia': 'arabia', 'amur': 'amur',
               'okhotsk': 'okhotsk', 'okinawa': 'okinawa', 'philippine_sea': 'philippine_sea',
               'eurasia': 'eurasia', 'india': 'india', 'pacific': 'pacific',
               'north_america': 'north_america', 'sunda': 'sunda', 'yangtze': 'yangtze',
               'south_america': 'south_america', 'australia': 'australia',
               'antarctica': 'antarctica', 'nazca': 'nazca', 'cocos': 'cocos',
               'juan_de_fuca': 'juan_de_fuca', 'caribbean': 'caribbean',
               'scotia': 'scotia', 'somali': 'somalia', 'somalia': 'somalia',
               'timor': 'timor', 'burma': 'burma', 'mariana': 'mariana',
               'caroline': 'caroline', 'birds_head': 'birds_head', 'banda_sea': 'banda_sea',
               'molucca_sea': 'molucca_sea', 'woodlark': 'woodlark',
               'north_bismarck': 'north_bismarck', 'south_bismarck': 'south_bismarck',
               'solomon_sea': 'solomon_sea', 'new_hebrides': 'new_hebrides',
               'tonga': 'tonga', 'kermadec': 'kermadec', 'macquarie': 'macquarie'}
    return aliases.get(m, m)

def plate_vel(lat_deg, lon_deg, plate):
    p = poles[plate]
    lat = lat_deg * DEG; lon = lon_deg * DEG
    elat = p['euler_lat_deg'] * DEG; elon = p['euler_lon_deg'] * DEG
    w = p['omega_deg_per_Myr'] / 1e6 * (np.pi / 180.0)
    wx = w * np.cos(elat) * np.cos(elon)
    wy = w * np.cos(elat) * np.sin(elon)
    wz = w * np.sin(elat)
    r = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    v = np.cross([wx, wy, wz], r)
    east = np.array([-np.sin(lon), np.cos(lon), 0.0])
    north = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
    return np.array([np.dot(v, east), np.dot(v, north)]) * 6371e6

# ---- load NGL ----
ngl_id, ngl_lat, ngl_lon, ngl_ve, ngl_vn = [], [], [], [], []
for ln in open('/tmp/midas.IGS14.txt'):
    p = ln.split()
    if len(p) < 27:
        continue
    try:
        lat = float(p[24]); lon = ((float(p[25]) + 180) % 360) - 180
        ve = float(p[8]) * 1000.0; vn = float(p[9]) * 1000.0
    except (ValueError, IndexError):
        continue
    ngl_id.append(p[0]); ngl_lat.append(lat); ngl_lon.append(lon)
    ngl_ve.append(ve); ngl_vn.append(vn)
ngl_lat = np.array(ngl_lat); ngl_lon = np.array(ngl_lon)
ngl_ve = np.array(ngl_ve); ngl_vn = np.array(ngl_vn)
N = len(ngl_lat)
print(f'NGL: {N}')

# ---- plate polygons ----
polygons = []
for f in plates['features']:
    nm = morvel_name(f['properties'].get('Code', ''))
    if nm not in poles:
        continue
    g = f['geometry']
    if g['type'] == 'Polygon':
        rings = g['coordinates']
    elif g['type'] == 'MultiPolygon':
        rings = [c for poly in g['coordinates'] for c in poly]
    else:
        continue
    for ring in rings:
        polygons.append((nm, [(p[0], p[1]) for p in ring]))
print(f'plate polygons: {len(polygons)}')

def point_in_ring(lon, lat, ring):
    inside = False
    n = len(ring)
    for i in range(n):
        x1, y1 = ring[i]; x2, y2 = ring[(i+1) % n]
        if (y1 > lat) != (y2 > lat):
            xint = x1 + (lat - y1) * (x2 - x1) / (y2 - y1)
            if lon < xint:
                inside = not inside
    return inside

def station_plate(lon, lat):
    for nm, ring in polygons:
        if point_in_ring(lon, lat, ring):
            return nm
    return None

plates_of_sta = []
n_none = 0
for i in range(N):
    pname = station_plate(ngl_lon[i], ngl_lat[i])
    if pname is None:
        n_none += 1
    plates_of_sta.append(pname)
print(f'station plate assigned: {N-n_none}/{N}, none={n_none}')

# ---- residual amp (same as phase8b) ----
amp = np.zeros(N)
dve_all = np.zeros(N); dvn_all = np.zeros(N)
for i in range(N):
    pn = plates_of_sta[i]
    if pn is None:
        amp[i] = np.nan; dve_all[i] = np.nan; dvn_all[i] = np.nan
        continue
    v = plate_vel(ngl_lat[i], ngl_lon[i], pn)
    dve = ngl_ve[i] - v[0]; dvn = ngl_vn[i] - v[1]
    amp[i] = np.hypot(dve, dvn)
    dve_all[i] = dve; dvn_all[i] = dvn
good = ~np.isnan(amp)
q = good & (np.abs(amp) <= 50.0)
print(f'after |amp|<=50 filter: {q.sum()}')

clat = (90 - ngl_lat) * DEG; clon = ngl_lon * DEG
nxyz = np.column_stack([np.sin(clat)*np.cos(clon), np.sin(clat)*np.sin(clon), np.cos(clat)])
nkd = cKDTree(nxyz)

segs = json.load(open(f'{OUT}/phase7d_segments_delta.json'))
print(f'segments with delta: {len(segs)}')

def grid_fragmentation(lon_sub, lat_sub, amp_sub, cellsize_deg=2.0):
    if len(lon_sub) < 8:
        return None
    ci = np.floor((lon_sub + 180) / cellsize_deg).astype(int)
    cj = np.floor((lat_sub + 90) / cellsize_deg).astype(int)
    cells = set(zip(ci.tolist(), cj.tolist()))
    n_cells = len(cells)
    if n_cells < 3:
        return None
    th = np.nanpercentile(amp_sub, 90)
    hi = amp_sub >= th
    hi_cells = set(zip(ci[hi].tolist(), cj[hi].tolist()))
    return len(hi_cells) / n_cells

def dcor(x, y):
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

rows = []
for s in segs:
    mid_lat = s['mid_lat']; mid_lon = s['mid_lon']
    v = np.array([np.cos(mid_lat*DEG)*np.cos(mid_lon*DEG),
                  np.cos(mid_lat*DEG)*np.sin(mid_lon*DEG), np.sin(mid_lat*DEG)])
    idx = nkd.query_ball_point(v, 3.0 * DEG)
    idx = np.array([j for j in idx if q[j]], dtype=int)
    if len(idx) < 30:
        print(f'  seg {s["id"]}: too few stations ({len(idx)})')
        continue
    amp_sub = amp[idx]
    lon_sub = ngl_lon[idx]; lat_sub = ngl_lat[idx]
    dve_sub = dve_all[idx]; dvn_sub = dvn_all[idx]
    O_amp = float(np.var(amp_sub) / max(np.mean(amp_sub), 1e-9))
    d1 = grid_fragmentation(lon_sub, lat_sub, amp_sub)
    # χ_eff = |div / curl| proxy（§3 維度 3 板塊域落地定義）
    # div = polyfit(dve~lon) + polyfit(dvn~lat) ; curl = polyfit(dvn~lon) − polyfit(dve~lat)
    p_dve_lon = np.polyfit(lon_sub, dve_sub, 1)[0]
    p_dvn_lat = np.polyfit(lat_sub, dvn_sub, 1)[0]
    p_dvn_lon = np.polyfit(lon_sub, dvn_sub, 1)[0]
    p_dve_lat = np.polyfit(lat_sub, dve_sub, 1)[0]
    div = p_dve_lon + p_dvn_lat
    curl = p_dvn_lon - p_dve_lat
    chi_raw = div / curl if abs(curl) > 1e-12 else np.nan
    chi_eff = float(abs(chi_raw))
    rows.append({'id': s['id'], 'A': s['A'], 'B': s['B'], 'type': s['type'],
                 'delta': s['delta'], 'n_sta': int(len(idx)),
                 'O_amp': O_amp, 'D1_grid': d1,
                 'chi_eff': chi_eff, 'div': float(div), 'curl': float(curl)})
    print(f'  seg {s["id"]} {s["A"]}-{s["B"]} n={len(idx)} chi_eff={chi_eff:.3f} (div={div:.3f}, curl={curl:.3f}) O_amp={O_amp:.2f}')

print(f'\nsegments with chi_eff: {len(rows)}')
json.dump(rows, open(f'{OUT}/phase8d_chi_eff_correlation.json', 'w'), indent=1)

# ---- χ_eff vs Ô（及 vs 其他指標）----
print('\n=== χ_eff vs Ô 及相關指標 ===')
valid = [r for r in rows if r['chi_eff'] is not None and np.isfinite(r['chi_eff']) and r['O_amp'] is not None]
print(f'有效 segments: {len(valid)}')
chi = np.array([r['chi_eff'] for r in valid])
O = np.array([r['O_amp'] for r in valid])
rho, p = stats.spearmanr(chi, O)
print(f'χ_eff ~ Ô (O_amp): Spearman ρ={rho:.3f} (p={p:.3f})  Pearson={stats.pearsonr(chi,O)[0]:.3f}  dCor={dcor(chi,O):.3f}')

# 對其他可用指標都測埋
for m, nm in [('D1_grid', 'D₁'), ('delta', 'D_fold')]:
    vals = np.array([r[m] for r in valid if r[m] is not None])
    chis = np.array([r['chi_eff'] for r in valid if r[m] is not None])
    if len(vals) >= 6:
        rr, pp = stats.spearmanr(chis, vals)
        print(f'χ_eff ~ {nm}: Spearman ρ={rr:.3f} (p={pp:.3f})  dCor={dcor(chis,vals):.3f}')

out = {
    'n_segments': len(valid),
    'chi_eff_o_amp': {
        'spearman': float(stats.spearmanr(chi, O)[0]),
        'spearman_p': float(stats.spearmanr(chi, O)[1]),
        'pearson': float(stats.pearsonr(chi, O)[0]),
        'dcor': float(dcor(chi, O)),
    },
    'note': 'χ_eff = |div/curl| proxy per §3 維度 3 板塊域落地定義；3° window 與 phase8b 一致',
    'date': '2026-08-02'
}
with open(f'{OUT}/phase8d_chi_eff_summary.json', 'w') as f:
    json.dump(out, f, ensure_ascii=False, indent=2)
print('\n✅ 已存檔: phase8d_chi_eff_summary.json')
