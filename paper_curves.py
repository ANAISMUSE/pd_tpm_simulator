# paper_curves.py
"""
对标 Öberg & Rippe, Kidney Int Rep 2017 Fig.1–5（IPD）。

方法（与正文一致）：25 次 2L 交换；DFR (L/h) = 50 / T_session(h) = 2 / ET_h，
故单周期目标交换时间 ET_min = 120 / DFR（2L/周期）。

注：TPD75/50/25 需潮汐引流状态机，本模块仅实现 IPD 曲线；图中 TPD 需在后续扩展。
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from config import (
    PLASMA_UREA,
    PLASMA_GLUCOSE,
    PLASMA_B2M,
    glucose_percent_wv_to_mmol_L,
    SOLUTE_PROPERTIES,
)
from solute import create_paper_solute_set
from simulation import clearance_ml_min, run_single_ipd_exchange

TRANSPORT_A0_CM = {"slow": 15000.0, "average": 25000.0, "fast": 40000.0}
# 独立周期且每周期初值相同时，Cl 与 UF/时间比与周期数无关；扫描用 1 周期即可（正文用 25 次减小离散误差）
N_CYCLES_PAPER = 1
FILL_ML = 2000.0
FILL_RATE = 200.0


def exchange_time_target_min(dfr_lph: float) -> float:
    """2 L/周期、DFR 为 25 周期总流量时：ET = 120/DFR 分钟。"""
    return 120.0 / float(dfr_lph)


def match_dwell_for_target_et(solutes, target_et_min: float, glucose_mmol_L: float, sodium_mmol_L: float = 132.0):
    """迭代调整留腹时间，使单次交换总时长接近期望 ET（充液+留腹+引流）。"""
    comp = {"glucose": glucose_mmol_L, "sodium": sodium_mmol_L}
    tf = FILL_ML / FILL_RATE
    dwell = max(target_et_min - tf - 14.0, 1.0)
    last_r = None
    for _ in range(12):
        last_r = run_single_ipd_exchange(solutes, FILL_ML, dwell, comp, dt_dwell_drain=0.002)
        err = target_et_min - last_r["meta"]["t_exchange_min"]
        if abs(err) < 0.12:
            break
        dwell = max(0.3, dwell + err * 0.9)
    return dwell, last_r


def run_ipd_session(
    transport: str,
    dfr_lph: float,
    glucose_pct: float,
    n_cycles: int = N_CYCLES_PAPER,
    fill_ml: float = FILL_ML,
):
    a0 = TRANSPORT_A0_CM[transport]
    solutes = create_paper_solute_set(a0, use_table1_ps=True)
    g_mmol = glucose_percent_wv_to_mmol_L(glucose_pct)
    et_t = exchange_time_target_min(dfr_lph)
    dwell, _ = match_dwell_for_target_et(solutes, et_t, g_mmol)
    comp = {"glucose": g_mmol, "sodium": 132.0}

    sum_m = {n: 0.0 for n in ["urea", "creatinine", "glucose", "sodium", "beta2m"]}
    sum_uf = 0.0
    sum_t_ex = 0.0
    sum_t_dwell = 0.0
    sum_gluc_abs = 0.0

    for _ in range(n_cycles):
        r = run_single_ipd_exchange(solutes, fill_ml, dwell, comp, dt_dwell_drain=0.002)
        for k in sum_m:
            sum_m[k] += r["masses_effluent_mmol"][k]
        sum_uf += r["ultrafiltration_ml"]
        sum_t_ex += r["meta"]["t_exchange_min"]
        sum_t_dwell += dwell
        sum_gluc_abs += r["glucose_absorbed_mmol"]

    session_h = sum_t_ex / 60.0
    gluc_g = max(sum_gluc_abs * 180.16 / 1000.0, 1e-12)
    mw_b2 = SOLUTE_PROPERTIES["beta2m"]["mw"]

    # 与正文一致：清除率分母为各周期 ET 之和（充液+留腹+引流）
    cl_urea = clearance_ml_min(sum_m["urea"], sum_t_ex, PLASMA_UREA)
    cl_b2m = clearance_ml_min(sum_m["beta2m"], sum_t_ex, PLASMA_B2M / mw_b2)

    out = {
        "mode": "IPD",
        "transport": transport,
        "dfr_lph": dfr_lph,
        "glucose_percent": glucose_pct,
        "glucose_mmol_L": g_mmol,
        "n_cycles": n_cycles,
        "dwell_min_programmed": dwell,
        "session_time_min": sum_t_ex,
        "total_dwell_min": sum_t_dwell,
        "session_time_h": session_h,
        "cl_urea_ml_min": cl_urea,
        "cl_beta2m_ml_min": cl_b2m,
        "cl_sodium_ml_min": clearance_ml_min(sum_m["sodium"], sum_t_ex, 140.0),
        "total_uf_ml": sum_uf,
        "uf_ml_per_session_hour": sum_uf / session_h if session_h > 0 else 0.0,
        "glucose_absorbed_g_total": gluc_g,
        "uf_ml_per_g_glucose": sum_uf / gluc_g,
        "urea_mmol_per_g_glucose": sum_m["urea"] / gluc_g,
        "sum_masses_effluent_mmol": sum_m,
    }
    return out


def scan_dfr_grid(
    dfr_list,
    transports=("average",),
    glucose_pcts=(1.36, 2.27, 3.86),
    out_csv: Path | None = None,
):
    rows = []
    for tr in transports:
        for gp in glucose_pcts:
            for dfr in dfr_list:
                row = run_ipd_session(tr, dfr, gp)
                rows.append(row)
    if out_csv:
        out_csv = Path(out_csv)
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        keys = [
            "mode",
            "transport",
            "dfr_lph",
            "glucose_percent",
            "cl_urea_ml_min",
            "cl_beta2m_ml_min",
            "uf_ml_per_session_hour",
            "uf_ml_per_g_glucose",
            "urea_mmol_per_g_glucose",
            "glucose_absorbed_g_total",
            "session_time_min",
            "dwell_min_programmed",
        ]
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k) for k in keys})
    return rows


def table2_check():
    """Table 2：平均转运、IPD、DFR 1.1 / 1.6 / 2.7 L/h，括号内为模型值。"""
    targets = {1.1: 14.9, 1.6: 17.0, 2.7: 18.8}
    print("Table 2 IPD urea clearance (model vs paper parentheses)")
    for dfr, paper_model in targets.items():
        r = run_ipd_session("average", dfr, 1.36, n_cycles=1)
        print(f"  DFR {dfr} L/h: Cl_urea = {r['cl_urea_ml_min']:.2f} ml/min (paper model {paper_model})")


def table4_check():
    """Table 4：6×2L 1.36%，总时长 540 min。"""
    n = 6
    et = 540.0 / n
    solutes = create_paper_solute_set(25000.0, use_table1_ps=True)
    g = glucose_percent_wv_to_mmol_L(1.36)
    dwell, _ = match_dwell_for_target_et(solutes, et, g)
    comp = {"glucose": g, "sodium": 132.0}
    sum_urea = 0.0
    sum_uf = 0.0
    sum_gluc = 0.0
    for _ in range(n):
        r = run_single_ipd_exchange(solutes, FILL_ML, dwell, comp, dt_dwell_drain=0.002)
        sum_urea += r["masses_effluent_mmol"]["urea"]
        sum_uf += r["ultrafiltration_ml"]
        sum_gluc += r["glucose_absorbed_mmol"]
    gluc_g = sum_gluc * 180.16 / 1000.0
    print("Table 4 regimen 6×2L 1.36% (paper: urea 158 mmol, UF 458 ml, glucose abs 41.5 g)")
    print(f"  model: urea removed {sum_urea:.1f} mmol, UF {sum_uf:.0f} ml, glucose abs {gluc_g:.1f} g")


if __name__ == "__main__":
    table2_check()
    table4_check()
    dfrs = [round(0.4 + 0.2 * i, 2) for i in range(26) if 0.4 + 0.2 * i <= 5.4]
    scan_dfr_grid(
        dfrs,
        transports=("slow", "average", "fast"),
        out_csv=Path("results") / "fig1_5_ipd_scan.csv",
    )
    print("Wrote results/fig1_5_ipd_scan.csv")
