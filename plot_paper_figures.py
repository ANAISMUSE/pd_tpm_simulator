#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
用 matplotlib 复现 Öberg & Rippe 2017 核心图的趋势（定性对标，非像素级描图）。

图 1：留腹 0–240 min，D/P 肌酐，慢/均/快
图 2：留腹 0–480 min，净超滤量，1.36% / 2.27% / 3.86% 葡萄糖（平均转运）
图 3：不同留腹时间下，葡萄糖吸收量 (g) vs 净超滤 (mL)（平均转运、1.36%）

用法:
  python plot_paper_figures.py           # 输出到 ./output/
  python plot_paper_figures.py --quick     # 更粗步长
依赖: matplotlib（见 requirements.txt）
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from config import glucose_percent_wv_to_mmol_L, V_RESIDUAL
from patient_pipeline import DEMO_PATIENTS_THREE_TRANSPORT, PatientPDModeling
from simulation import run_single_ipd_exchange
from solute import create_paper_solute_set


def _utf8():
    if sys.platform == "win32" and hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except (OSError, ValueError):
            pass


def _solute_index(solutes, name: str) -> int:
    for i, s in enumerate(solutes):
        if s.name == name:
            return i
    raise KeyError(name)


def simulate_dwell_trace(
    *,
    a0_dx: float,
    dwell_min: float,
    glucose_pct: float,
    quick: bool,
    dwell_trace_max_points: int = 400,
):
    solutes = create_paper_solute_set(a0_dx, use_table1_ps=True)
    g_L = glucose_percent_wv_to_mmol_L(glucose_pct)
    comp = {"glucose": g_L, "sodium": 132.0}
    dt = 0.08 if quick else 0.025
    r = run_single_ipd_exchange(
        solutes,
        2000,
        dwell_min,
        comp,
        residual_volume=V_RESIDUAL,
        map_mmHg=None,
        dt_fill=0.02 if quick else 0.001,
        dt_dwell_drain=dt,
        dwell_trace_max_points=dwell_trace_max_points,
    )
    tr = r["meta"].get("dwell_trace")
    if not tr:
        return None, solutes, r
    return tr, solutes, r


def figure1_dp_creatinine(out_dir: Path, quick: bool):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for key, style in [("slow", "-"), ("average", "--"), ("fast", "-.")]:
        pdata = DEMO_PATIENTS_THREE_TRANSPORT[key]
        a0 = PatientPDModeling(pdata).run_full_modeling()["individual_params"]["a0_dx_cm"]
        tr, solutes, _ = simulate_dwell_trace(
            a0_dx=a0, dwell_min=240, glucose_pct=1.36, quick=quick
        )
        if tr is None:
            continue
        icr = _solute_index(solutes, "creatinine")
        c_plasma = solutes[icr].plasma
        dp = tr["C_D"][:, icr] / c_plasma
        ax.plot(tr["t_dwell_min"], dp, linestyle=style, label=f"{key} (A0/Δx={a0:.0f})")
    ax.set_xlabel("Dwell time (min)")
    ax.set_ylabel("D/P creatinine")
    ax.set_title("Fig.1 style: D/P creatinine vs time (0–240 min, 1.36% glucose)")
    ax.legend()
    ax.set_xlim(0, 240)
    ax.grid(True, alpha=0.3)
    p = out_dir / "fig1_dp_creatinine_three_transport.png"
    fig.tight_layout()
    fig.savefig(p, dpi=150)
    plt.close()
    print("Wrote", p)


def figure2_uf_vs_time_glucose(out_dir: Path, quick: bool):
    import matplotlib.pyplot as plt

    a0 = 25000.0
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for pct, style in [(1.36, "-"), (2.27, "--"), (3.86, "-.")]:
        tr, solutes, r = simulate_dwell_trace(
            a0_dx=a0, dwell_min=480, glucose_pct=pct, quick=quick
        )
        if tr is None:
            continue
        v0 = float(r["meta"]["vd_start_dwell_ml"])
        uf = tr["V_D_ml"] - v0
        ax.plot(tr["t_dwell_min"], uf, linestyle=style, label=f"{pct}% glucose")
    ax.set_xlabel("Dwell time (min)")
    ax.set_ylabel("Net ultrafiltration (mL)")
    ax.set_title("Fig.2 style: UF vs time (0–480 min, average transport)")
    ax.legend()
    ax.set_xlim(0, 480)
    ax.grid(True, alpha=0.3)
    p = out_dir / "fig2_uf_vs_time_three_glucose.png"
    fig.tight_layout()
    fig.savefig(p, dpi=150)
    plt.close()
    print("Wrote", p)


def figure3_uf_vs_glucose_absorption(out_dir: Path, quick: bool):
    import matplotlib.pyplot as plt

    a0 = 25000.0
    dwells = [120, 240, 360]
    markers = ["o", "s", "^"]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for dw, mk in zip(dwells, markers):
        xs, ys = [], []
        for pct in (1.36, 2.27, 3.86):
            _, _, r = simulate_dwell_trace(
                a0_dx=a0, dwell_min=float(dw), glucose_pct=pct, quick=quick, dwell_trace_max_points=50
            )
            g_g = r["glucose_absorbed_mmol"] * 180.16 / 1000.0
            xs.append(g_g)
            ys.append(r["ultrafiltration_ml"])
        ax.plot(xs, ys, marker=mk, label=f"dwell {dw} min")
    ax.set_xlabel("Glucose absorbed (g)")
    ax.set_ylabel("Net UF (mL)")
    ax.set_title("Fig.3/4 style: UF vs glucose absorbed (average, multi-dwell)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    p = out_dir / "fig3_uf_vs_glucose_absorbed.png"
    fig.tight_layout()
    fig.savefig(p, dpi=150)
    plt.close()
    print("Wrote", p)


def main():
    _utf8()
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", type=str, default=str(ROOT / "output"))
    args = ap.parse_args()

    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("请安装 matplotlib: pip install matplotlib")
        sys.exit(1)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    print("Saving figures to", out.resolve())
    figure1_dp_creatinine(out, args.quick)
    figure2_uf_vs_time_glucose(out, args.quick)
    figure3_uf_vs_glucose_absorption(out, args.quick)
    print("Done.")


if __name__ == "__main__":
    main()
