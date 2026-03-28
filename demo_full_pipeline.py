#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
一键全流程：PET/患者 JSON → PatientPDModeling → run_single_ipd_exchange → 论文标准输出。

用法:
  python demo_full_pipeline.py                    # 默认 patient.json
  python demo_full_pipeline.py path/to/patient.json
  python demo_full_pipeline.py --three            # 慢/均/快三例对比表（无 JSON）
  python demo_full_pipeline.py --quick            # 粗步长缩短耗时（仅验证逻辑）
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from config import glucose_percent_wv_to_mmol_L
from patient import PatientPDModeling
from patient_pipeline import DEMO_PATIENTS_THREE_TRANSPORT, load_patient_dict
from simulation import run_single_ipd_exchange
from solute import create_paper_solute_set


def _utf8():
    if sys.platform == "win32" and hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except (OSError, ValueError):
            pass


def run_pipeline_for_patient_dict(patient_data: dict, quick: bool = False) -> dict:
    modeler = PatientPDModeling(patient_data)
    modeling_result = modeler.run_full_modeling()
    p = modeling_result["individual_params"]

    solutes = create_paper_solute_set(p["a0_dx_cm"], use_table1_ps=True)
    g_mmol_L = glucose_percent_wv_to_mmol_L(1.36)
    comp = {"glucose": g_mmol_L, "sodium": 132.0}

    dt_dd = 0.05 if quick else 0.002
    dt_f = 0.01 if quick else 0.0005

    sim_result = run_single_ipd_exchange(
        solutes=solutes,
        fill_volume_ml=2000,
        dwell_time_min=360,
        dialysate_composition=comp,
        map_mmHg=p["map_mmHg_model"],
        residual_volume=p["v_residual_ml"],
        dt_fill=dt_f,
        dt_dwell_drain=dt_dd,
    )
    return {"modeling": modeling_result, "sim": sim_result}


def print_paper_single_exchange(sim_result: dict) -> None:
    print("\n=== 论文标准单次交换结果（摘要）===")
    paper = sim_result.get("paper") or {}
    for k in (
        "citation",
        "clearance_divisor",
        "t_fill_min",
        "t_dwell_min",
        "t_drain_min",
        "t_exchange_min",
        "v_residual_used_mL",
    ):
        if k in paper:
            print(f"  {k}: {paper[k]}")
    print("  clearances_ml_min (Cl = M_B / (C_P · ET)):")
    for name, cl in sim_result["clearances_ml_min"].items():
        print(f"    {name}: {cl:.4f}")
    print(f"  ultrafiltration_ml (dwell net): {sim_result['ultrafiltration_ml']:.2f}")
    print(f"  glucose_absorbed_mmol: {sim_result['glucose_absorbed_mmol']:.4f}")
    v = sim_result.get("verification") or {}
    print("\n=== 闭环校验 ===")
    print(f"  clearance_uses_ET_min: {v.get('clearance_uses_ET_min')}")
    print(f"  ET > dwell (清除率非仅留腹): {v.get('clearance_not_dwell_only')}")
    print(f"  map_passed_mmHg (None=用 config/mmc1 默认 90): {v.get('map_passed_mmHg')}")
    print(f"  residual_volume_ml_used: {v.get('residual_volume_ml_used')}")
    assert paper.get("t_exchange_min") is not None
    assert abs(
        float(paper["t_exchange_min"])
        - float(paper["t_fill_min"] + paper["t_dwell_min"] + paper["t_drain_min"])
    ) < 0.05
    assert "citation" in paper


def run_three_transport_comparison(quick: bool) -> None:
    rows = []
    for key in ("slow", "average", "fast"):
        data = DEMO_PATIENTS_THREE_TRANSPORT[key]
        label = data.get("label", key)
        out = run_pipeline_for_patient_dict(data, quick=quick)
        sim = out["sim"]
        p = out["modeling"]["individual_params"]
        cl_u = sim["clearances_ml_min"]["urea"]
        cl_b2 = sim["clearances_ml_min"]["beta2m"]
        g_abs_g = sim["glucose_absorbed_mmol"] * 180.16 / 1000.0
        rows.append(
            {
                "type": key,
                "label": label,
                "a0_dx": p["a0_dx_cm"],
                "UF_ml": sim["ultrafiltration_ml"],
                "glucose_abs_g": g_abs_g,
                "Cl_urea": cl_u,
                "Cl_beta2m": cl_b2,
                "Cl_ratio_b2m_over_urea": cl_b2 / cl_u if cl_u > 1e-9 else 0.0,
            }
        )

    print("\n=== 三转运类型对比（2L、1.36% 葡萄糖、留腹 360 min）===")
    print(
        f"{'类型':<10}{'A0/dx':>10}{'UF mL':>10}{'G abs g':>10}"
        f"{'Cl urea':>10}{'Cl b2m':>10}{'b2m/urea':>10}"
    )
    for r in rows:
        print(
            f"{r['type']:<10}{r['a0_dx']:>10.0f}{r['UF_ml']:>10.1f}{r['glucose_abs_g']:>10.2f}"
            f"{r['Cl_urea']:>10.2f}{r['Cl_beta2m']:>10.3f}{r['Cl_ratio_b2m_over_urea']:>10.3f}"
        )
    print(
        "\n预期趋势（定性）: fast → 葡萄糖吸收更高、尿素清除更高；slow → 长留腹 UF 常更高；"
        "β2m 清除率应明显低于尿素（三孔大孔限制）。"
    )


def main():
    _utf8()
    ap = argparse.ArgumentParser(description="PD TPM 全流程 Demo")
    ap.add_argument("patient_json", nargs="?", default=None, help="患者 JSON 路径，默认 ./patient.json")
    ap.add_argument("--three", action="store_true", help="仅跑三转运合成例并打印对比表")
    ap.add_argument("--quick", action="store_true", help="粗时间步，加快演示")
    args = ap.parse_args()

    if args.three:
        run_three_transport_comparison(quick=args.quick)
        return

    pj = Path(args.patient_json or ROOT / "patient.json")
    if not pj.is_file():
        print(f"未找到患者文件: {pj}，改用 --three 或提供路径")
        sys.exit(1)

    patient_data = load_patient_dict(pj)
    bundle = run_pipeline_for_patient_dict(patient_data, quick=args.quick)

    print(f"已加载患者: {pj}")
    print(json.dumps(bundle["modeling"]["individual_params"], indent=2, ensure_ascii=False))
    print_paper_single_exchange(bundle["sim"])


if __name__ == "__main__":
    main()
