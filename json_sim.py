# json_sim.py
"""从 JSON 参数文件 + 方案文件调用 single_dwell / continuous_24h。"""
import json
from pathlib import Path

from solute import create_solute
from simulation import single_dwell, continuous_24h


def _load_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def build_solute_list(params):
    """params: 见 testdata/params_average_transport.json 结构。"""
    a0 = float(params["a0_dx_cm"])
    pl = params["plasma_mmol_L"]
    dna = float(params.get("dialysate_sodium_mmol_L", 132))
    b2 = float(pl.get("beta2m_mg_L", pl.get("beta2m", 2.5)))
    ut = bool(params.get("use_table1_ps", True))
    return [
        create_solute("urea", float(pl["urea"]), 0.0, a0_dx=a0, use_table1_ps=ut),
        create_solute("creatinine", float(pl["creatinine"]), 0.0, a0_dx=a0, use_table1_ps=ut),
        create_solute("glucose", float(pl["glucose"]), 0.0, a0_dx=a0, use_table1_ps=ut),
        create_solute("sodium", float(pl["sodium"]), dna, a0_dx=a0, use_table1_ps=ut),
        create_solute("beta2m", b2, 0.0, a0_dx=a0, use_table1_ps=False),
    ]


def run_from_json(params_path, scheme_path):
    """
    读取两个 JSON，返回 (result_dict, meta_dict)。
    meta 含所用参数字段副本，便于记录可重复性。
    """
    params = _load_json(params_path)
    scheme = _load_json(scheme_path)
    solutes = build_solute_list(params)
    mode = scheme.get("mode", "single")

    fill_kw = dict(
        fill_rate=float(params.get("fill_rate_ml_min", 200)),
        drain_fast_rate=float(params.get("drain_fast_ml_min", 350)),
        drain_slow_rate=float(params.get("drain_slow_ml_min", 36)),
    )
    opt = {}
    if "transition_volume_ml" in params:
        opt["trans_vol"] = float(params["transition_volume_ml"])
    if "v_residual_ml" in params:
        opt["residual_volume"] = float(params["v_residual_ml"])
    if "map_mmHg" in params:
        opt["map_mmHg"] = float(params["map_mmHg"])

    if mode == "single":
        comp = scheme.get("dialysate_composition_mmol_L", scheme.get("dialysate_composition", {}))
        fv = float(scheme["fill_volume_ml"])
        dt = float(scheme["dwell_time_min"])
        result = single_dwell(solutes, fv, dt, comp, **fill_kw, **opt)
    elif mode == "continuous":
        cycles = []
        for c in scheme["cycles"]:
            cycles.append({
                "fill_volume": float(c["fill_volume_ml"]),
                "dwell_time": float(c["dwell_time_min"]),
                "dialysate_composition": c.get(
                    "dialysate_composition_mmol_L", c.get("dialysate_composition", {})
                ),
            })
        a0 = float(params["a0_dx_cm"])
        result = continuous_24h(cycles, a0, **fill_kw, **opt, solutes=solutes)
    else:
        raise ValueError(f"Unknown scheme mode: {mode}")

    meta = {
        "params_file": str(Path(params_path).resolve()),
        "scheme_file": str(Path(scheme_path).resolve()),
        "mode": mode,
        "a0_dx_cm": params.get("a0_dx_cm"),
    }
    return result, meta


def print_result(result, mode):
    if mode == "single":
        print("\n=== 单次留腹结果 ===")
        print(f"终末腹腔体积 (ml): {result['final_volume']:.2f}")
        print(f"超滤量 UF (ml): {result['ultrafiltration']:.2f}")
        print("清除率 Cl (mL/min) = M_B / (C_P · ET)，ET=充液+留腹+引流（正文摘要 + mmc1）:")
        for k, v in result["clearances"].items():
            print(f"  {k}: {v:.4f}")
        if result.get("paper"):
            p = result["paper"]
            print(f"ET = {p['t_exchange_min']:.4f} min（t_fill+t_dwell+t_drain）")
        print("终末腹腔内浓度 C_D（mmol/mL；×1000 即 mmol/L，β2m 另换算）:")
        for k, v in result["final_concentrations"].items():
            print(f"  {k}: {v:.6f}  (≈ {v * 1000:.4f} mmol/L 若适用)")
    else:
        print("\n=== 多周期（简化连续）结果 ===")
        print(f"总超滤 (ml): {result['total_ultrafiltration']:.2f}")
        print("各溶质总清除量（质量，单位见 simulation 注释）:")
        for k, v in result["total_clearance_mass"].items():
            print(f"  {k}: {v:.4f}")
        te = result.get("total_exchange_min", 0.0)
        print(f"累计交换时间 ΣET (min): {te:.2f}")
        print("平均清除率 Cl (mL/min) = 总袋内质量 / (C_P · ΣET)，与正文一致:")
        for k, v in result["total_clearance_ml_min"].items():
            print(f"  {k}: {v:.4f}")
