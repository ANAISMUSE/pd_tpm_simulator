# cli.py
import argparse
import json
import sys


def _ensure_utf8_stdout():
    if sys.platform == "win32" and hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8")
        except (OSError, ValueError):
            pass

from patient import Patient
from simulation import single_dwell, continuous_24h
from solute import create_paper_solute_set
from config import V_RESIDUAL


def main():
    _ensure_utf8_stdout()
    parser = argparse.ArgumentParser(description="Peritoneal Dialysis Simulator (Öberg & Rippe 2017 TPM)")
    parser.add_argument(
        "first",
        nargs="?",
        help='患者 JSON 路径，或子命令 "simulate"',
    )
    parser.add_argument(
        "second",
        nargs="?",
        help="处方 JSON（与 --single / --continuous 联用）或 simulate 时的方案 JSON",
    )
    parser.add_argument(
        "third",
        nargs="?",
        help='与 "simulate" 联用：参数 JSON（若 second 为 params 则 third 为 scheme，见下）',
    )
    parser.add_argument("--single", action="store_true", help="单次留腹")
    parser.add_argument("--continuous", action="store_true", help="24h 连续（多周期简化）")
    parser.add_argument(
        "--show-literature",
        action="store_true",
        help="与 simulate 联用：先打印公式、表 1 对应常量及与文献差异说明",
    )
    args = parser.parse_args()

    if args.first == "simulate":
        from literature_reference import print_literature, print_config_table1_values
        from json_sim import run_from_json, print_result

        params_path = args.second
        scheme_path = args.third
        if not params_path or not scheme_path:
            parser.error('用法: python cli.py simulate <参数.json> <方案.json> [--show-literature]')
        if args.show_literature:
            print_literature()
            print_config_table1_values()
        result, meta = run_from_json(params_path, scheme_path)
        print(f"\n已加载: {meta['params_file']}\n       + {meta['scheme_file']}")
        print_result(result, meta["mode"])
        return

    if not args.first:
        parser.error("请提供患者 JSON，或运行 python cli.py simulate <params.json> <scheme.json>")

    with open(args.first, encoding="utf-8") as f:
        patient_data = json.load(f)
    patient = Patient(patient_data)
    trans_type, a0_dx = patient.compute_transport_type()

    print("Patient Summary:")
    print(f"  Transport type: {trans_type} (A0/Δx = {a0_dx} cm)")
    residual = patient.compute_residual_renal_function()
    print(f"  Residual Kt/V (urea, day): {residual[0]:.4f}")
    print(f"  Residual CrCl: {residual[1]:.2f} ml/min")
    ss = patient.simulate_sodium_sieving()
    print(f"  Sodium sieving (1h) C_D/C_I: {ss['sieving_ratio_Cd_na_over_CI_na']:.4f}")
    print(f"  Residual volume V_r (mL): {patient.v_residual_ml} (Table 1 ref {V_RESIDUAL})")

    if args.single and args.second:
        with open(args.second, encoding="utf-8") as f:
            presc = json.load(f)
        solutes = create_paper_solute_set(a0_dx, use_table1_ps=True)
        result = single_dwell(
            solutes,
            presc["fill_volume"],
            presc["dwell_time"],
            presc["dialysate_composition"],
            residual_volume=patient.v_residual_ml,
            map_mmHg=patient.map_for_model_mmHg(),
        )
        print("\nSingle Dwell Results:")
        print(f"  Ultrafiltration: {result['ultrafiltration']:.2f} ml")
        print(f"  Exchange time ET: {result['t_exchange_min']:.2f} min (论文清除率分母)")
        if result.get("paper"):
            p = result["paper"]
            print(f"  Paper: t_fill {p['t_fill_min']:.2f}, t_dwell {p['t_dwell_min']:.2f}, t_drain {p['t_drain_min']:.2f} min")
        print("  Clearances Cl (mL/min) = M_B / (C_P · ET), mmc2 单位:")
        for solute, cl in result["clearances"].items():
            print(f"    {solute}: {cl:.2f}")

    if args.continuous and args.second:
        with open(args.second, encoding="utf-8") as f:
            presc = json.load(f)
        cycles = presc["cycles"]
        result = continuous_24h(
            cycles, a0_dx, residual_volume=patient.v_residual_ml, map_mmHg=patient.map_for_model_mmHg()
        )
        print("\n24h Continuous Results:")
        print(f"  Total Ultrafiltration: {result['total_ultrafiltration']:.2f} ml")
        print("  Total Clearances (mass):")
        for solute, mass in result["total_clearance_mass"].items():
            print(f"    {solute}: {mass:.2f} (units: mmol, μmol, mg)")
        print(f"  Total exchange Σ ET (min): {result.get('total_exchange_min', 0):.2f}")
        print("  Clearance rates (mL/min), 分母 Σ ET（与正文一致）:")
        for solute, cl in result["total_clearance_ml_min"].items():
            print(f"    {solute}: {cl:.2f}")


if __name__ == "__main__":
    main()
