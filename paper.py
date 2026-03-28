# paper.py
"""
Öberg & Rippe, Kidney Int Rep 2017; 补充材料 mmc1；词汇表 mmc2。

本模块集中论文规定的符号、单位与表 1 常数，供 simulation / patient / CLI 引用。
微分方程实现见 model.py；数值细节见 mmc1（RK4、充引流、压力）。
"""
from __future__ import annotations

CITATION = (
    "Öberg CM, Rippe B. Optimizing Automated Peritoneal Dialysis Using an Extended "
    "3-Pore Model. Kidney Int Rep. 2017;2(6):943-951."
)

# 正文摘要：清除与 UF 在「整个交换」内发生，含充液与引流（非仅留腹相）
CLEARANCE_TIME_ABSTRACT = (
    "Solute clearance and UF were simulated to occur during the entire dwell, "
    "including both fill and drain periods."
)

# mmc1：ET = fill + dwell + drain（分钟）
EXCHANGE_TIME_ET_NOTE = "mmc1 Detailed Methods: exchange time (ET) = fill + dwell + drain."

# mmc2 Supplementary Table S1（词汇表）— 状态变量浓度为 mmol/mL；流量按正文
UNITS_MMC2 = {
    "C_P_i": "mmol/mL",
    "C_D_i": "mmol/mL",
    "C_B_i": "mmol/mL",
    "C_I_i": "mmol/mL",
    "J_fill": "mL/min  （词汇表误印为 mmol/min，以正文为准）",
    "J_drain": "mL/min",
    "J_v_C": "mL/min",
    "J_v_S": "mL/min",
    "J_v_L": "mL/min",
    "J_s_S_i": "mmol/min  小孔溶质流（词汇表 S/L 下标与正文式(8)(9)对调，以正文为准）",
    "J_s_L_i": "mmol/min  大孔溶质流",
    "PS": "mL/min",
    "L": "mL/min",
    "LpS": "mL·min⁻¹·mmHg⁻¹",
    "VD_VB": "mL",
    "dC_D_i_dt": "mmol·mL⁻¹·min⁻¹（正文式(2)段）",
    "R_SI": "J·K⁻¹·mol⁻¹  （mmc2 给出 8.31441；Starling 数值用 config.R_GAS mmHg 分支）",
}

# main.pdf Table 1 数值（与 config 对齐；便于审计）
TABLE1 = {
    "r_small_A": 43.0,
    "r_large_A": 250.0,
    "alpha_S": 0.900,
    "alpha_C": 0.020,
    "alpha_L": 0.080,
    "LpS_mL_min_mmHg_baseline_at_A0_DX_base": 0.074,
    "LpS_scales_with_A0_over_dx": True,
    "LpS_sg_mL_min_mmHg": 3.6,  # 表 1「Osmotic conductance to glucose」；见 NOT_IMPLEMENTED_NOTE
    "L_mL_min": 0.3,
    "Delta_p_prot_mmHg": 22.0,
    "V_r_mL": 250.0,
    "plasma_urea_mmol_L": 20.0,
    "plasma_creatinine_table_unit": "660（表 1 印为 mmol/l，实现按 μmol/L，见 config 注释）",
    "dialysate_Na_mmol_L": 132.0,
    "plasma_Na_mmol_L": 140.0,
    "plasma_glucose_mmol_L": 6.5,
    "phi_Na": 0.93,
    "PS_glucose_mL_min_ref": 15.4,
    "PS_urea_mL_min_ref": 26.0,
    "PS_creatinine_mL_min_ref": 10.5,
    "PS_Na_mL_min_ref": 4.5,
    "PS_phosphate_mL_min_ref": 10.2,
    "A0_over_dx_ref_cm": 25000.0,
    "A0_over_dx_fast_cm": 40000.0,
    "A0_over_dx_slow_cm": 15000.0,
    "PS_glucose_disappearance_note_mL_min": 9.3,  # 表 1 脚注 c
}

NOT_IMPLEMENTED_NOTE = (
    "表 1 另列 LpS_sg（葡萄糖渗透导度）。正文式(10)–(12)仅给出总 LpS 与 α 分配；"
    "本代码未再并联独立葡萄糖渗透通道项，与 literature_reference 历史说明一致。"
)

MMC1_NUMERICS = {
    "rk4_dt_dwell_drain_min": 0.001,
    "drain_volume_error_target_mL": 0.1,
    "J_fill_mL_min": 200.0,
    "J_drain_fast_mL_min": 350.0,
    "J_drain_slow_mL_min": 36.0,
    "drain_transition_IPV_mL": 381.0,
    "MAP_mmHg": 90.0,
    "PTP_Ra_over_Rv": 8.0,
    "Pv_assumption": "Pv = IPP",
    "IPP_mmHg": "4.7 + V_D/690",
}


def clearance_ml_min_paper(mass_mmol: float, t_exchange_min: float, c_p_mmol_per_ml: float) -> float:
    """
    与 mmc2 一致：C_P 为 mmol/mL；袋内引出溶质质量 mmol；ET 为交换时间（分钟）。

    Cl (mL/min) = M_B,i / (C_P,i · ET)
    等价于常用写法 Cl = 1000·M / (C_P,mmol/L · ET)（因 C_P,mmol/L = 1000·C_P,mmol/mL）。
    """
    if t_exchange_min <= 0 or c_p_mmol_per_ml <= 1e-30:
        return 0.0
    return mass_mmol / (c_p_mmol_per_ml * t_exchange_min)


def paper_result_summary(
    *,
    t_fill_min: float,
    t_dwell_min: float,
    t_drain_min: float,
    t_exchange_min: float,
    v_residual_ml: float,
) -> dict:
    """单次交换的论文字段摘要，便于 JSON/日志附带。"""
    return {
        "citation": CITATION,
        "clearance_divisor": "ET (exchange time, min) = t_fill + t_dwell + t_drain; per abstract + mmc1",
        "abstract_clearance_scope": CLEARANCE_TIME_ABSTRACT,
        "t_fill_min": t_fill_min,
        "t_dwell_min": t_dwell_min,
        "t_drain_min": t_drain_min,
        "t_exchange_min": t_exchange_min,
        "table1_V_r_mL": TABLE1["V_r_mL"],
        "v_residual_used_mL": v_residual_ml,
        "units": UNITS_MMC2,
        "table1_LpS_sg_note": NOT_IMPLEMENTED_NOTE,
    }
