# simulation.py
"""
单次和连续透析模拟。
清除率（单次与 24h 累计）：Cl (mL/min) = M_drain / (C_P · T_dwell)，C_P 为 mmol/mL（mmc2）；
24h 累计中 T_dwell 为各周期留腹时间之和。辅助函数 clearance_ml_min 仍供 paper_curves 等使用。
"""
from model import ThreePoreModel
from solute import create_solute, clinical_to_mmol_per_ml
from config import (
    PLASMA_UREA,
    PLASMA_CREATININE,
    PLASMA_GLUCOSE,
    PLASMA_SODIUM,
    PLASMA_B2M,
    DIALYSATE_NA,
    V_RESIDUAL,
    TRANSITION_VOLUME,
)


def clearance_ml_min(mass_mmol, t_exchange_min, plasma_mmol_L):
    """透析液中溶质质量流折算血浆清除率 (ml/min)，Cp 单位 mmol/L。"""
    if t_exchange_min <= 0 or plasma_mmol_L <= 0:
        return 0.0
    return 1000.0 * mass_mmol / t_exchange_min / plasma_mmol_L


def _apply_dialysate_clinical(solutes, dialysate_composition, default_na=True):
    for solute in solutes:
        if solute.name in dialysate_composition:
            solute.dialysate_init = clinical_to_mmol_per_ml(
                solute.name, dialysate_composition[solute.name]
            )
        else:
            solute.dialysate_init = 0.0
    if default_na:
        for solute in solutes:
            if solute.name == "sodium" and "sodium" not in dialysate_composition:
                solute.dialysate_init = clinical_to_mmol_per_ml("sodium", DIALYSATE_NA)


def _mass_effluent(final_state, n_sol):
    """引流袋中溶质量 (mmol，肌酐同 mmol 口径)；CB 为 mmol/mL，VB 为 mL。"""
    vb = final_state[1 + n_sol]
    cb = final_state[2 + n_sol :]
    return [cb[i] * vb for i in range(n_sol)]


def run_single_ipd_exchange(
    solutes,
    fill_volume_ml,
    dwell_time_min,
    dialysate_composition,
    fill_rate=200,
    drain_fast_rate=350,
    drain_slow_rate=36,
    trans_vol=None,
    residual_volume=None,
    dt_fill=0.0005,
    dt_dwell_drain=0.001,
):
    """
    单次 IPD 交换；dialysate_composition 为临床单位（mmol/L 等）。
    返回 final_state、meta（含 t_exchange_min）、UF、各溶质袋内质量、Cl(ml/min)、葡萄糖吸收等。
    """
    _apply_dialysate_clinical(solutes, dialysate_composition)
    vr = V_RESIDUAL if residual_volume is None else float(residual_volume)
    tv = TRANSITION_VOLUME if trans_vol is None else float(trans_vol)
    model = ThreePoreModel(solutes, residual_volume=vr)
    final_state, meta = model.simulate_cycle(
        fill_volume_ml,
        dwell_time_min,
        dialysate_composition,
        fill_rate,
        drain_fast_rate,
        drain_slow_rate,
        trans_vol=tv,
        dt_fill=dt_fill,
        dt_dwell_drain=dt_dwell_drain,
    )
    n_sol = len(solutes)
    final_vd = final_state[0]
    final_cd = final_state[1 : 1 + n_sol]
    masses_bag = _mass_effluent(final_state, n_sol)
    t_ex = meta["t_exchange_min"]
    t_dwell = float(dwell_time_min)
    # 净超滤 = 留腹末腹腔体积 − 留腹初体积（充盈后 Vr+Vfill），非引流后残腔
    vd_start_dwell = vr + float(fill_volume_ml)
    uf_ml = float(meta["vd_end_dwell_ml"]) - vd_start_dwell

    # 袋内初始葡萄糖摩尔数（仅统计入袋的透析液）
    glu_i = next(i for i, s in enumerate(solutes) if s.name == "glucose")
    m0_glu = fill_volume_ml * solutes[glu_i].dialysate_init
    m_eff_glu = masses_bag[glu_i]
    m_ip_glu = final_vd * final_cd[glu_i]
    glucose_absorbed_mmol = m0_glu - m_eff_glu - m_ip_glu

    names = [s.name for s in solutes]
    clearances_ml_min = {}
    for i, s in enumerate(solutes):
        m = masses_bag[i]
        if t_dwell > 0 and s.plasma > 1e-15:
            clearances_ml_min[s.name] = m / (s.plasma * t_dwell)
        else:
            clearances_ml_min[s.name] = 0.0

    return {
        "final_state": final_state,
        "meta": meta,
        "ultrafiltration_ml": uf_ml,
        "masses_effluent_mmol": dict(zip(names, masses_bag)),
        "clearances_ml_min": clearances_ml_min,
        "glucose_absorbed_mmol": glucose_absorbed_mmol,
        "final_concentrations_dialysate_mmol_ml": dict(zip(names, final_cd)),
    }


def single_dwell(
    solutes,
    fill_volume,
    dwell_time,
    dialysate_composition,
    fill_rate=200,
    drain_fast_rate=350,
    drain_slow_rate=36,
    trans_vol=None,
    residual_volume=None,
    **kwargs,
):
    """兼容旧接口；清除率为 M_drain/(C_P·留腹时间)，见 run_single_ipd_exchange。"""
    r = run_single_ipd_exchange(
        solutes,
        fill_volume,
        dwell_time,
        dialysate_composition,
        fill_rate,
        drain_fast_rate,
        drain_slow_rate,
        trans_vol,
        residual_volume,
        **kwargs,
    )
    n_sol = len(solutes)
    final_cd = r["final_state"][1 : 1 + n_sol]
    # 旧字段名：clearances 实为各溶质 Cl (ml/min)
    return {
        "final_volume": r["final_state"][0],
        "ultrafiltration": r["ultrafiltration_ml"],
        "clearances": r["clearances_ml_min"],
        "final_concentrations": {solutes[i].name: final_cd[i] for i in range(n_sol)},
        "t_exchange_min": r["meta"]["t_exchange_min"],
        "glucose_absorbed_mmol": r["glucose_absorbed_mmol"],
    }


def continuous_24h(
    cycles,
    patient_a0_dx,
    fill_rate=200,
    drain_fast_rate=350,
    drain_slow_rate=36,
    trans_vol=None,
    residual_volume=None,
    solutes=None,
    use_table1_ps=True,
):
    """
    多周期；每周期独立（腹腔起始于 Vr+血浆浓度）。累计袋内溶质与 UF。
    累计清除率：各溶质总袋内质量 / (C_P · Σ dwell_time)，与单次 IPD 定义一致。
    """
    if solutes is None:
        solutes = [
            create_solute("urea", PLASMA_UREA, 0.0, a0_dx=patient_a0_dx, use_table1_ps=use_table1_ps),
            create_solute(
                "creatinine", PLASMA_CREATININE, 0.0, a0_dx=patient_a0_dx, use_table1_ps=False
            ),
            create_solute(
                "glucose", PLASMA_GLUCOSE, 0.0, a0_dx=patient_a0_dx, use_table1_ps=use_table1_ps
            ),
            create_solute(
                "sodium", PLASMA_SODIUM, DIALYSATE_NA, a0_dx=patient_a0_dx, use_table1_ps=use_table1_ps
            ),
            create_solute(
                "beta2m", PLASMA_B2M, 0.0, a0_dx=patient_a0_dx, use_table1_ps=False
            ),
        ]

    total_mass = {s.name: 0.0 for s in solutes}
    total_UF = 0.0
    total_T_ex = 0.0
    total_T_dwell = 0.0
    total_glucose_abs_mmol = 0.0
    vr = V_RESIDUAL if residual_volume is None else float(residual_volume)
    tv = TRANSITION_VOLUME if trans_vol is None else float(trans_vol)

    for cycle in cycles:
        dwell_m = float(cycle["dwell_time"])
        r = run_single_ipd_exchange(
            solutes,
            cycle["fill_volume"],
            dwell_m,
            cycle["dialysate_composition"],
            fill_rate,
            drain_fast_rate,
            drain_slow_rate,
            tv,
            vr,
        )
        for k, v in r["masses_effluent_mmol"].items():
            total_mass[k] += v
        total_UF += r["ultrafiltration_ml"]
        total_T_ex += r["meta"]["t_exchange_min"]
        total_T_dwell += dwell_m
        total_glucose_abs_mmol += r["glucose_absorbed_mmol"]

    total_clearance_ml_min = {}
    for s in solutes:
        m = total_mass[s.name]
        if total_T_dwell > 0 and s.plasma > 1e-15:
            total_clearance_ml_min[s.name] = m / (s.plasma * total_T_dwell)
        else:
            total_clearance_ml_min[s.name] = 0.0

    return {
        "total_clearance_mass": total_mass,
        "total_ultrafiltration": total_UF,
        "total_exchange_min": total_T_ex,
        "total_dwell_min": total_T_dwell,
        "total_clearance_ml_min": total_clearance_ml_min,
        "total_glucose_absorbed_mmol": total_glucose_abs_mmol,
    }
