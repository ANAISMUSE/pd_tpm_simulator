# simulation.py
"""
单次和连续透析模拟。

清除率（论文）：正文摘要 + mmc1 规定溶质清除发生在整个交换（含充液与引流），
故 Cl (mL/min) = M_B,i / (C_P,i · ET)，ET = t_fill + t_dwell + t_drain（分钟），
C_P,i 为 mmol/mL（mmc2）。见 paper.py。
"""
from model import ThreePoreModel
from paper import clearance_ml_min_paper, paper_result_summary
from solute import clinical_to_mmol_per_ml
from config import A0_DX_BASE, DIALYSATE_NA, V_RESIDUAL, TRANSITION_VOLUME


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
    map_mmHg=None,
    dt_fill=0.0005,
    dt_dwell_drain=0.001,
    dwell_trace_max_points=0,
):
    """
    单次 IPD 交换；dialysate_composition 为临床单位（mmol/L 等）。
    返回 final_state、meta（含 t_exchange_min）、UF、各溶质袋内质量、Cl(ml/min)、葡萄糖吸收等。
    """
    _apply_dialysate_clinical(solutes, dialysate_composition)
    vr = V_RESIDUAL if residual_volume is None else float(residual_volume)
    tv = TRANSITION_VOLUME if trans_vol is None else float(trans_vol)
    a0_dx_cm = float(getattr(solutes[0], "a0_dx", A0_DX_BASE))
    model = ThreePoreModel(
        solutes, residual_volume=vr, map_mmHg=map_mmHg, a0_dx_cm=a0_dx_cm
    )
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
        dwell_trace_max_points=dwell_trace_max_points,
    )
    n_sol = len(solutes)
    final_vd = final_state[0]
    final_cd = final_state[1 : 1 + n_sol]
    masses_bag = _mass_effluent(final_state, n_sol)
    t_ex = meta["t_exchange_min"]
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
        clearances_ml_min[s.name] = clearance_ml_min_paper(m, t_ex, s.plasma)

    paper_meta = paper_result_summary(
        t_fill_min=float(meta["t_fill_min"]),
        t_dwell_min=float(meta["t_dwell_min"]),
        t_drain_min=float(meta["t_drain_min"]),
        t_exchange_min=float(t_ex),
        v_residual_ml=vr,
    )

    out = {
        "final_state": final_state,
        "meta": meta,
        "ultrafiltration_ml": uf_ml,
        "masses_effluent_mmol": dict(zip(names, masses_bag)),
        "clearances_ml_min": clearances_ml_min,
        "glucose_absorbed_mmol": glucose_absorbed_mmol,
        "final_concentrations_dialysate_mmol_ml": dict(zip(names, final_cd)),
        "paper": paper_meta,
    }
    # 便于断言：清除率分母须为 ET
    out["verification"] = {
        "clearance_uses_ET_min": float(t_ex),
        "clearance_not_dwell_only": abs(float(t_ex) - float(meta["t_dwell_min"])) > 1e-6,
        "map_passed_mmHg": map_mmHg,
        "residual_volume_ml_used": vr,
    }
    return out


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
    """兼容旧接口；清除率为论文定义 M_B/(C_P·ET)，见 run_single_ipd_exchange 与 paper.py。"""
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
        "paper": r.get("paper"),
    }


def continuous_24h(
    cycles,
    patient_a0_dx,
    fill_rate=200,
    drain_fast_rate=350,
    drain_slow_rate=36,
    trans_vol=None,
    residual_volume=None,
    map_mmHg=None,
    solutes=None,
    use_table1_ps=True,
):
    """
    多周期；每周期独立（腹腔起始于 Vr+血浆浓度）。累计袋内溶质与 UF。
    累计清除率：各溶质总袋内质量 / (C_P · Σ ET)，ET 为每周期交换时间（与正文一致）。
    """
    if solutes is None:
        from solute import create_paper_solute_set

        solutes = create_paper_solute_set(patient_a0_dx, use_table1_ps=use_table1_ps)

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
            map_mmHg=map_mmHg,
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
        total_clearance_ml_min[s.name] = clearance_ml_min_paper(m, total_T_ex, s.plasma)

    return {
        "total_clearance_mass": total_mass,
        "total_ultrafiltration": total_UF,
        "total_exchange_min": total_T_ex,
        "total_dwell_min": total_T_dwell,
        "total_clearance_ml_min": total_clearance_ml_min,
        "total_glucose_absorbed_mmol": total_glucose_abs_mmol,
    }
