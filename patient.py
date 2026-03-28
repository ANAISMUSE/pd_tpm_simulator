# patient.py
"""
患者层：PET 分型（正文 Table 1 脚注 A0/Δx）、残余肾、1h 钠筛（调用论文 TPM）。

与 Öberg & Rippe 2017 对齐处：转运慢/均/快阈值同正文；钠筛用 Table 1 浓度 + 1.36% 葡萄糖袋液；
simulate 使用 create_paper_solute_set + Table 1 PS。MAP 可由血压估算并传入 TPM（mmc1 默认 90）。
"""
from typing import Any, Dict

from config import MAP, V_RESIDUAL, PLASMA_SODIUM, DIALYSATE_NA, glucose_percent_wv_to_mmol_L
from solute import create_paper_solute_set


def mean_arterial_pressure_mmHg(sbp: float, dbp: float) -> float:
    """临床常用 MAP = DBP + (SBP − DBP) / 3；与 mmc1「MAP=90」可切换。"""
    return float(dbp) + (float(sbp) - float(dbp)) / 3.0


class Patient:
    def __init__(self, data):
        self.age = data["age"]
        self.gender = data["gender"]
        self.height = data["height"]  # cm
        self.weight = data["weight"]  # kg
        self.bp_sys = data["bp_sys"]
        self.bp_dia = data["bp_dia"]
        self.pet = data["pet"]
        self.blood_2h = data["blood_2h"]
        self.urine_24h = data["urine_24h"]
        # 可选覆盖 Table 1 残余体积（mL）；缺省用 config.V_RESIDUAL
        self.v_residual_ml = float(data.get("v_residual_ml", V_RESIDUAL))
        # True 时用 MAP≈f(血压)；False 时严格 mmc1 默认 90 mmHg
        self.use_bp_map = bool(data.get("use_bp_for_map", False))

        if self.gender == "male":
            self.V_urea = self.weight * 0.6
        else:
            self.V_urea = self.weight * 0.55

    def map_for_model_mmHg(self):
        if self.use_bp_map:
            return mean_arterial_pressure_mmHg(self.bp_sys, self.bp_dia)
        return None

    def compute_transport_type(self):
        """PET 2h 腹透/血肌酐 D/P；A0/Δx 同 Table 1 脚注（cm）。"""
        dp_crea_2h = self.pet["2h"]["creatinine"] / self.blood_2h["creatinine"]
        if dp_crea_2h < 0.6:
            return "slow", 15000.0
        if dp_crea_2h > 0.8:
            return "fast", 40000.0
        return "average", 25000.0

    def compute_residual_renal_function(self):
        """
        24h 尿：urea、creatinine 为浓度（与血相同单位）；volume 为 mL。
        尿素清除率 (mL/min) = (C_u·V_L) / C_p / 1440，V_L = volume/1000。
        Kt/V（尿素，日）= (C_u·V_L) / C_p / V_urea（V_urea 为 L）。
        """
        V_L = self.urine_24h["volume"] / 1000.0
        Cu = float(self.urine_24h["urea"])
        Cpu = float(self.blood_2h["urea"])
        excretion_urea = Cu * V_L
        clearance_urea_L_day = excretion_urea / Cpu if Cpu > 0 else 0.0
        urea_clear_ml_min = clearance_urea_L_day * 1000.0 / 1440.0

        Cc = float(self.urine_24h["creatinine"])
        Cpc = float(self.blood_2h["creatinine"])
        excretion_cr = Cc * V_L
        clearance_cr_L_day = excretion_cr / Cpc if Cpc > 0 else 0.0
        cr_clear_ml_min = clearance_cr_L_day * 1000.0 / 1440.0

        KtV_residual = clearance_urea_L_day / self.V_urea if self.V_urea > 0 else 0.0
        return KtV_residual, cr_clear_ml_min

    def simulate_sodium_sieving(self):
        """
        1.36% 葡萄糖、2L、留腹 60 min 后透析液钠 / 袋内初始钠（132 mmol/L）。
        使用与正文一致的完整小溶质集 + Table 1 PS + 个体 A0/Δx。
        """
        from simulation import single_dwell

        _, a0 = self.compute_transport_type()
        solutes = create_paper_solute_set(a0, use_table1_ps=True)
        g_mmol_L = glucose_percent_wv_to_mmol_L(1.36)
        comp = {"glucose": g_mmol_L, "sodium": DIALYSATE_NA}
        result = single_dwell(
            solutes,
            fill_volume=2000,
            dwell_time=60,
            dialysate_composition=comp,
            residual_volume=self.v_residual_ml,
            map_mmHg=self.map_for_model_mmHg(),
        )
        final_na = result["final_concentrations"]["sodium"]
        dialysate_na_mmol_ml = DIALYSATE_NA / 1000.0
        sieving_ratio = final_na / dialysate_na_mmol_ml if dialysate_na_mmol_ml > 0 else 0.0
        return {
            "sieving_ratio_Cd_na_over_CI_na": sieving_ratio,
            "C_D_na_mmol_L_final": final_na * 1000.0,
            "C_I_na_mmol_L": DIALYSATE_NA,
            "paper_ET_min": result["t_exchange_min"],
        }

    def to_dict(self):
        ss = self.simulate_sodium_sieving()
        return {
            "age": self.age,
            "gender": self.gender,
            "height_cm": self.height,
            "weight_kg": self.weight,
            "bp_mmHg": f"{self.bp_sys}/{self.bp_dia}",
            "map_mmHg_model": self.map_for_model_mmHg(),
            "transport_type": self.compute_transport_type()[0],
            "a0_dx_cm": self.compute_transport_type()[1],
            "residual_KtV_urea_day": self.compute_residual_renal_function()[0],
            "residual_CrCl_ml_min": self.compute_residual_renal_function()[1],
            "sodium_sieving_1h": ss,
            "residual_volume_ml": self.v_residual_ml,
            "table1_V_r_reference_ml": V_RESIDUAL,
        }


class PatientPDModeling:
    """
    PET / 患者字典 → 个体化 TPM 参数（A0/Δx、V_r、MAP）与临床摘要。
    论文 Table 1 脚注三档 A0/Δx 由 2h D/P 肌酐阈值映射。
    """

    def __init__(self, patient_input: Dict[str, Any]):
        self._raw = dict(patient_input)
        self.patient = Patient(patient_input)

    def run_full_modeling(self) -> Dict[str, Any]:
        trans, a0 = self.patient.compute_transport_type()
        kt, crcl = self.patient.compute_residual_renal_function()
        map_v = self.patient.map_for_model_mmHg()
        individual_params = {
            "transport_type": trans,
            "a0_dx_cm": float(a0),
            "v_residual_ml": float(self.patient.v_residual_ml),
            "map_mmHg_model": map_v,
            "map_mmHg_effective": float(MAP if map_v is None else map_v),
        }
        return {
            "individual_params": individual_params,
            "clinical_summary": {
                "pet_dp_creatinine_2h": self.patient.pet["2h"]["creatinine"]
                / self.patient.blood_2h["creatinine"],
                "residual_KtV_urea_day": kt,
                "residual_CrCl_ml_min": crcl,
            },
            "patient_export": self.patient.to_dict(),
            "raw_input": self._raw,
        }
