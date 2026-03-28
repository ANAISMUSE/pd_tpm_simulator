# solute.py
"""
基于孔隙理论计算溶质反射系数和PS (main.pdf Page 3, 引用文献)
参考：Deen 1987; Öberg & Rippe 2014

微分方程中 C_D、C_B、C_P 的单位与 mmc2(1).pdf 词汇表一致：mmol/mL。
Table 1 血浆浓度等为临床常用 mmol/L（肌酐为 μmol/L，β2m 为 mg/L），在 create_solute 中换算。
"""
from config import (
    R_SMALL,
    R_LARGE,
    SOLUTE_PROPERTIES,
    TABLE1_PS_REF_A0_DX_CM,
    TABLE1_PS_UREA_ML_MIN,
    TABLE1_PS_CREATININE_ML_MIN,
    TABLE1_PS_GLUCOSE_ML_MIN,
    TABLE1_PS_NA_ML_MIN,
)

def diffusion_coefficient(mw, temp=310):
    """Stokes-Einstein估算自由扩散系数 (cm^2/s)"""
    # 简化：D ∝ mw^{-1/3}
    # 以尿素为参考 (D_urea ≈ 1.8e-5 cm^2/s)
    D_ref = 1.8e-5
    mw_ref = 60.06
    return D_ref * (mw_ref / mw) ** (1.0/3.0)

def hindrance_factors(lambda_val):
    """
    计算限制因子 A/A0 (扩散) 和反射系数
    公式来自 Deen 1987, 用于硬球在圆柱孔
    """
    # 扩散限制因子
    if lambda_val >= 1.0:
        return 0.0, 1.0
    A_A0 = (1 - lambda_val) ** 2
    # 反射系数公式 (1 - (1-λ)^2 * (1 - 2/3 λ^2))
    sigma = 1 - (1 - lambda_val) ** 2 * (1 - 2.0/3.0 * lambda_val ** 2)
    return A_A0, sigma

class Solute:
    def __init__(self, name, mw, radius, plasma_concentration, dialysate_concentration=0.0,
                 a0_dx=25000.0):   # 平均转运型A0/Δx，单位cm，表1注释
        self.name = name
        self.mw = mw
        self.radius = radius          # Å
        self.plasma = plasma_concentration
        self.dialysate_init = dialysate_concentration
        self.a0_dx = a0_dx            # cm，将用于计算PS

        # 计算自由扩散系数 (cm^2/s)
        self.D_free = diffusion_coefficient(mw)
        # 计算小孔和大孔的反射系数和PS
        self.sigma_small, self.PS_small = self._calc_for_pore(R_SMALL)
        self.sigma_large, self.PS_large = self._calc_for_pore(R_LARGE)

    def _calc_for_pore(self, r_pore):
        """计算给定孔半径下的反射系数和PS"""
        lambda_val = self.radius / r_pore
        A_A0, sigma = hindrance_factors(lambda_val)
        # PS = D * (A0/Δx) * (A/A0)  (文献公式)
        # 注意单位：D (cm^2/s), A0/Δx (cm), 得到 ml/min
        # 1 cm^2/s = 60 ml/min, 但 D 单位是 cm^2/s, 乘以 cm 得 cm^3/s = ml/s
        # 再 *60 => ml/min
        PS = self.D_free * self.a0_dx * A_A0 * 60.0   # ml/min
        return sigma, PS

    def apply_table1_ps(self, a0_dx_cm):
        """
        用 Table 1 的 PS（ml/min）按 A0/Δx 缩放替换小孔/大孔 PS；大孔分一小部分以符合双路径 Patlak。
        肌酐、β2m 等未在表 1 单列的溶质保持孔隙理论值。
        """
        table = {
            "urea": TABLE1_PS_UREA_ML_MIN,
            "creatinine": TABLE1_PS_CREATININE_ML_MIN,
            "glucose": TABLE1_PS_GLUCOSE_ML_MIN,
            "sodium": TABLE1_PS_NA_ML_MIN,
        }
        if self.name not in table:
            return
        scale = float(a0_dx_cm) / TABLE1_PS_REF_A0_DX_CM
        pt = table[self.name] * scale
        fs, fl = 0.90, 0.10
        self.PS_small = max(pt * fs, 1e-9)
        self.PS_large = max(pt * fl, 1e-9)


def clinical_to_mmol_per_ml(solute_name, conc):
    """临床浓度 → 模型状态变量浓度 (mmol/mL)。见 mmc2 词汇表 C_P,i (mmol/mL)。"""
    if conc is None:
        return 0.0
    if solute_name == "creatinine":
        return float(conc) * 1e-6
    if solute_name == "beta2m":
        mw = SOLUTE_PROPERTIES["beta2m"]["mw"]
        return float(conc) / float(mw) / 1000.0
    return float(conc) / 1000.0


def create_solute(solute_name, plasma_conc, dialysate_conc=0.0, a0_dx=25000.0, use_table1_ps=False):
    """plasma/dialysate 为临床单位：尿素等 mmol/L，肌酐 μmol/L，β2m mg/L。
    use_table1_ps=True 时尿素/肌酐/葡萄糖/钠的 PS 按 Table 1 与 A0/Δx 缩放。"""
    props = SOLUTE_PROPERTIES[solute_name]
    p = clinical_to_mmol_per_ml(solute_name, plasma_conc)
    d = clinical_to_mmol_per_ml(solute_name, dialysate_conc)
    s = Solute(solute_name, props["mw"], props["radius"], p, d, a0_dx)
    if use_table1_ps:
        s.apply_table1_ps(a0_dx)
    return s


def create_paper_solute_set(a0_dx_cm, use_table1_ps=True):
    """论文 Fig.1–5 用的溶质列表：尿素、肌酐、葡萄糖、钠、β2m（血浆浓度来自 config）。"""
    from config import (
        PLASMA_UREA,
        PLASMA_CREATININE,
        PLASMA_GLUCOSE,
        PLASMA_SODIUM,
        PLASMA_B2M,
        DIALYSATE_NA,
    )

    names = [
        ("urea", PLASMA_UREA),
        ("creatinine", PLASMA_CREATININE),
        ("glucose", PLASMA_GLUCOSE),
        ("sodium", PLASMA_SODIUM),
        ("beta2m", PLASMA_B2M),
    ]
    out = []
    for n, pl in names:
        dial = DIALYSATE_NA if n == "sodium" else 0.0
        out.append(create_solute(n, pl, dial, a0_dx=a0_dx_cm, use_table1_ps=use_table1_ps))
    return out