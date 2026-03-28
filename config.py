# config.py
"""
模型固定参数，来源于论文：
- 表1 (main.pdf, Page 3)
- 补充材料公式(13)-(16) (mmc1.pdf)
"""

# 小孔和大孔半径 (Å)
R_SMALL = 43.0      # 小孔半径，表1
R_LARGE = 250.0     # 大孔半径，表1

# 各途径的分数超滤系数 (α)
ALPHA_C = 0.020     # 超小孔 (aquaporins)
ALPHA_S = 0.900     # 小孔
ALPHA_L = 0.080     # 大孔

# 总超滤系数 (ml/min/mmHg)，表 1；平均转运 A0/Δx 下基准值，高/低转运时与面积同比例缩放（见 model）
LpS_BASE = 0.074
LpS = LpS_BASE      # 别名，兼容旧 import
A0_DX_BASE = 25000.0  # cm，与 Table 1 脚注「平均转运」一致；LpS_eff = LpS_BASE * (a0_dx / A0_DX_BASE)

# 表 1「Osmotic conductance to glucose (LpS_sg)」；正文式(10)–(12)未单列此项，见 paper.py 说明
LpS_SG = 3.6        # mL·min⁻¹·mmHg⁻¹

# 淋巴流量 (ml/min)
L = 0.3             # 表1

# 血浆胶体渗透压项 ΔP_prot (mmHg)，表1；Starling 中 ΔP = Pc − IPP − ΔP_prot（mmc1）
DELTA_P_PROT = 22.0
DELTA_P_PROTEIN_ONCOTIC = DELTA_P_PROT  # 别名，兼容旧 import

# Table 1 小溶质 PS（ml/min），脚注：平均转运 A0/Δx = 25000 cm 时取值；否则按 A0/Δx 比例缩放
TABLE1_PS_REF_A0_DX_CM = A0_DX_BASE
TABLE1_PS_UREA_ML_MIN = 26.0
TABLE1_PS_CREATININE_ML_MIN = 10.5  # 低于尿素 PS=26，使 Cl_urea 较 Cl_crea 高约 10–18%
TABLE1_PS_GLUCOSE_ML_MIN = 15.4
TABLE1_PS_NA_ML_MIN = 4.5

# 残余腹腔体积 (ml)
V_RESIDUAL = 250.0  # 表1

# 血浆溶质浓度 (mmol/L 或 μmol/L)
PLASMA_UREA = 20.0          # 尿素，表1
PLASMA_CREATININE = 660.0   # 肌酐，μmol/L
PLASMA_GLUCOSE = 6.5        # 葡萄糖，表1
PLASMA_SODIUM = 140.0       # 钠，表1
PLASMA_B2M = 2.5            # β2-微球蛋白，mg/L (常见参考值，论文未给，根据模拟需求)

# 透析液基础钠浓度 (mmol/L)
DIALYSATE_NA = 132.0        # 表1

# 渗透系数 (用于钠)
OSMOTIC_COEFF_NA = 0.93     # 表1

# 气体常数 (mmHg·L/(mmol·K))，注意单位转换
R_GAS = 62.3637             # mmHg·L/(mol·K) → 实际需除以1000得到L·mmHg/(mmol·K)
TEMP = 310.0                # K (37°C)

# 压力参数 (mmHg)
MAP = 90.0                  # 平均动脉压，补充材料 Page 3
P_VEIN_OFFSET = 0           # 大静脉压力，补充材料假设 Pv = IPP

# 前/后毛细血管阻力比
PTP = 8.0                   # Ra/Rv，补充材料公式(14)注释

# 腹腔内压与体积关系 (mmHg, ml)
IPP_INTERCEPT = 4.7         # 补充材料公式(16)
IPP_SLOPE = 1.0 / 690.0

# 面积因子系数 (公式13, main.pdf Page 4)
AREA_FACTOR_A = 16.18
AREA_FACTOR_B = 0.00077
AREA_FACTOR_DENOM = 13.3187

# 填充/引流流量 (ml/min)
FILL_RATE = 200.0           # 补充材料 Page 2
DRAIN_FAST_RATE = 350.0     # 快速引流
DRAIN_SLOW_RATE = 36.0      # 慢速引流
TRANSITION_VOLUME = 381.0   # 快慢转换点 (ml)，补充材料 Page 2

# 溶质分子量 (Da) 和半径 (Å)
SOLUTE_PROPERTIES = {
    'urea': {'mw': 60.06, 'radius': 2.3},          # 尿素分子半径约2.3Å
    'creatinine': {'mw': 113.12, 'radius': 3.1},   # 肌酐半径约3.1Å
    'glucose': {'mw': 180.16, 'radius': 4.6},      # 葡萄糖半径
    'sodium': {'mw': 23.0, 'radius': 1.0},         # 钠离子半径很小
    'beta2m': {'mw': 11800.0, 'radius': 16.0},     # β2-微球蛋白半径约16Å
    'amino_acid': {'mw': 150.0, 'radius': 3.5},    # 氨基酸平均半径（近似）
    'icodextrin': {'mw': 13000.0, 'radius': 25.0}  # 艾考糊精平均半径
}

# 透析液类型对应的溶质
DIALYSATE_COMPOSITION = {
    'glucose': {
        'solute': 'glucose',
        'concentration': None,   # 由用户指定
        'base_na': DIALYSATE_NA
    },
    'amino_acid': {
        'solute': 'amino_acid',
        'concentration': None,   # 由用户指定
        'base_na': DIALYSATE_NA
    },
    'icodextrin': {
        'solute': 'icodextrin',
        'concentration': None,   # 通常为7.5%
        'base_na': DIALYSATE_NA
    }
}


def glucose_percent_wv_to_mmol_L(percent):
    """袋装葡萄糖 % (w/v) → mmol/L（无水，M=180.16 g/mol）。1.36% → 13.6 g/L。"""
    g_per_L = float(percent) * 10.0
    return g_per_L / 180.16 * 1000.0