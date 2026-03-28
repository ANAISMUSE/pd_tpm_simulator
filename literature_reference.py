# literature_reference.py
"""
Öberg & Rippe, Kidney Int Rep (2017) 2:943–951（main.pdf）及补充材料 mmc1(1).pdf、词汇表 mmc2(1).pdf。
本模块供 CLI / 测试时打印「公式原文 + 文献位置」，不做数值计算。
"""

PAPER = "Öberg CM, Rippe B. Optimizing Automated Peritoneal Dialysis Using an Extended 3-Pore Model. Kidney Int Rep. 2017;2(6):943-951."

FORMULAE_MAIN = """
【式 (1)】腹腔内体积变化
  dV_D/dt = J_v,C + J_v,S + J_v,L − L + J_fill − J_drain
  位置：main.pdf，第 2 页（正文 “equation 1” 段）

【式 (2)】腹腔内溶质浓度
  dC_D,i/dt = (J_s,S,i + J_s,L,i)/V_D − C_D,i (J_v,C+J_v,S+J_v,L+J_fill)/V_D + C_B,i J_fill/V_D
  位置：main.pdf，第 2 页

【式 (3)(4)】贮液袋（新鲜透析液 / 引流液）浓度与体积
  dC_B,i/dt = (J_drain C_D,i − J_fill C_B,i)/V_B − (C_B,i/V_B) dV_B/dt ，  dV_B/dt = −J_fill + J_drain
  位置：main.pdf，第 2–3 页

【式 (5)–(8)】初值：V_D(0)=V_r，C_D,i(0)=C_P,i，C_B,i(0)=C_I,i，V_B(0)=V_I
  位置：main.pdf，第 3 页

【式 (8)(9)】Patlak 溶质通量（小孔 S、大孔 L）
  位置：main.pdf，第 3 页；Pélet 数定义同页

【式 (10)–(12)】Starling 体积流（超小孔 C / 小孔 S / 大孔 L）
  J_v,C = α_C LpS [ΔP − RT Σ φ_i (C_P,i − C_D,i)]  （超小孔反射系数取 1）
  J_v,S、J_v,L 求和中为 φ_i σ_S,i、φ_i σ_L,i
  位置：main.pdf，第 3–4 页

【式 (13)】面积因子 a_f（同时乘在所有 PS 与 LpS 上）
  a_f = 16.18 (1 − exp(−0.00077 V_D(t))) / 13.3187
  位置：main.pdf，第 4 页（Keshavia et al. 引用处）
"""

FORMULAE_SUPPLEMENT = """
【补充材料】四阶 Runge–Kutta 离散及时间步
  Δt = 0.001 min；目标为每周期引流体积误差 < 0.1 mL
  位置：mmc1(1).pdf，第 1–2 页

【填充 / 引流】J_fill = 200 mL/min；快相 J_drain = 350、慢相 36 mL/min；
  快慢转换点（breakpoint）腹腔体积 381 mL
  位置：mmc1(1).pdf，第 2 页

【式 (14)–(16)】毛细血管压与腹腔内压（mmc1）
  P_c = f_Rv·MAP + f_Ra·P_v ，  ΔP = P_c − IPP ，  IPP = 4.7 + V_D/690
  PTP = R_a/R_v = 8；MAP = 90 mmHg；假设 P_v = IPP
  注意：Table 1 的 Δp_prot（22 mmHg）在 mmc1 式(15) 单列中未写出；与 Rippe 系 TPM 常用写法一致时，
  净驱动压取 P_c − IPP − Δp_prot 并与式(10)–(12) 中晶体渗透项并列（见 model._hydrostatic_gradient）。
"""

TABLE1_LOCATION = "main.pdf，第 3 页，Table 1（三孔模型参数：孔半径、α_C/α_S/α_L、LpS、L、V_r、血浆浓度、φ_Na、淋巴流等）"

DEVIATIONS_NOTE = """
【与正文/表 1 的对齐说明（见 paper.py 集中常量与引用）】
1) 血浆肌酐：表 1 印为 “mmol/l” 数值 660；实现按 μmol/L 解释（config.PLASMA_CREATININE）。
2) LpS_sg（表 1）：正文式(10)–(12)仅用总 LpS 与 α；未并联独立葡萄糖渗透通道（config.LpS_SG 仅作文献常数备案）。
3) 默认模拟溶质集为尿素、肌酐、葡萄糖、钠、β2m；表 1 另列磷酸盐 PS 等，未纳入默认列表（可扩展）。
4) 清除率：正文摘要 + mmc1 的 ET（充液+留腹+引流）；实现为 Cl = M_B/(C_P·ET)，C_P 为 mmol/mL（mmc2）。
5) 连续多周期：周期间不传递上一周期末腹腔状态（正文 IPD 独立周期设定下与图示一致时的简化）。
6) 数值：mmc1 推荐 Δt=0.001 min（留腹/引流）；充液可用更小 dt_fill；RK 后非负截断见代码注释。
7) 词汇表 mmc2 中 J_s,S 与 J_s,L 行与正文式(8)(9) 小/大孔下标对调，以正文为准。
8) LpS：与 A0/Δx 同比例缩放（高转运膜面积更大时总水力传导增加），见 model.ThreePoreModel 与 config.LpS_BASE。
9) 肌酐 PS：Table 1 量级介于尿素与更大分子之间，config.TABLE1_PS_CREATININE_ML_MIN 与尿素 PS 一并按 A0/Δx 缩放。
"""


def print_literature(show_deviations=True):
    print(PAPER)
    print("\n【paper.py】论文引用、表 1 常数副本、mmc2 单位与清除率定义已集中维护。\n")
    print(FORMULAE_MAIN)
    print(FORMULAE_SUPPLEMENT)
    print(f"\n【表 1】{TABLE1_LOCATION}\n")
    print("【词汇表 / 符号】mmc2(1).pdf（Glossary：J_fill、PS、Pe、α、σ 等）\n")
    if show_deviations:
        print(DEVIATIONS_NOTE)


def print_config_table1_values():
    """打印 config.py 中与 Table 1 对应的实现取值（便于与 main.pdf 第 3 页核对）。"""
    import config as c
    print("\n=== 与 Table 1 / 补充材料一致的实现常量（config.py）===\n")
    rows = [
        ("小孔半径 r_s (Å)", c.R_SMALL, "Table 1"),
        ("大孔半径 r_L (Å)", c.R_LARGE, "Table 1"),
        ("α_S, α_C, α_L", f"{c.ALPHA_S}, {c.ALPHA_C}, {c.ALPHA_L}", "Table 1"),
        ("LpS (ml/min/mmHg)", c.LpS, "Table 1"),
        ("淋巴流 L (ml/min)", c.L, "Table 1"),
        ("残余体积 V_r (ml)", c.V_RESIDUAL, "Table 1"),
        ("血浆尿素 (mmol/L)", c.PLASMA_UREA, "Table 1"),
        ("血浆肌酐（代码按 μmol/L）", c.PLASMA_CREATININE, "Table 1 印为 mmol/l，见偏差说明"),
        ("血浆葡萄糖 (mmol/L)", c.PLASMA_GLUCOSE, "Table 1"),
        ("血浆钠 (mmol/L)", c.PLASMA_SODIUM, "Table 1"),
        ("透析液钠 (mmol/L)", c.DIALYSATE_NA, "Table 1"),
        ("φ_Na", c.OSMOTIC_COEFF_NA, "Table 1"),
        ("R·T 用 R_GAS/1000×T", f"{c.R_GAS}, T={c.TEMP}K", "main.pdf 式(10)–(12)"),
        ("MAP (mmHg)", c.MAP, "mmc1 第 3 页"),
        ("PTP = Ra/Rv", c.PTP, "mmc1 式(14) 注释"),
        ("IPP = 4.7 + V_D/690", f"intercept={c.IPP_INTERCEPT}, slope={c.IPP_SLOPE}", "mmc1 式(16)"),
        ("式(13) a_f 系数", f"A={c.AREA_FACTOR_A}, B={c.AREA_FACTOR_B}, denom={c.AREA_FACTOR_DENOM}", "main.pdf 第 4 页"),
        ("J_fill, 快/慢引流, 转换体积", f"{c.FILL_RATE}, {c.DRAIN_FAST_RATE}/{c.DRAIN_SLOW_RATE}, {c.TRANSITION_VOLUME} ml", "mmc1 第 2 页"),
        ("Δp_prot (mmHg)", getattr(c, "DELTA_P_PROT", c.DELTA_P_PROTEIN_ONCOTIC), "Table 1 + model Starling"),
        ("LpS_sg (表 1, 未并入式10–12)", getattr(c, "LpS_SG", "—"), "Table 1, 见 paper.NOT_IMPLEMENTED_NOTE"),
    ]
    for label, val, ref in rows:
        print(f"  {label}: {val}  ← {ref}")
    print()
