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

【式 (14)–(16)】毛细血管压与腹腔内压
  P_c = f_Rv·MAP + f_Ra·P_v ，  ΔP = P_c − IPP ，  IPP = 4.7 + V_D/690
  PTP = R_a/R_v = 8；MAP = 90 mmHg；假设 P_v = IPP
  位置：mmc1(1).pdf，第 3 页
"""

TABLE1_LOCATION = "main.pdf，第 3 页，Table 1（三孔模型参数：孔半径、α_C/α_S/α_L、LpS、L、V_r、血浆浓度、φ_Na、淋巴流等）"

DEVIATIONS_NOTE = """
【与正文/表 1 的差异说明（本代码实现）】
1) 表 1 中血浆肌酐印为 “mmol/l” 数值 660；临床与模拟常用 μmol/L。本程序按 μmol/L 解释 660（若为 mmol/L 则物理上不合理）。
2) 表 1 另列 “Osmotic conductance to glucose (LpS_sg)” 等；Starling 主方程 (10)–(12) 使用总 LpS 与 α 分配。本实现未单独增加与 LpS_sg 平行的第二套渗透通道系数（若需与某版商用软件完全一致，需对照原始仿真代码）。
3) 正文指出 PS 可按表 1 固定值或按孔隙理论 PS = D·(A0/Δx)·(A/A0) 计算；本程序对溶质 PS/σ 采用简化孔隙理论（solute.py），未逐项锁定表 1 中葡萄糖 15.4、尿素 26.0、钠 4.5 ml/min 的固定数（平均转运、缩放规则见表 1 脚注）。
4) 表 1 中 Δp_prot（胶体渗透压项）在摘录的 Starling 公式 (10)–(12) 中未以独立项出现；本实现与正文给出的 (10)–(12) 形式一致，未另加蛋白项。
5) β2-微球蛋白血浆浓度：表 1 未单独列出；config 中为便于中分子曲线使用的占位值，可经 JSON 参数覆盖。
6) 连续多周期：simulation.continuous_24h 当前各周期间不传递上一周期末腹腔状态（代码内注释已说明）；与 “真实连续夜间透析” 有差别，属建模简化而非正文公式错误。
7) 数值实现：补充材料写 Δt=0.001 min；充液阶段方程刚性强，solve_phase 对填充相默认用略更小步长 dt_fill=0.0002，且在每步 RK 后将 C_D、C_B 截断为非负，与解析式 (2)–(4) 在 C<0 时非严格等价，用于避免非物理发散。
8) 溶质临床浓度与状态变量：mmc2 中 C 为 mmol/mL，Table 1 为 mmol/L（肌酐 μmol/L 等）；create_solute 中做换算；Starling 中渗透求和为 (R·T/1000)·ΣφσΔC，ΔC 由 (C_P−C_D) 换算为 mmol/L（×1000）。
"""


def print_literature(show_deviations=True):
    print(PAPER)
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
    ]
    for label, val, ref in rows:
        print(f"  {label}: {val}  ← {ref}")
    print()
