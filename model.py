# model.py
"""
实现三孔模型微分方程（公式1-4，8-13）及4阶Runge-Kutta求解（补充材料）
"""
import numpy as np
from config import (
    ALPHA_C, ALPHA_S, ALPHA_L, LpS_BASE, A0_DX_BASE, L, V_RESIDUAL,
    R_GAS, TEMP, MAP, PTP, P_VEIN_OFFSET,
    IPP_INTERCEPT, IPP_SLOPE, AREA_FACTOR_A, AREA_FACTOR_B, AREA_FACTOR_DENOM,
    OSMOTIC_COEFF_NA,
    FILL_RATE, DRAIN_FAST_RATE, DRAIN_SLOW_RATE, TRANSITION_VOLUME,
    DELTA_P_PROT,
)

class ThreePoreModel:
    def __init__(self, solutes, residual_volume=V_RESIDUAL, map_mmHg=None, a0_dx_cm=None):
        """
        solutes: list of Solute 对象
        residual_volume: 残余腹腔体积 (ml)
        map_mmHg: 平均动脉压 (mmHg)；None 时用 mmc1 假定 MAP=90
        a0_dx_cm: 腹膜 A0/Δx (cm)；None 时用 A0_DX_BASE。LpS 与有效膜面积同比例缩放。
        """
        self.solutes = solutes
        self.Vr = residual_volume
        self._map_mmHg = float(MAP if map_mmHg is None else map_mmHg)
        adx = float(A0_DX_BASE if a0_dx_cm is None else a0_dx_cm)
        self._a0_dx_cm = adx
        self._LpS_scaled = LpS_BASE * (adx / A0_DX_BASE)

    def _area_factor(self, Vd):
        """面积因子，公式(13)"""
        if Vd <= 0:
            return 1.0
        return AREA_FACTOR_A * (1 - np.exp(-AREA_FACTOR_B * Vd)) / AREA_FACTOR_DENOM

    def _capillary_pressure(self, ipp):
        """毛细血管压，公式(14)-(15)"""
        # 前/后阻力分数
        fRa = PTP / (PTP + 1)
        fRv = 1 - fRa
        Pc = fRv * MAP + fRa * P_VEIN_OFFSET   # 公式(14)，但实际 P_VEIN_OFFSET = ipp? 补充材料假设 Pv = IPP
        # 根据补充材料，作者假设 Pv = IPP，因此修正：
        Pc = fRv * self._map_mmHg + fRa * ipp
        return Pc

    def _hydrostatic_gradient(self, Vd):
        """净静水压梯度 ΔP = Pc − IPP − ΔP_prot，对齐公式(10)–(12) 与 mmc1。"""
        ipp = IPP_INTERCEPT + IPP_SLOPE * Vd   # 公式(16)
        Pc = self._capillary_pressure(ipp)
        return Pc - ipp - DELTA_P_PROT

    def _starling_flow(self, Vd, solute_concs):
        """
        计算各途径的体积流量 (ml/min)
        公式(10)-(12)
        """
        deltaP = self._hydrostatic_gradient(Vd)
        af = self._area_factor(Vd)
        LpS_eff = self._LpS_scaled * af
        # 计算小分子渗透压梯度（包含所有溶质）
        # 注意：超小孔只对小分子（水）有渗透压，反射系数 = 1，但公式(10)中使用了phi_i和反射系数？
        # 实际上公式(10)使用了σ=1，因为超小孔只允许水通过，反射系数对所有溶质=1
        # 公式(10)-(12)的求和项是对所有溶质
        osmotic_pressure = 0.0
        for solute, conc in zip(self.solutes, solute_concs):
            # 渗透压系数phi_i，对于电解质如NaCl需要校正，这里简单使用钠的phi
            phi = 1.0
            if solute.name == 'sodium':
                phi = OSMOTIC_COEFF_NA
            # 反射系数：小孔用solute.sigma_small，大孔用solute.sigma_large，超小孔用1
            sigma_c = 1.0   # 超小孔对所有溶质反射系数=1
            sigma_s = solute.sigma_small
            sigma_l = solute.sigma_large
            # 注意：血浆浓度是常数，公式中C_P,i - C_D,i
            conc_grad = solute.plasma - conc
            osmotic_pressure += phi * sigma_c * conc_grad   # 用于超小孔
            # 对于小孔和大孔，在各自公式中分别计算，所以这里只准备值，不在总和中混合
            # 实际公式(10)-(12)分别有各自的求和，我们拆开计算
        # 重新按途径分别计算渗透压梯度
        # 超小孔
        onc_c = 0.0
        onc_s = 0.0
        onc_l = 0.0
        # 状态 C 为 mmol/mL；与 config 中 R_GAS（L·mmHg/(mol·K)）及 Table 1（mmol/L）配合时，
        # 渗透项采用 (R·T/1000)·ΣφσΔC，ΔC 以 mmol/L 表示（见原 config 注释）。
        for solute, conc in zip(self.solutes, solute_concs):
            phi = 1.0
            if solute.name == 'sodium':
                phi = OSMOTIC_COEFF_NA
            grad_mmol_L = (solute.plasma - conc) * 1000.0
            onc_c += phi * 1.0 * grad_mmol_L
            onc_s += phi * solute.sigma_small * grad_mmol_L
            onc_l += phi * solute.sigma_large * grad_mmol_L

        rt_osm = R_GAS * TEMP / 1000.0
        JvC = ALPHA_C * LpS_eff * (deltaP - rt_osm * onc_c)
        JvS = ALPHA_S * LpS_eff * (deltaP - rt_osm * onc_s)
        JvL = ALPHA_L * LpS_eff * (deltaP - rt_osm * onc_l)
        return JvC, JvS, JvL

    def _patlak_flow(self, Jv, sigma, PS, plasma, dialysate):
        """
        Patlak 溶质流量，公式(8)–(9)。Pe = Jv(1−σ)/PS；Js>0 为血液→腹腔。
        使用 e^(−Pe) 形式；|Pe|→0 退化为 Fick：PS(Cp−Cd)。
        """
        if abs(Jv) < 1e-9:
            return PS * (plasma - dialysate)
        Pe = Jv * (1 - sigma) / PS
        if Pe > 50:
            return Jv * (1 - sigma) * plasma
        if Pe < -50:
            return Jv * (1 - sigma) * dialysate
        exp_m = np.exp(-Pe)
        return Jv * (1 - sigma) * (plasma - dialysate * exp_m) / (1.0 - exp_m)

    def derivatives(self, t, state):
        """
        计算微分方程组 d(VD)/dt, d(C_D,i)/dt, d(C_B,i)/dt
        state = [VD, C_D1, C_D2, ..., C_DN, VB, C_B1, C_B2, ..., C_BN]
        """
        n_sol = len(self.solutes)
        VD = state[0]
        CD = state[1:1+n_sol]
        VB = state[1+n_sol]
        CB = state[1+n_sol+1:]

        # 当前是否有填充/引流？根据外部调用者传入的 Jfill, Jdrain 来决定
        # 但此处不知道外部流量，我们通过类属性来传递
        if not hasattr(self, '_Jfill'):
            self._Jfill = 0.0
        if not hasattr(self, '_Jdrain'):
            self._Jdrain = 0.0
        Jfill = self._Jfill
        Jdrain = self._Jdrain

        # 体积流量
        JvC, JvS, JvL = self._starling_flow(VD, CD)
        # 淋巴流 (ml/min)
        Jv_total = JvC + JvS + JvL - L + Jfill - Jdrain

        # 溶质流量
        dCD = []
        dCB = []
        af = self._area_factor(VD)
        for i, solute in enumerate(self.solutes):
            cd_raw = float(CD[i])
            cb_raw = float(CB[i])
            cd_patlak = max(cd_raw, 0.0)
            cb_patlak = max(cb_raw, 0.0)
            # 小孔和大孔溶质流量；PS 同乘 af（main.pdf 式(13) 及文段说明）
            JsS = self._patlak_flow(JvS, solute.sigma_small, solute.PS_small * af, solute.plasma, cd_patlak)
            JsL = self._patlak_flow(JvL, solute.sigma_large, solute.PS_large * af, solute.plasma, cd_patlak)
            Js_total = JsS + JsL

            # 公式(2)；对流稀释项用 max(C_D,0)，避免充液相数值负浓度导致非物理反馈
            cd_conv = max(0.0, cd_raw)
            cb_conv = max(0.0, cb_raw)
            if VD > 0:
                term1 = (Js_total) / VD
                term2 = cd_conv * (JvC + JvS + JvL + Jfill) / VD
                term3 = (cb_conv * Jfill) / VD
                dCD_i = term1 - term2 + term3
            else:
                dCD_i = 0.0

            # 公式(3) 和 (4) 用于 reservoir
            if VB > 0:
                dCB_i = (Jdrain * cd_conv - Jfill * cb_conv) / VB - cb_conv * (Jdrain - Jfill) / VB
            else:
                dCB_i = 0.0

            dCD.append(dCD_i)
            dCB.append(dCB_i)

        dVB = -Jfill + Jdrain

        return [Jv_total] + dCD + [dVB] + dCB

    def solve_phase(self, t_start, t_end, initial_state, Jfill, Jdrain, dt=0.001):
        """
        在给定填充/引流流量下，用RK4求解一段时间
        """
        self._Jfill = Jfill
        self._Jdrain = Jdrain
        state = np.array(initial_state, dtype=float)
        t = t_start
        times = [t]
        states = [state.copy()]

        while t < t_end - 1e-9:
            dt_cur = min(dt, t_end - t)
            k1 = self._rk4_step(t, state, dt_cur)
            t += dt_cur
            state += k1
            times.append(t)
            states.append(state.copy())
        return times, states

    def _rk4_step(self, t, state, dt):
        """单步RK4"""
        n = len(state)
        k1 = self._derivatives(t, state)
        k2 = self._derivatives(t + dt/2, state + dt/2 * k1)
        k3 = self._derivatives(t + dt/2, state + dt/2 * k2)
        k4 = self._derivatives(t + dt, state + dt * k3)
        return (k1 + 2*k2 + 2*k3 + k4) * dt / 6.0

    def _derivatives(self, t, state):
        """包装derivatives方法"""
        return np.array(self.derivatives(t, state))

    def _subsample_dwell_trace(self, times_dwell, states_dwell, n_sol, max_points):
        """均匀下采样留腹相轨迹，供绘图（避免百万级点）。"""
        if max_points <= 0 or not times_dwell:
            return None
        t = np.asarray(times_dwell, dtype=float)
        s = np.asarray(states_dwell, dtype=float)
        n = len(t)
        if n <= max_points:
            idx = np.arange(n, dtype=int)
        else:
            idx = np.unique(np.linspace(0, n - 1, max_points, dtype=int))
        vd = s[idx, 0]
        cd = s[idx, 1 : 1 + n_sol]
        return {"t_dwell_min": t[idx], "V_D_ml": vd, "C_D": cd}

    def simulate_cycle(self, fill_volume, dwell_time, dialysate_composition,
                       fill_rate=FILL_RATE, drain_fast_rate=DRAIN_FAST_RATE,
                       drain_slow_rate=DRAIN_SLOW_RATE, trans_vol=TRANSITION_VOLUME,
                       dt_fill=0.0002, dt_dwell_drain=0.001,
                       dwell_trace_max_points=0):
        """
        模拟单个循环：填充 -> 留腹 -> 引流
        返回各阶段的时间序列和最终结果
        """
        n_sol = len(self.solutes)
        # 初始状态：腹腔内残余体积 + 溶质浓度为血浆浓度（或上次残留）
        # 假设初始腹腔内液体为血浆浓度
        initial_VD = self.Vr
        initial_CD = [solute.plasma for solute in self.solutes]
        initial_VB = fill_volume   # 新鲜透析液体积
        initial_CB = [solute.dialysate_init for solute in self.solutes]  # 透析液浓度

        # 调整：透析液类型可能修改初始浓度，这里假设dialysate_composition已设定好
        # 实际上，我们需从外部传入具体浓度，此处简化，由调用者设定好solute.dialysate_init

        state = [initial_VD] + initial_CD + [initial_VB] + initial_CB

        # 1. 填充阶段 (Jfill = fill_rate, Jdrain=0)
        t_fill = fill_volume / fill_rate if fill_rate > 0 else 0
        times_fill, states_fill = self.solve_phase(
            0, t_fill, state, Jfill=fill_rate, Jdrain=0, dt=dt_fill
        )
        state = np.array(states_fill[-1], dtype=float, copy=True)
        # 留腹起点：充盈后腹腔浓度 = (Vr·Cp + Vfill·Ci)/(Vr+Vfill)，对齐公式(5)–(8)
        V_after_fill = self.Vr + fill_volume
        state[0] = V_after_fill
        vb_idx = 1 + n_sol
        state[vb_idx] = 0.0
        for i, solute in enumerate(self.solutes):
            state[1 + i] = (
                self.Vr * solute.plasma + fill_volume * solute.dialysate_init
            ) / V_after_fill

        # 2. 留腹阶段 (Jfill=0, Jdrain=0)
        times_dwell, states_dwell = self.solve_phase(
            0, dwell_time, state, Jfill=0, Jdrain=0, dt=dt_dwell_drain
        )
        state = states_dwell[-1]

        # 3. 引流阶段：根据当前腹腔体积决定快慢引流
        # 引流开始时的体积
        V_start = state[0]
        # 引流流量切换点
        # 快速引流直到体积降至 trans_vol，然后慢速引流到 V_residual
        drain_phase_times = []
        drain_phase_states = []
        t_drain = 0.0
        # 快速引流
        if V_start > trans_vol:
            t_drain_fast = (V_start - trans_vol) / drain_fast_rate
            times_fast, states_fast = self.solve_phase(
                0, t_drain_fast, state, Jfill=0, Jdrain=drain_fast_rate, dt=dt_dwell_drain
            )
            drain_phase_times.extend(times_fast)
            drain_phase_states.extend(states_fast)
            state = states_fast[-1]
            t_drain += float(times_fast[-1])
        # 慢速引流
        V_cur = state[0]
        if V_cur > self.Vr:
            t_drain_slow = (V_cur - self.Vr) / drain_slow_rate
            times_slow, states_slow = self.solve_phase(
                0, t_drain_slow, state, Jfill=0, Jdrain=drain_slow_rate, dt=dt_dwell_drain
            )
            drain_phase_times.extend(times_slow)
            drain_phase_states.extend(states_slow)
            state = states_slow[-1]
            t_drain += float(times_slow[-1])

        t_fill_m = float(times_fill[-1])
        t_dwell_m = float(times_dwell[-1])
        meta = {
            "t_fill_min": t_fill_m,
            "t_dwell_min": t_dwell_m,
            "t_drain_min": t_drain,
            "t_exchange_min": t_fill_m + t_dwell_m + t_drain,
            "vd_end_dwell_ml": float(states_dwell[-1][0]),
            "vd_start_dwell_ml": float(V_after_fill),
        }
        if dwell_trace_max_points > 0:
            meta["dwell_trace"] = self._subsample_dwell_trace(
                times_dwell, states_dwell, n_sol, dwell_trace_max_points
            )
        return state, meta