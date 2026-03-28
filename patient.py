# patient.py
"""
处理患者输入数据：基本信息、PET结果、24小时尿液
计算转运类型、残余肾功能、钠筛结果等
"""
import json
import numpy as np
from config import V_RESIDUAL, PLASMA_UREA, PLASMA_CREATININE, PLASMA_GLUCOSE, PLASMA_SODIUM, DIALYSATE_NA
from solute import create_solute

class Patient:
    def __init__(self, data):
        self.age = data['age']
        self.gender = data['gender']
        self.height = data['height']   # cm
        self.weight = data['weight']   # kg
        self.bp_sys = data['bp_sys']
        self.bp_dia = data['bp_dia']
        self.pet = data['pet']          # 包含 0h,2h,4h 的透析液浓度
        self.blood_2h = data['blood_2h'] # 2小时血生化
        self.urine_24h = data['urine_24h'] # 24小时尿量和成分

        # 计算分布体积 (Kt/V 用)
        if self.gender == 'male':
            self.V_urea = self.weight * 0.6
        else:
            self.V_urea = self.weight * 0.55

    def compute_transport_type(self):
        """根据PET 2小时 D/P 肌酐确定转运类型"""
        dp_crea_2h = self.pet['2h']['creatinine'] / self.blood_2h['creatinine']
        if dp_crea_2h < 0.6:
            return 'slow', 15000.0   # A0/Δx 低值
        elif dp_crea_2h > 0.8:
            return 'fast', 40000.0
        else:
            return 'average', 25000.0

    def compute_residual_renal_function(self):
        """计算残余肾 Kt/V 和肌酐清除率"""
        # 尿素清除率 (ml/min)
        urea_clear = (self.urine_24h['urea'] * self.urine_24h['volume']) / self.blood_2h['urea']
        # 转换为 L/天，再转换为 /min
        urea_clear_ml_min = urea_clear / 1440.0
        KtV_residual = urea_clear_ml_min * 1440.0 / (self.V_urea * 1000.0)   # V_urea 单位 L
        # 肌酐清除率 (ml/min)
        cr_clear = (self.urine_24h['creatinine'] * self.urine_24h['volume']) / self.blood_2h['creatinine']
        cr_clear_ml_min = cr_clear / 1440.0
        # 标准体表面积校正？此处省略，直接输出
        return KtV_residual, cr_clear_ml_min

    def simulate_sodium_sieving(self):
        """模拟1小时钠沉降（钠浓度变化）"""
        # 需要创建一个单次模拟，使用 1.36% 葡萄糖 2L 留腹1小时
        # 返回 1h 后钠浓度与初始透析液钠浓度的比值
        # 简化：这里直接调用 simulation.single_dwell
        from simulation import single_dwell
        # 构建临时溶质
        solutes = [
            create_solute('sodium', PLASMA_SODIUM, DIALYSATE_NA, a0_dx=25000),
            create_solute('glucose', PLASMA_GLUCOSE, 1.36*10, a0_dx=25000),  # 1.36% 约 13.6 g/L -> mmol/L 换算
        ]
        # 还需要其他溶质？仅钠和葡萄糖即可
        result = single_dwell(solutes, fill_volume=2000, dwell_time=60, 
                              dialysate_composition={'glucose': 13.6})  # 13.6 g/L
        # 提取最后钠浓度
        final_na = result['final_concentrations']['sodium']
        initial_na = DIALYSATE_NA
        sieving_ratio = final_na / initial_na
        return sieving_ratio

    def to_dict(self):
        return {
            'age': self.age,
            'gender': self.gender,
            'height': self.height,
            'weight': self.weight,
            'bp': f"{self.bp_sys}/{self.bp_dia}",
            'transport_type': self.compute_transport_type()[0],
            'residual_KtV': self.compute_residual_renal_function()[0],
            'residual_CrCl': self.compute_residual_renal_function()[1],
            'sodium_sieving_1h': self.simulate_sodium_sieving(),
            'residual_volume': V_RESIDUAL
        }