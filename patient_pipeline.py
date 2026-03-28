# patient_pipeline.py
"""
合成病例与 JSON 加载；核心建模类见 patient.PatientPDModeling。
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict

from config import V_RESIDUAL

# 供 demo / 图表脚本引用
from patient import PatientPDModeling  # noqa: F401


def load_patient_dict(path: str | Path) -> dict:
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def synthetic_patient_template(
    name: str,
    dp_crea_2h: float,
    blood_crea: float = 10.0,
) -> Dict[str, Any]:
    dial_2h_crea = dp_crea_2h * blood_crea
    dial_4h_crea = min(dial_2h_crea + 1.5, blood_crea * 0.99)
    return {
        "label": name,
        "age": 58,
        "gender": "male",
        "height": 172,
        "weight": 72,
        "bp_sys": 125,
        "bp_dia": 78,
        "use_bp_for_map": False,
        "v_residual_ml": V_RESIDUAL,
        "pet": {
            "0h": {"creatinine": 0.0, "glucose": 0.0, "urea": 0.0},
            "2h": {"creatinine": dial_2h_crea, "glucose": 55.0, "urea": 8.0},
            "4h": {"creatinine": dial_4h_crea, "glucose": 50.0, "urea": 12.0},
        },
        "blood_2h": {
            "creatinine": blood_crea,
            "urea": 20.0,
            "glucose": 6.5,
            "sodium": 140.0,
        },
        "urine_24h": {"volume": 800, "urea": 200.0, "creatinine": 8.0},
    }


DEMO_PATIENTS_THREE_TRANSPORT = {
    "slow": synthetic_patient_template("slow", 0.50),
    "average": synthetic_patient_template("average", 0.70),
    "fast": synthetic_patient_template("fast", 0.95),
}
