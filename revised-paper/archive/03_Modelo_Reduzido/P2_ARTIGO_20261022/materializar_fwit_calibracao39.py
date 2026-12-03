#!/usr/bin/env python3
"""Materializa o modelo FWIT de calibracao-39 ja selecionado.

Nao seleciona familias, nao usa E2/reservados e nao executa OPM ou solver.
"""

from __future__ import annotations

import json
from pathlib import Path

from camada2_reservoir import (
    actual_real,
    dataset,
    f_names,
    fit,
    layer1_total_predictor,
    metrics,
    predict_real,
)


HERE = Path(__file__).resolve().parent
OUT = HERE / "P2_FWIT_CALIBRACAO39_MODELO.json"


def main() -> None:
    calibration, development, _ = dataset()
    family = "total_real_linear"
    coefficients, rank = fit(calibration, family, "FWIT")
    total_provider = lambda row: {
        "INJECT1": layer1_total_predictor()(row),
        **{f"INJECT{i}": 0.0 for i in range(2, 9)},
    }
    output = {
        "schema": "p2-fwit-calibration39-v1",
        "status": "CALIBRATION_PROVENANCE_MATERIALIZED_NOT_E4_VALIDATED",
        "family": family,
        "feature_names": f_names(family),
        "coefficients": [float(value) for value in coefficients],
        "fit_n": len(calibration),
        "development_n": len(development),
        "fit_split": "calibration",
        "development_split": "P2-E3; development only; not an independent test",
        "p2_e2_used": False,
        "reserved_sets_used": False,
        "coordinate_system": "rtotal=(sum(realized)-600)/20",
        "metrics_calibration_loo": metrics(calibration, family, "FWIT", coefficients, actual_real),
        "metrics_e3_oracle": metrics(development, family, "FWIT", coefficients, actual_real),
        "metrics_e3_end_to_end": metrics(development, family, "FWIT", coefficients, total_provider),
        "source": {
            "purpose": "provenance of coefficients used for reported calibration-39/E3 metrics",
            "optimization_reference": "P2_CAMADA2_MODELOS.json refit-51 coefficients",
            "script": "camada2_reservoir.py::fit",
        },
    }
    OUT.write_text(json.dumps(output, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(json.dumps(output, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()