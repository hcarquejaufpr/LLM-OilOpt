#!/usr/bin/env python3
"""Registra hashes e versoes da especificacao P2 congelada.

Manifesto deterministico: nao inclui horario de geracao nem executa modelos.
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy


HERE = Path(__file__).resolve().parent
OUT = HERE / "P2_CONGELAMENTO_MANIFESTO.json"
FILES = [
    "camada1_derating.py",
    "camada2_reservoir.py",
    "materializar_fwit_calibracao39.py",
    "gerar_pwl_sos2_milp.py",
    "P2_CAMADA1_MODELOS.json",
    "P2_CAMADA2_MODELOS.json",
    "P2_FWIT_CALIBRACAO39_MODELO.json",
    "P2_PWL_SOS2_MILP_ESPECIFICACAO.json",
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    missing = [name for name in FILES if not (HERE / name).is_file()]
    if missing:
        raise FileNotFoundError(", ".join(missing))
    manifest = {
        "schema": "p2-freeze-manifest-v1",
        "status": "CONTINUOUS_ARCHITECTURE_METHODOLOGICALLY_FROZEN_NOT_PHYSICALLY_VALIDATED",
        "architecture": "requested -> realized -> FOPT/FWIT",
        "e3_status": "development_only",
        "e4_status": "closed",
        "new_opm_simulation": False,
        "new_solver_run": False,
        "new_llm_run": False,
        "selection_reopened": False,
        "runtime": {
            "python": sys.version,
            "platform": platform.platform(),
            "numpy": numpy.__version__,
        },
        "artifacts": {name: {"sha256": sha256(HERE / name), "path": name} for name in FILES},
    }
    OUT.write_text(json.dumps(manifest, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()