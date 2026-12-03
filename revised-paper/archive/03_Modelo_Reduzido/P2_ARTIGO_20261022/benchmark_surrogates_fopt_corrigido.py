#!/usr/bin/env python3
"""Auditoria corrigida do benchmark FOPT RSM versus RBF.

Usa somente 39 casos de calibracao para ajuste e selecao de smoothing.
Os 12 casos P2-E3 sao usados apenas como validacao de desenvolvimento.
Nao le E2, P2R01-P2R08 ou C037-C044.

A RBF cubica e implementada como polyharmonic spline global com grau
polinomial 1 e condicoes de momento, e comparada independentemente com
scipy.interpolate.RBFInterpolator.
"""
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.interpolate import RBFInterpolator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S2W = ROOT / "03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv"
S2R = ROOT / "03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/resultados_casos.csv"
E1W = HERE / "P2_E1_REQUESTED_VS_REALIZED.csv"
E1R = HERE / "P2_E1_RESULTADOS.csv"
E3W = HERE / "P2_E3_REQUESTED_VS_REALIZED.csv"
E3R = HERE / "P2_E3_RESULTADOS.csv"
OLD_SCRIPT = HERE / "benchmark_surrogates_fopt.py"
OUT = HERE / "P2_BENCHMARK_SURROGATES_FOPT_CORRIGIDO.json"
OUTCSV = HERE / "P2_BENCHMARK_SURROGATES_FOPT_CORRIGIDO.csv"
PREDCSV = HERE / "P2_BENCHMARK_SURROGATES_FOPT_PREDICOES_CORRIGIDO.csv"

FORBIDDEN = {f"P2R{i:02d}" for i in range(1, 9)} | {f"C{i:03d}" for i in range(37, 45)}
SMOOTHING_GRID = [0.0, 1e-8, 1e-6, 1e-4, 1e-2, 1e-1, 1.0, 10.0]


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def readcsv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def group_wells(path, stage2=False):
    out = {}
    for row in readcsv(path):
        if stage2 and row["role"] not in ("CALIBRACAO", "ADAPTATIVO"):
            continue
        case_id = row["case_id"]
        if case_id in FORBIDDEN:
            raise RuntimeError(f"reserved leaked: {case_id}")
        if case_id in out and row["well"] in out[case_id]:
            raise RuntimeError(f"duplicate well: {case_id}/{row['well']}")
        case = out.setdefault(case_id, {"case_id": case_id})
        well = int(row["well"].replace("INJECT", ""))
        case[f"q{well}"] = float(row["requested_m3_d"] if stage2 else row["requested"])
    return out


def responses(path, stage2=False):
    out = {}
    for row in readcsv(path):
        if stage2 and row["role"] not in ("CALIBRACAO", "ADAPTATIVO"):
            continue
        case_id = row["case_id"]
        if case_id in FORBIDDEN:
            raise RuntimeError(f"reserved leaked: {case_id}")
        if case_id in out:
            raise RuntimeError(f"duplicate response: {case_id}")
        out[case_id] = float(row["FOPT_final"])
    return out


def assemble():
    stage2_cases = group_wells(S2W, True)
    e1_cases = group_wells(E1W, False)
    overlap = set(stage2_cases) & set(e1_cases)
    if overlap:
        raise RuntimeError(f"calibration case overlap: {sorted(overlap)}")
    cases = dict(stage2_cases)
    cases.update(e1_cases)

    stage2_y = responses(S2R, True)
    e1_y = responses(E1R, False)
    y = dict(stage2_y)
    overlap_y = set(stage2_y) & set(e1_y)
    if overlap_y:
        raise RuntimeError(f"calibration response overlap: {sorted(overlap_y)}")
    y.update(e1_y)

    development = group_wells(E3W, False)
    development_y = responses(E3R, False)
    calibration_ids = sorted(cases)
    development_ids = sorted(development)
    if len(calibration_ids) != 39 or len(development_ids) != 12:
        raise RuntimeError(f"unexpected split: calibration={len(calibration_ids)}, E3={len(development_ids)}")
    if set(calibration_ids) & set(development_ids):
        raise RuntimeError("calibration and E3 overlap")
    return (
        calibration_ids,
        [cases[case_id] for case_id in calibration_ids],
        np.array([y[case_id] for case_id in calibration_ids]),
        development_ids,
        [development[case_id] for case_id in development_ids],
        np.array([development_y[case_id] for case_id in development_ids]),
    )


def vec(case):
    return np.array([case[f"q{i}"] for i in range(2, 9)], dtype=float)


def standardize(x, mu=None, sd=None):
    if mu is None:
        mu = x.mean(0)
    if sd is None:
        sd = x.std(0)
        sd = np.where(sd < 1e-12, 1.0, sd)
    return (x - mu) / sd, mu, sd


def metrics(y, prediction):
    error = prediction - y
    sse = float(np.sum(error * error))
    mse = float(sse / len(error))
    return {
        "n": int(len(error)),
        "SSE": sse,
        "MSE": mse,
        "RMSE": float(np.sqrt(mse)),
        "MAE": float(np.mean(np.abs(error))),
        "bias": float(np.mean(error)),
        "max_abs": float(np.max(np.abs(error))),
    }


def rsm_phi(z):
    columns = [np.ones(len(z))]
    names = ["1"]
    for index in range(z.shape[1]):
        columns.append(z[:, index])
        names.append(f"x{index + 2}")
    for index in range(z.shape[1]):
        columns.append(z[:, index] ** 2)
        names.append(f"x{index + 2}^2")
    return np.column_stack(columns), names


def rsm_fit(x, y):
    z, mu, sd = standardize(x)
    design, names = rsm_phi(z)
    coefficients = np.linalg.lstsq(design, y, rcond=None)[0]
    return mu, sd, coefficients, names


def rsm_pred(model, x):
    mu, sd, coefficients, _ = model
    z, _, _ = standardize(x, mu, sd)
    design, _ = rsm_phi(z)
    return design @ coefficients


def distances(a, b):
    return np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(2))


def rbf_design(z):
    return np.column_stack([np.ones(len(z)), z])


def rbf_fit(x, y, smoothing=0.0):
    z, mu, sd = standardize(x)
    kernel = distances(z, z) ** 3
    polynomial = rbf_design(z)
    n = len(z)
    system = np.block([
        [kernel + smoothing * np.eye(n), polynomial],
        [polynomial.T, np.zeros((polynomial.shape[1], polynomial.shape[1]))],
    ])
    rhs = np.concatenate([y, np.zeros(polynomial.shape[1])])
    solution = np.linalg.solve(system, rhs)
    weights = solution[:n]
    coefficients = solution[n:]
    return mu, sd, z, weights, coefficients, smoothing, np.linalg.cond(system)


def rbf_pred(model, x):
    mu, sd, centers, weights, coefficients, _, _ = model
    z, _, _ = standardize(x, mu, sd)
    return distances(z, centers) ** 3 @ weights + rbf_design(z) @ coefficients


def scipy_rbf_fit(x, y, smoothing):
    z, mu, sd = standardize(x)
    model = RBFInterpolator(z, y, kernel="cubic", degree=1, smoothing=smoothing)
    return model, mu, sd


def scipy_rbf_pred(model, x):
    interpolator, mu, sd = model
    z, _, _ = standardize(x, mu, sd)
    return interpolator(z)


def loo(fit, predict, x, y, smoothing=None):
    predictions = []
    for index in range(len(y)):
        mask = np.ones(len(y), dtype=bool)
        mask[index] = False
        model = fit(x[mask], y[mask], smoothing) if smoothing is not None else fit(x[mask], y[mask])
        predictions.append(float(predict(model, x[index:index + 1])[0]))
    return np.array(predictions)


def case_rows(split, family, ids, y, prediction, smoothing=None, reference=None):
    rows = []
    for case_id, observed, predicted in zip(ids, y, prediction):
        error = float(predicted - observed)
        rows.append({
            "split": split,
            "family": family,
            "case_id": case_id,
            "observed_FOPT": float(observed),
            "predicted_FOPT": float(predicted),
            "error": error,
            "abs_error": abs(error),
            "smoothing": "" if smoothing is None else smoothing,
            "reference_implementation": reference or "",
        })
    return rows


def write_csv(path, rows):
    if path.exists():
        raise FileExistsError(f"refusing to overwrite: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    calibration_ids, calibration_cases, y, development_ids, development_cases, yd = assemble()
    x = np.vstack([vec(case) for case in calibration_cases])
    xd = np.vstack([vec(case) for case in development_cases])

    rsm_model = rsm_fit(x, y)
    rsm_loo_prediction = loo(rsm_fit, rsm_pred, x, y)
    rsm_development_prediction = rsm_pred(rsm_model, xd)

    candidates = []
    for smoothing in SMOOTHING_GRID:
        rbf_loo_prediction = loo(rbf_fit, rbf_pred, x, y, smoothing)
        candidates.append({
            "smoothing": smoothing,
            "metrics": metrics(y, rbf_loo_prediction),
        })
    selected = min(candidates, key=lambda item: item["metrics"]["RMSE"])
    selected_smoothing = selected["smoothing"]
    rbf_model = rbf_fit(x, y, selected_smoothing)
    scipy_model = scipy_rbf_fit(x, y, selected_smoothing)
    rbf_loo_prediction = loo(rbf_fit, rbf_pred, x, y, selected_smoothing)
    rbf_development_prediction = rbf_pred(rbf_model, xd)
    scipy_development_prediction = scipy_rbf_pred(scipy_model, xd)
    scipy_calibration_prediction = scipy_rbf_pred(scipy_model, x)
    manual_calibration_prediction = rbf_pred(rbf_model, x)

    scipy_disagreement = np.abs(rbf_development_prediction - scipy_development_prediction)
    if float(np.max(scipy_disagreement)) > 1e-6:
        raise RuntimeError(f"manual/Scipy disagreement too large: {float(np.max(scipy_disagreement))}")

    summary_rows = [
        {
            "family": "RSM_quadratic_additive",
            "implementation": "manual_rsm",
            "split": "LOO_calibration",
            "smoothing": "",
            **metrics(y, rsm_loo_prediction),
            "condition_number": "",
            "scipy_max_abs_disagreement": "",
        },
        {
            "family": "RSM_quadratic_additive",
            "implementation": "manual_rsm",
            "split": "E3_development",
            "smoothing": "",
            **metrics(yd, rsm_development_prediction),
            "condition_number": "",
            "scipy_max_abs_disagreement": "",
        },
        {
            "family": "RBF_cubic_polyharmonic_corrected",
            "implementation": "manual_augmented_system",
            "split": "LOO_calibration",
            "smoothing": selected_smoothing,
            **metrics(y, rbf_loo_prediction),
            "condition_number": rbf_model[-1],
            "scipy_max_abs_disagreement": float(np.max(np.abs(manual_calibration_prediction - scipy_calibration_prediction))),
        },
        {
            "family": "RBF_cubic_polyharmonic_corrected",
            "implementation": "manual_augmented_system",
            "split": "E3_development",
            "smoothing": selected_smoothing,
            **metrics(yd, rbf_development_prediction),
            "condition_number": rbf_model[-1],
            "scipy_max_abs_disagreement": float(np.max(scipy_disagreement)),
        },
        {
            "family": "RBF_cubic_polyharmonic_corrected",
            "implementation": "scipy_RBFInterpolator",
            "split": "E3_development",
            "smoothing": selected_smoothing,
            **metrics(yd, scipy_development_prediction),
            "condition_number": "",
            "scipy_max_abs_disagreement": 0.0,
        },
    ]

    prediction_rows = []
    prediction_rows += case_rows("LOO_calibration", "RSM_quadratic_additive", calibration_ids, y, rsm_loo_prediction)
    prediction_rows += case_rows("E3_development", "RSM_quadratic_additive", development_ids, yd, rsm_development_prediction)
    prediction_rows += case_rows("LOO_calibration", "RBF_cubic_polyharmonic_corrected", calibration_ids, y, rbf_loo_prediction, selected_smoothing, "manual_augmented_system")
    prediction_rows += case_rows("E3_development", "RBF_cubic_polyharmonic_corrected", development_ids, yd, rbf_development_prediction, selected_smoothing, "manual_augmented_system")
    prediction_rows += case_rows("E3_development", "RBF_cubic_polyharmonic_corrected", development_ids, yd, scipy_development_prediction, selected_smoothing, "scipy_RBFInterpolator")

    output = {
        "status": "implementation_under_review",
        "supersedes": str((HERE / "P2_BENCHMARK_SURROGATES_FOPT.json").relative_to(ROOT)),
        "calibration_n": 39,
        "development_validation_n": 12,
        "p2_e2_used": False,
        "reserved_sets_used": False,
        "selection_scope": "39 calibration cases only",
        "e3_role": "development validation only; not used for smoothing or family selection",
        "selection_note": "No final surrogate selected. Historical RBF run is invalid as a standard cubic RBF benchmark; corrected RBF remains under review against the fixed RSM baseline.",
        "rbf_formulation": "global cubic polyharmonic spline with degree=1 polynomial tail and P.T @ weights = 0",
        "rbf_smoothing_grid": SMOOTHING_GRID,
        "selected_smoothing": selected_smoothing,
        "manual_vs_scipy_max_abs_disagreement_E3": float(np.max(scipy_disagreement)),
        "candidate_smoothing_metrics": candidates,
        "summary": summary_rows,
        "inputs_sha256": {str(path.relative_to(ROOT)): sha256(path) for path in (S2W, S2R, E1W, E1R, E3W, E3R)},
        "historical_script_sha256": sha256(OLD_SCRIPT),
        "corrected_script_sha256": sha256(Path(__file__)),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "artifacts": {
            "summary_csv": str(OUTCSV.relative_to(ROOT)),
            "predictions_csv": str(PREDCSV.relative_to(ROOT)),
        },
    }
    if OUT.exists() or OUTCSV.exists() or PREDCSV.exists():
        raise FileExistsError("corrected outputs already exist; refusing overwrite")
    OUT.write_text(json.dumps(output, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_csv(OUTCSV, summary_rows)
    write_csv(PREDCSV, prediction_rows)
    print(json.dumps(output, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
