from pathlib import Path
import csv
import shutil
import subprocess
from opm.io.ecl import ESmry

BASE = Path.home() / "OPM/resultados/egg-baseline"
OUT = Path.home() / "OPM/resultados/egg-refined-01"
FLOW = Path.home() / "OPM/bin/flow"

INJECTORS = [f"INJECT{i}" for i in range(1, 9)]
PRODUCERS = [f"PROD{i}" for i in range(1, 5)]

BASE_RATE = 79.5
TOTAL_RATE = 8 * BASE_RATE

FILES_TO_COPY = [
    "EGG_MODEL_ECL.DATA",
    "ACTIVE.INC",
    "mDARCY.INC",
    "SCHEDULE_NEW.INC",
]

BASE_FOPT = 502965.625
BASE_FWPT = 1769545.875
BASE_FWIT = 2272558.0

def make_schedule(template_text, rates):
    lines = template_text.splitlines()
    new_lines = []

    for line in lines:
        stripped = line.strip()
        replaced = False

        for inj in INJECTORS:
            if stripped.startswith(f"'{inj}'"):
                rate = rates[inj]
                new_lines.append(f"'{inj}'\t'WATER'\t'OPEN'\t'RATE'\t{rate:.6f} 1* 420/")
                replaced = True
                break

        if not replaced:
            new_lines.append(line)

    return "\n".join(new_lines) + "\n"

def copy_case(scen_dir, rates):
    scen_dir.mkdir(parents=True, exist_ok=True)

    for fname in FILES_TO_COPY:
        shutil.copy(BASE / fname, scen_dir / fname)

    template = (BASE / "SCHEDULE_NEW.INC").read_text()
    (scen_dir / "SCHEDULE_NEW.INC").write_text(make_schedule(template, rates))

def run_flow(scen_dir):
    with (scen_dir / "flow.log").open("w") as log:
        result = subprocess.run(
            [str(FLOW), "EGG_MODEL_ECL.DATA"],
            cwd=scen_dir,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    return result.returncode

def integra_trapezio(t, y):
    total = 0.0
    for i in range(1, len(t)):
        dt = t[i] - t[i-1]
        total += 0.5 * (y[i] + y[i-1]) * dt
    return total

def summarize_case(scen_dir, scenario):
    smspec = scen_dir / "EGG_MODEL_ECL.SMSPEC"

    if not smspec.exists():
        return {**scenario, "status": "missing_smspec"}

    s = ESmry(str(smspec))
    row = {**scenario, "status": "ok"}

    row["FOPT_final"] = float(s["FOPT"][-1])
    row["FWPT_final"] = float(s["FWPT"][-1])
    row["FWIT_final"] = float(s["FWIT"][-1])

    row["delta_FOPT"] = row["FOPT_final"] - BASE_FOPT
    row["delta_FWPT"] = row["FWPT_final"] - BASE_FWPT
    row["delta_FWIT"] = row["FWIT_final"] - BASE_FWIT

    total_wwir_avg = 0.0
    total_limit_samples = 0
    total_below_samples = 0

    for inj in INJECTORS:
        target = scenario[f"{inj}_rate"]
        rate = list(s[f"WWIR:{inj}"])
        bhp = list(s[f"WBHP:{inj}"])

        avg_rate = sum(rate) / len(rate)
        below = sum(1 for x in rate if x < target - 0.1)
        limit = sum(1 for x in bhp if x >= 419.9)

        row[f"{inj}_WWIR_avg"] = avg_rate
        row[f"{inj}_WBHP_max"] = max(bhp)
        row[f"{inj}_below_target"] = below
        row[f"{inj}_near_420bar"] = limit

        total_wwir_avg += avg_rate
        total_below_samples += below
        total_limit_samples += limit

    row["total_WWIR_avg"] = total_wwir_avg
    row["total_below_target"] = total_below_samples
    row["total_near_420bar"] = total_limit_samples

    time = list(s["TIME"])

    for prod in PRODUCERS:
        wopr = list(s[f"WOPR:{prod}"])
        wwpr = list(s[f"WWPR:{prod}"])

        row[f"{prod}_oil_integrated"] = integra_trapezio(time, wopr)
        row[f"{prod}_water_integrated"] = integra_trapezio(time, wwpr)
        row[f"{prod}_WOPR_final"] = wopr[-1]
        row[f"{prod}_WWPR_final"] = wwpr[-1]

    return row

def cleanup_heavy_files(scen_dir):
    for pattern in ["*.UNRST", "*.EGRID", "*.INIT", "*.RFT", "*.PRT", "*.DBG"]:
        for f in scen_dir.glob(pattern):
            try:
                f.unlink()
            except FileNotFoundError:
                pass

def add_scenario(scenarios, scenario_id, source_reductions, sink_weights, note):
    rates = {inj: BASE_RATE for inj in INJECTORS}

    total_removed = 0.0

    for inj, reduction in source_reductions.items():
        rates[inj] -= reduction
        total_removed += reduction

    for inj, weight in sink_weights.items():
        rates[inj] += total_removed * weight

    total = sum(rates.values())

    if abs(total - TOTAL_RATE) > 1e-6:
        raise ValueError(f"{scenario_id}: total inválido {total}")

    scenario = {
        "scenario_id": scenario_id,
        "note": note,
        "total_requested_rate": total,
    }

    for inj in INJECTORS:
        scenario[f"{inj}_rate"] = rates[inj]

    scenarios.append(scenario)

def build_scenarios():
    scenarios = []

    sink_weights = {
        "equal": {
            "INJECT3": 0.25,
            "INJECT6": 0.25,
            "INJECT7": 0.25,
            "INJECT8": 0.25,
        },
        "favor3": {
            "INJECT3": 0.40,
            "INJECT6": 0.22,
            "INJECT7": 0.23,
            "INJECT8": 0.15,
        },
        "favor3_7": {
            "INJECT3": 0.35,
            "INJECT6": 0.18,
            "INJECT7": 0.32,
            "INJECT8": 0.15,
        },
        "relieve8": {
            "INJECT3": 0.35,
            "INJECT6": 0.25,
            "INJECT7": 0.25,
            "INJECT8": 0.15,
        },
        "relieve6_8": {
            "INJECT3": 0.38,
            "INJECT6": 0.17,
            "INJECT7": 0.30,
            "INJECT8": 0.15,
        },
        "balanced_saturation": {
            "INJECT3": 0.36,
            "INJECT6": 0.20,
            "INJECT7": 0.28,
            "INJECT8": 0.16,
        },
        "favor7": {
            "INJECT3": 0.28,
            "INJECT6": 0.18,
            "INJECT7": 0.39,
            "INJECT8": 0.15,
        },
        "favor6": {
            "INJECT3": 0.28,
            "INJECT6": 0.37,
            "INJECT7": 0.20,
            "INJECT8": 0.15,
        },
    }

    # Varia o quanto reduzimos igualmente em INJECT2, INJECT4 e INJECT5.
    for d in [25, 30, 35]:
        source_reductions = {
            "INJECT2": d,
            "INJECT4": d,
            "INJECT5": d,
        }

        for wname, weights in sink_weights.items():
            add_scenario(
                scenarios,
                f"eqsrc_d{d}_{wname}",
                source_reductions,
                weights,
                f"Redução igual d={d} em INJECT2/4/5; redistribuição {wname}",
            )

    # Mantém remoção total de 90, mas muda quais poços de origem cedem mais água.
    source_patterns = {
        "src_equal_30_30_30": {
            "INJECT2": 30,
            "INJECT4": 30,
            "INJECT5": 30,
        },
        "src_heavy_2_4": {
            "INJECT2": 35,
            "INJECT4": 35,
            "INJECT5": 20,
        },
        "src_heavy_2_5": {
            "INJECT2": 35,
            "INJECT4": 20,
            "INJECT5": 35,
        },
        "src_heavy_4_5": {
            "INJECT2": 20,
            "INJECT4": 35,
            "INJECT5": 35,
        },
        "src_heavy_2": {
            "INJECT2": 40,
            "INJECT4": 25,
            "INJECT5": 25,
        },
        "src_heavy_4": {
            "INJECT2": 25,
            "INJECT4": 40,
            "INJECT5": 25,
        },
        "src_heavy_5": {
            "INJECT2": 25,
            "INJECT4": 25,
            "INJECT5": 40,
        },
    }

    for sname, source_reductions in source_patterns.items():
        add_scenario(
            scenarios,
            f"{sname}_balanced_saturation",
            source_reductions,
            sink_weights["balanced_saturation"],
            f"Remoção total 90 com padrão {sname}; redistribuição balanced_saturation",
        )

    return scenarios

def write_rows(path, rows):
    if not rows:
        return

    fieldnames = list(rows[0].keys())

    for r in rows:
        for k in r.keys():
            if k not in fieldnames:
                fieldnames.append(k)

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

def main():
    if OUT.exists():
        raise SystemExit(f"A pasta já existe: {OUT}\nRenomeie ou apague antes de rodar novamente.")

    OUT.mkdir(parents=True)

    scenarios = build_scenarios()

    print(f"Total de cenários refinados: {len(scenarios)}")
    print(f"Saída: {OUT}")

    write_rows(OUT / "refined_manifest.csv", scenarios)

    results = []

    for idx, scenario in enumerate(scenarios, start=1):
        scen_dir = OUT / scenario["scenario_id"]

        print(f"\n[{idx}/{len(scenarios)}] Rodando {scenario['scenario_id']}", flush=True)
        print(f"  {scenario['note']}", flush=True)

        rates = {inj: scenario[f"{inj}_rate"] for inj in INJECTORS}

        copy_case(scen_dir, rates)
        rc = run_flow(scen_dir)

        row = summarize_case(scen_dir, scenario)
        row["return_code"] = rc

        if rc != 0 and row["status"] == "ok":
            row["status"] = f"flow_return_{rc}"

        results.append(row)
        write_rows(OUT / "refined_results.csv", results)

        cleanup_heavy_files(scen_dir)

        print(
            f"Concluído {scenario['scenario_id']}: "
            f"status={row.get('status')} "
            f"ΔFOPT={row.get('delta_FOPT')} "
            f"ΔFWIT={row.get('delta_FWIT')} "
            f"limite={row.get('total_near_420bar')}",
            flush=True,
        )

    print("\nFinalizado.")
    print(f"Resultados: {OUT / 'refined_results.csv'}")

if __name__ == "__main__":
    main()
