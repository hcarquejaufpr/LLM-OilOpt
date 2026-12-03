from pathlib import Path
import csv
import shutil
import subprocess
from opm.io.ecl import ESmry

BASE = Path.home() / "OPM/resultados/egg-baseline"
OUT = Path.home() / "OPM/resultados/egg-final-probe"
FLOW = Path.home() / "OPM/bin/flow"

INJECTORS = [f"INJECT{i}" for i in range(1, 9)]

BASE_RATE = 79.5
TOTAL_RATE = 8 * BASE_RATE

BASE_FOPT = 502965.625
BASE_FWPT = 1769545.875
BASE_FWIT = 2272558.0

FILES_TO_COPY = [
    "EGG_MODEL_ECL.DATA",
    "ACTIVE.INC",
    "mDARCY.INC",
    "SCHEDULE_NEW.INC",
]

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

    return row

def cleanup_heavy_files(scen_dir):
    for pattern in ["*.UNRST", "*.EGRID", "*.INIT", "*.RFT", "*.PRT", "*.DBG"]:
        for f in scen_dir.glob(pattern):
            try:
                f.unlink()
            except FileNotFoundError:
                pass

def add_scenario(scenarios, scenario_id, d, weights, note):
    rates = {inj: BASE_RATE for inj in INJECTORS}

    sources = ["INJECT2", "INJECT4", "INJECT5"]
    sinks = ["INJECT3", "INJECT6", "INJECT7", "INJECT8"]

    total_removed = 0.0

    for src in sources:
        rates[src] -= d
        total_removed += d

    for dst in sinks:
        rates[dst] += total_removed * weights[dst]

    total = sum(rates.values())

    if abs(total - TOTAL_RATE) > 1e-6:
        raise ValueError(f"{scenario_id}: total inválido {total}")

    scenario = {
        "scenario_id": scenario_id,
        "d": d,
        "note": note,
        "total_requested_rate": total,
    }

    for inj in INJECTORS:
        scenario[f"{inj}_rate"] = rates[inj]

    scenarios.append(scenario)

def build_scenarios():
    scenarios = []

    weight_cases = {
        "favor7": {
            "INJECT3": 0.28,
            "INJECT6": 0.18,
            "INJECT7": 0.39,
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
        "balanced_saturation": {
            "INJECT3": 0.36,
            "INJECT6": 0.20,
            "INJECT7": 0.28,
            "INJECT8": 0.16,
        },
        "more3_less7": {
            "INJECT3": 0.45,
            "INJECT6": 0.15,
            "INJECT7": 0.25,
            "INJECT8": 0.15,
        },
        "more7_less6": {
            "INJECT3": 0.25,
            "INJECT6": 0.10,
            "INJECT7": 0.50,
            "INJECT8": 0.15,
        },
    }

    for d in [37.5, 40.0, 42.5, 45.0]:
        for name, weights in weight_cases.items():
            add_scenario(
                scenarios,
                f"d{str(d).replace('.', 'p')}_{name}",
                d,
                weights,
                f"Reduzir {d} em INJECT2/4/5; redistribuição {name}",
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

    print(f"Total de cenários finais: {len(scenarios)}")
    print(f"Saída: {OUT}")

    write_rows(OUT / "final_probe_manifest.csv", scenarios)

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
        write_rows(OUT / "final_probe_results.csv", results)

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
    print(f"Resultados: {OUT / 'final_probe_results.csv'}")

if __name__ == "__main__":
    main()
