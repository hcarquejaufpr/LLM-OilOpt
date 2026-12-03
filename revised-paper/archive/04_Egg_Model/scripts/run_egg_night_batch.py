from pathlib import Path
import csv
import shutil
import subprocess
from opm.io.ecl import ESmry

BASE = Path.home() / "OPM/resultados/egg-baseline"
OUT = Path.home() / "OPM/resultados/egg-night-01"
FLOW = Path.home() / "OPM/bin/flow"

INJECTORS = [f"INJECT{i}" for i in range(1, 9)]
BASE_RATE = 79.5
TOTAL_RATE = 8 * BASE_RATE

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
        return {
            **scenario,
            "status": "missing_smspec",
        }

    s = ESmry(str(smspec))

    row = {
        **scenario,
        "status": "ok",
        "FOPT_final": float(s["FOPT"][-1]),
        "FWPT_final": float(s["FWPT"][-1]),
        "FWIT_final": float(s["FWIT"][-1]),
    }

    total_wwir_avg = 0.0
    total_samples_below = 0
    total_samples_near_420 = 0

    for inj in INJECTORS:
        target = scenario[f"{inj}_rate"]
        rate = list(s[f"WWIR:{inj}"])
        bhp = list(s[f"WBHP:{inj}"])

        avg_rate = sum(rate) / len(rate)
        samples_below = sum(1 for x in rate if x < target - 0.1)
        samples_near_420 = sum(1 for x in bhp if x >= 419.9)

        row[f"{inj}_WWIR_avg"] = avg_rate
        row[f"{inj}_WBHP_max"] = max(bhp)
        row[f"{inj}_samples_below_target"] = samples_below
        row[f"{inj}_samples_near_420bar"] = samples_near_420

        total_wwir_avg += avg_rate
        total_samples_below += samples_below
        total_samples_near_420 += samples_near_420

    row["total_WWIR_avg"] = total_wwir_avg
    row["total_samples_below_target"] = total_samples_below
    row["total_samples_near_420bar"] = total_samples_near_420

    return row

def cleanup_heavy_files(scen_dir):
    for pattern in ["*.UNRST", "*.EGRID", "*.INIT", "*.RFT", "*.PRT", "*.DBG"]:
        for f in scen_dir.glob(pattern):
            try:
                f.unlink()
            except FileNotFoundError:
                pass

def rates_base():
    return {inj: BASE_RATE for inj in INJECTORS}

def add_scenario(scenarios, scenario_id, kind, rates, note):
    total = sum(rates.values())
    if abs(total - TOTAL_RATE) > 1e-4:
        raise ValueError(f"{scenario_id}: total inválido {total}")

    scenario = {
        "scenario_id": scenario_id,
        "kind": kind,
        "note": note,
        "total_requested_rate": total,
    }

    for inj in INJECTORS:
        scenario[f"{inj}_rate"] = rates[inj]

    scenarios.append(scenario)

def build_scenarios():
    scenarios = []

    bad_sources = ["INJECT2", "INJECT4", "INJECT5"]
    good_sinks = ["INJECT3", "INJECT6", "INJECT7", "INJECT8"]

    # Transferências par-a-par: tira água de um candidato ruim e coloca em um candidato bom.
    for src in bad_sources:
        for dst in good_sinks:
            for delta in [10, 20, 30]:
                rates = rates_base()
                rates[src] -= delta
                rates[dst] += delta
                add_scenario(
                    scenarios,
                    f"p_{src}_to_{dst}_d{delta}",
                    "pair_transfer",
                    rates,
                    f"Transferir {delta} de {src} para {dst}",
                )

    # Cenários combinados: reduz INJECT2/4/5 e distribui igualmente em INJECT3/6/7/8.
    for d in [5, 10, 15, 20, 25, 30]:
        rates = rates_base()
        total_removed = 0.0

        for src in bad_sources:
            rates[src] -= d
            total_removed += d

        add_each = total_removed / len(good_sinks)

        for dst in good_sinks:
            rates[dst] += add_each

        add_scenario(
            scenarios,
            f"g_equal_d{d}",
            "group_equal",
            rates,
            f"Reduzir {d} em INJECT2/4/5 e distribuir igualmente em INJECT3/6/7/8",
        )

    # Cenários combinados com pesos diferentes.
    weighted_cases = {
        "favor_inject3": {"INJECT3": 0.55, "INJECT6": 0.15, "INJECT7": 0.15, "INJECT8": 0.15},
        "favor_inject6": {"INJECT3": 0.15, "INJECT6": 0.55, "INJECT7": 0.15, "INJECT8": 0.15},
        "favor_inject7": {"INJECT3": 0.15, "INJECT6": 0.15, "INJECT7": 0.55, "INJECT8": 0.15},
        "favor_inject8": {"INJECT3": 0.15, "INJECT6": 0.15, "INJECT7": 0.15, "INJECT8": 0.55},
        "favor_6_7": {"INJECT3": 0.10, "INJECT6": 0.40, "INJECT7": 0.40, "INJECT8": 0.10},
        "favor_7_8": {"INJECT3": 0.10, "INJECT6": 0.10, "INJECT7": 0.40, "INJECT8": 0.40},
        "favor_3_6": {"INJECT3": 0.40, "INJECT6": 0.40, "INJECT7": 0.10, "INJECT8": 0.10},
        "favor_3_7": {"INJECT3": 0.40, "INJECT6": 0.10, "INJECT7": 0.40, "INJECT8": 0.10},
    }

    total_removed = 60.0  # 20 de cada um: INJECT2, INJECT4, INJECT5

    for name, weights in weighted_cases.items():
        rates = rates_base()

        for src in bad_sources:
            rates[src] -= 20.0

        for dst, w in weights.items():
            rates[dst] += total_removed * w

        add_scenario(
            scenarios,
            f"g_weight_{name}",
            "group_weighted",
            rates,
            f"Reduzir 20 em INJECT2/4/5 e redistribuir com pesos: {name}",
        )

    return scenarios

def write_rows(path, rows):
    if not rows:
        return

    fieldnames = list(rows[0].keys())

    extra = []
    for r in rows:
        for k in r.keys():
            if k not in fieldnames and k not in extra:
                extra.append(k)

    fieldnames += extra

    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

def main():
    if OUT.exists():
        raise SystemExit(f"A pasta já existe: {OUT}\nRenomeie ou apague antes de rodar novamente.")

    OUT.mkdir(parents=True)

    scenarios = build_scenarios()

    print(f"Total de cenários planejados: {len(scenarios)}")
    print(f"Saída: {OUT}")

    write_rows(OUT / "night_manifest.csv", scenarios)

    results = []

    for idx, scenario in enumerate(scenarios, start=1):
        scen_dir = OUT / scenario["scenario_id"]

        print(f"\n[{idx}/{len(scenarios)}] Rodando {scenario['scenario_id']} - {scenario['note']}", flush=True)

        copy_case(scen_dir, {inj: scenario[f"{inj}_rate"] for inj in INJECTORS})

        rc = run_flow(scen_dir)

        row = summarize_case(scen_dir, scenario)
        row["return_code"] = rc

        if rc != 0 and row["status"] == "ok":
            row["status"] = f"flow_return_{rc}"

        results.append(row)
        write_rows(OUT / "night_results.csv", results)

        cleanup_heavy_files(scen_dir)

        print(
            f"Concluído {scenario['scenario_id']}: "
            f"status={row.get('status')} "
            f"FOPT={row.get('FOPT_final')} "
            f"FWIT={row.get('FWIT_final')}",
            flush=True,
        )

    print("\nFinalizado.")
    print(f"Resultados: {OUT / 'night_results.csv'}")

if __name__ == "__main__":
    main()
