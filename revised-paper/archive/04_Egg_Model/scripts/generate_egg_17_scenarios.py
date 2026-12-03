#!/usr/bin/env python3
"""
Generate 17 Egg Model scenarios for OPM Flow.

Scenarios:
- s00_base: all injectors at 79.5 Sm3/day
- s01..s08: increase one injector by +20 and reduce the other 7 equally
- s09..s16: reduce one injector by -20 and increase the other 7 equally

Default behavior: generate scenario folders and a manifest only.
Optional:
  --run        Execute OPM Flow for all generated scenarios.
  --summarize  Read OPM summary files and produce a results CSV.

Designed for Henrique Carqueja's local structure:
  ~/OPM/resultados/egg-baseline
  ~/OPM/bin/flow
"""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional


INJECTORS = [f"INJECT{i}" for i in range(1, 9)]
BASE_RATE = 79.5
DELTA = 20.0
BHP_LIMIT = 420.0
DEFAULT_BASELINE = Path.home() / "OPM/resultados/egg-baseline"
DEFAULT_OUTPUT = Path.home() / "OPM/resultados/egg-manual-17"
DEFAULT_FLOW = Path.home() / "OPM/bin/flow"
REQUIRED_INPUT_FILES = [
    "EGG_MODEL_ECL.DATA",
    "ACTIVE.INC",
    "mDARCY.INC",
    "SCHEDULE_NEW.INC",
]


@dataclass(frozen=True)
class Scenario:
    scenario_id: str
    kind: str
    changed_injector: str
    rates: Dict[str, float]
    description: str

    @property
    def total_rate(self) -> float:
        return sum(self.rates.values())


def build_scenarios() -> List[Scenario]:
    scenarios: List[Scenario] = []

    # s00: base case
    scenarios.append(
        Scenario(
            scenario_id="s00_base",
            kind="base",
            changed_injector="none",
            rates={inj: BASE_RATE for inj in INJECTORS},
            description="All injectors at the base water injection rate.",
        )
    )

    # s01..s08: increase one injector; reduce the other seven equally
    reduced_other_rate = BASE_RATE - DELTA / 7.0
    for i, inj in enumerate(INJECTORS, start=1):
        rates = {x: reduced_other_rate for x in INJECTORS}
        rates[inj] = BASE_RATE + DELTA
        scenarios.append(
            Scenario(
                scenario_id=f"s{i:02d}_up_{inj.lower()}",
                kind="increase_one",
                changed_injector=inj,
                rates=rates,
                description=(
                    f"Increase {inj} by +{DELTA:g} Sm3/day and reduce the other seven "
                    "injectors equally to preserve total requested water."
                ),
            )
        )

    # s09..s16: reduce one injector; increase the other seven equally
    increased_other_rate = BASE_RATE + DELTA / 7.0
    for i, inj in enumerate(INJECTORS, start=9):
        rates = {x: increased_other_rate for x in INJECTORS}
        rates[inj] = BASE_RATE - DELTA
        scenarios.append(
            Scenario(
                scenario_id=f"s{i:02d}_down_{inj.lower()}",
                kind="decrease_one",
                changed_injector=inj,
                rates=rates,
                description=(
                    f"Decrease {inj} by -{DELTA:g} Sm3/day and increase the other seven "
                    "injectors equally to preserve total requested water."
                ),
            )
        )

    return scenarios


def validate_baseline(baseline_dir: Path) -> None:
    missing = [name for name in REQUIRED_INPUT_FILES if not (baseline_dir / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing required file(s) in {baseline_dir}: {', '.join(missing)}"
        )


def copy_case_files(baseline_dir: Path, scenario_dir: Path, overwrite: bool) -> None:
    if scenario_dir.exists() and overwrite:
        shutil.rmtree(scenario_dir)
    scenario_dir.mkdir(parents=True, exist_ok=True)

    for name in REQUIRED_INPUT_FILES:
        src = baseline_dir / name
        dst = scenario_dir / name
        if dst.exists() and not overwrite:
            raise FileExistsError(
                f"{dst} already exists. Use --overwrite to recreate scenarios."
            )
        shutil.copy2(src, dst)


def write_schedule(schedule_path: Path, rates: Dict[str, float]) -> None:
    original_lines = schedule_path.read_text().splitlines()
    new_lines: List[str] = []

    for line in original_lines:
        stripped = line.strip()
        replaced = False
        for inj in INJECTORS:
            if stripped.startswith(f"'{inj}'"):
                rate = rates[inj]
                # Keep a simple and stable ECL/OPM line format.
                new_lines.append(
                    f"'{inj}'\t'WATER'\t'OPEN'\t'RATE'\t{rate:.6f} 1* {BHP_LIMIT:.0f}/"
                )
                replaced = True
                break
        if not replaced:
            new_lines.append(line)

    schedule_path.write_text("\n".join(new_lines) + "\n")


def write_manifest(output_root: Path, scenarios: List[Scenario]) -> Path:
    manifest_path = output_root / "scenario_manifest.csv"
    with manifest_path.open("w", newline="") as f:
        fieldnames = [
            "scenario_id",
            "kind",
            "changed_injector",
            "total_requested_rate",
            *INJECTORS,
            "description",
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for sc in scenarios:
            row = {
                "scenario_id": sc.scenario_id,
                "kind": sc.kind,
                "changed_injector": sc.changed_injector,
                "total_requested_rate": f"{sc.total_rate:.6f}",
                "description": sc.description,
            }
            row.update({inj: f"{sc.rates[inj]:.6f}" for inj in INJECTORS})
            writer.writerow(row)
    return manifest_path


def generate_scenarios(baseline_dir: Path, output_root: Path, overwrite: bool) -> List[Scenario]:
    validate_baseline(baseline_dir)
    output_root.mkdir(parents=True, exist_ok=True)

    scenarios = build_scenarios()
    for sc in scenarios:
        scenario_dir = output_root / sc.scenario_id
        copy_case_files(baseline_dir, scenario_dir, overwrite=overwrite)
        write_schedule(scenario_dir / "SCHEDULE_NEW.INC", sc.rates)

    manifest = write_manifest(output_root, scenarios)
    print(f"Generated {len(scenarios)} scenarios in: {output_root}")
    print(f"Manifest: {manifest}")
    return scenarios


def run_scenarios(output_root: Path, scenarios: List[Scenario], flow_bin: Path) -> None:
    if not flow_bin.is_file():
        raise FileNotFoundError(f"Flow executable not found: {flow_bin}")

    for idx, sc in enumerate(scenarios, start=1):
        scenario_dir = output_root / sc.scenario_id
        log_path = scenario_dir / "flow.log"
        print(f"[{idx:02d}/{len(scenarios):02d}] Running {sc.scenario_id} ...")
        with log_path.open("w") as log:
            result = subprocess.run(
                [str(flow_bin), "EGG_MODEL_ECL.DATA"],
                cwd=scenario_dir,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        print(f"    exit code: {result.returncode} | log: {log_path}")
        if result.returncode != 0:
            print("    WARNING: simulation failed; continuing with next scenario.")


def summarize_scenarios(output_root: Path, scenarios: List[Scenario]) -> Optional[Path]:
    try:
        from opm.io.ecl import ESmry  # type: ignore
    except Exception as exc:  # pragma: no cover
        print(f"Could not import opm.io.ecl. Summary skipped. Error: {exc}")
        return None

    results_path = output_root / "scenario_results.csv"
    fieldnames = [
        "scenario_id",
        "kind",
        "changed_injector",
        "status",
        "FOPT_final",
        "FWPT_final",
        "FWIT_final",
        "total_requested_rate",
    ]
    for inj in INJECTORS:
        fieldnames += [
            f"{inj}_requested_rate",
            f"{inj}_WWIR_avg",
            f"{inj}_WWIR_min",
            f"{inj}_WWIR_max",
            f"{inj}_WBHP_avg",
            f"{inj}_WBHP_max",
            f"{inj}_samples_below_target",
            f"{inj}_samples_near_420bar",
        ]

    with results_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for sc in scenarios:
            smspec = output_root / sc.scenario_id / "EGG_MODEL_ECL.SMSPEC"
            row = {
                "scenario_id": sc.scenario_id,
                "kind": sc.kind,
                "changed_injector": sc.changed_injector,
                "total_requested_rate": f"{sc.total_rate:.6f}",
            }

            if not smspec.is_file():
                row["status"] = "missing_SMSPEC"
                writer.writerow(row)
                continue

            try:
                s = ESmry(str(smspec))
                row["status"] = "ok"
                for key in ["FOPT", "FWPT", "FWIT"]:
                    row[f"{key}_final"] = f"{s[key][-1]:.6f}" if key in s else ""

                for inj in INJECTORS:
                    target = sc.rates[inj]
                    row[f"{inj}_requested_rate"] = f"{target:.6f}"

                    rate_key = f"WWIR:{inj}"
                    bhp_key = f"WBHP:{inj}"

                    if rate_key in s:
                        rate = list(s[rate_key])
                        row[f"{inj}_WWIR_avg"] = f"{sum(rate)/len(rate):.6f}"
                        row[f"{inj}_WWIR_min"] = f"{min(rate):.6f}"
                        row[f"{inj}_WWIR_max"] = f"{max(rate):.6f}"
                        row[f"{inj}_samples_below_target"] = str(
                            sum(1 for x in rate if x < target - 0.1)
                        )

                    if bhp_key in s:
                        bhp = list(s[bhp_key])
                        row[f"{inj}_WBHP_avg"] = f"{sum(bhp)/len(bhp):.6f}"
                        row[f"{inj}_WBHP_max"] = f"{max(bhp):.6f}"
                        row[f"{inj}_samples_near_420bar"] = str(
                            sum(1 for x in bhp if x >= BHP_LIMIT - 0.1)
                        )

            except Exception as exc:
                row["status"] = f"summary_error: {exc}"

            writer.writerow(row)

    print(f"Results summary: {results_path}")
    return results_path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate 17 Egg Model scenarios for OPM Flow."
    )
    parser.add_argument("--baseline", type=Path, default=DEFAULT_BASELINE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--flow", type=Path, default=DEFAULT_FLOW)
    parser.add_argument("--overwrite", action="store_true", help="Recreate existing scenario folders.")
    parser.add_argument("--run", action="store_true", help="Run OPM Flow for all scenarios after generation.")
    parser.add_argument("--summarize", action="store_true", help="Summarize OPM Flow outputs into scenario_results.csv.")
    args = parser.parse_args()

    scenarios = generate_scenarios(args.baseline, args.output, overwrite=args.overwrite)

    if args.run:
        run_scenarios(args.output, scenarios, args.flow)

    if args.summarize:
        summarize_scenarios(args.output, scenarios)


if __name__ == "__main__":
    main()
