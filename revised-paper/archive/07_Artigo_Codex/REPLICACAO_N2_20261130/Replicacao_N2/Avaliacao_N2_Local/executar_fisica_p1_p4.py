import json
import importlib.util
import os
import shutil
import subprocess
import time
import fcntl
from pathlib import Path

ROOT = Path.home() / "Pesquisa_Mestrado"
BUFFER = Path("${OPM_BUFFER}")
OUT = BUFFER / "REPLICACAO_N2_20261130"

assert os.path.ismount(BUFFER)
assert shutil.disk_usage(BUFFER).free > 5*1024**3

lock = (OUT/"executor.lock").open("a")
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)

src = ROOT / (
    "03_Modelo_Reduzido/P2_ARTIGO_20261022/"
    "VALIDACAO_FISICA_POS_OTIMIZACAO_P2_V3_20261025/"
    "executar_validacao_p2_v3.py"
)

spec = importlib.util.spec_from_file_location("opm", src)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

sha = m.sha256

for path, h in m.EXPECTED_SHA.items():
    assert sha(path) == h, f"Hash divergente: {path}"

def read(path):
    return json.loads(Path(path).read_text())

def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2))
    tmp.replace(path)

p = read("../N2.json")
ref = read("../private/reference.json")["policies"]
dados = read("avaliacao/resultados_politicas.json")

recuperados = {
    "C-a51bc09a4a4e9e73",
    "C-a1e70d6c4e04f310"
}

policies = ["P1", "P2", "P3", "P4"]
cases = {}

for pol in policies:
    candidatos = []

    for r in dados:
        cid = r["candidate"]

        if r["policy"] != pol:
            continue

        if (r["primary"]["status"] !=
            "NO_VIOLATION_AT_REPORTED_POINT"
            and cid not in recuperados):
            continue

        base = Path("avaliacao/cegos") / cid

        if cid == "C-a1e70d6c4e04f310":
            base = Path("sensibilidade") / cid

        f = base/"out"/(pol+".json")
        o = read(f)
        q = [o["requested"][w] for w in p["wells"]]

        delta = max(
            abs(a-b)
            for a,b in zip(q,ref[pol]["requested"])
        )

        candidatos.append({
            "candidate": cid,
            "requested": q,
            "max_delta_q": delta,
            "source": str(f),
            "source_sha256": sha(f)
        })

    cases[pol] = max(
        candidatos,
        key=lambda x: x["max_delta_q"]
    )

save(OUT/"PLANO_P1_P4.json", {
    "selection": "maximum observed injection deviation",
    "executor_sha256": sha(Path(__file__)),
    "reference_sha256": sha(Path("../private/reference.json")),
    "flow_sha256": sha(m.FLOW),
    "cases": cases
})

for pol, entry in cases.items():

    assert os.path.ismount(BUFFER)
    assert shutil.disk_usage(BUFFER).free > 5*1024**3

    name = pol+"_MAX"
    case = OUT/name
    case.mkdir(exist_ok=False)

    for f in ["EGG_MODEL_ECL.DATA",
              "ACTIVE.INC", "mDARCY.INC"]:
        shutil.copy2(m.TEMPLATE/f, case/f)

    (case/"SCHEDULE_NEW.INC").write_text(
        m.make_schedule(entry["requested"])
    )

    save(case/"INPUTS.json", {
        **entry,
        "hashes": {
            f.name: sha(f)
            for f in case.iterdir()
            if f.is_file()
        }
    })

    print(f"INICIANDO {name}", flush=True)
    start = time.time()

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OMPI_MCA_btl"] = "^uct"
    env["TMPDIR"] = str(case)

    cmd = [
        "nice", "-n", "15",
        "taskset", "-c",
        str(min(os.sched_getaffinity(0))),
        "mpirun", "-np", "1",
        str(m.FLOW), "EGG_MODEL_ECL.DATA"
    ]

    with (case/"flow.log").open("w") as log:
        r = subprocess.run(
            cmd, cwd=case, env=env,
            stdout=log,
            stderr=subprocess.STDOUT
        )

    save(case/"EXECUTION.json", {
        "command": cmd,
        "exit_code": r.returncode,
        "duration_s": time.time()-start
    })

    if r.returncode:
        raise RuntimeError(f"Falha OPM: {name}")

    result = m.extract(case, name)

    result["FWIT_budget_ok"] = (
        result["FWIT_OPM_sm3"] <= ref[pol]["epsilon_FWIT"]
    )

    result["FWIT_budget_delta_sm3"] = (
        result["FWIT_OPM_sm3"] - ref[pol]["epsilon_FWIT"]
    )

    result["horizon_ok"] = (
        abs(result["horizon_days"]-3600) < 1e-6
    )

    result["WBHP_ok"] = all(
        w["WBHP_max_barsa"] <= 420.001
        for w in result["wells"].values()
    )

    save(case/"RESULTADO_OPM.json", result)

    save(case/"OUTPUT_HASHES.json", {
        f.name: sha(f)
        for f in case.glob("EGG_MODEL_ECL.*")
        if f.is_file()
    })

    print(f"CONCLUIDO {name}", flush=True)

    print(json.dumps({
        "FOPT": result["FOPT_OPM_sm3"],
        "FWIT": result["FWIT_OPM_sm3"],
        "FWIT_budget_ok": result["FWIT_budget_ok"],
        "FWIT_budget_delta": result["FWIT_budget_delta_sm3"],
        "horizon_ok": result["horizon_ok"],
        "WBHP_ok": result["WBHP_ok"]
    }, indent=2), flush=True)

print("CAMPANHA P1-P4 CONCLUIDA", flush=True)
