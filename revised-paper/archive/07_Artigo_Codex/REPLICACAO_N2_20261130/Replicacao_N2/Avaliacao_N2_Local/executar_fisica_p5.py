import json
import importlib.util
import os
import shutil
import subprocess
import hashlib
import time
import fcntl
from pathlib import Path

ROOT = Path.home() / "Pesquisa_Mestrado"
BUFFER = Path("${OPM_BUFFER}")
OUT = BUFFER / "REPLICACAO_N2_20261130"

assert os.path.ismount(BUFFER)
assert shutil.disk_usage(BUFFER).free > 5*1024**3
OUT.mkdir(exist_ok=True)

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

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2))
    tmp.replace(path)

for path, h in m.EXPECTED_SHA.items():
    assert sha(path) == h, f"Hash divergente: {path}"

ref = json.load(open("../private/reference.json"))
ref = ref["policies"]["P5"]
p = json.load(open("../N2.json"))

cases = {"P5_REF": ref["requested"]}
sources = {"P5_REF": "../private/reference.json"}

for name, cid in [
    ("P5_MIN", "C-323f892974a65dce"),
    ("P5_MAX", "C-23c3f0daca893200")
]:
    f = Path("avaliacao/cegos")/cid/"out/P5.json"
    o = json.loads(f.read_text())
    cases[name] = [o["requested"][w] for w in p["wells"]]
    sources[name] = str(f)

old = ROOT / (
    "05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI/"
    "validacao_fisica_n2/casos/P5"
)

# Conferir o deck f\u00edsico hist\u00f3rico.
receipt = json.loads(
    (old/"STAGING_RECEIPT.json").read_text()
)

for name, h in receipt["inputs_sha256"].items():
    assert sha(old/name) == h, name

for name in ["EGG_MODEL_ECL.DATA",
             "ACTIVE.INC", "mDARCY.INC"]:
    assert sha(old/name) == sha(m.TEMPLATE/name)

assert m.make_schedule(ref["requested"]).encode() == (
    old/"SCHEDULE_NEW.INC"
).read_bytes(), "Schedule de referencia divergente"

save(OUT/"PLANO.json", {
    "cases": cases,
    "sources": {
        k: {"path": v, "sha256": sha(Path(v))}
        for k,v in sources.items()
    },
    "executor_sha256": sha(Path(__file__)),
    "historical_executor_sha256": sha(src),
    "flow_sha256": sha(m.FLOW),
    "historical_staging": receipt
})

for name, q in cases.items():
    assert os.path.ismount(BUFFER)
    assert shutil.disk_usage(BUFFER).free > 5*1024**3

    case = OUT/name

    if case.exists():
        raise RuntimeError(
            f"Caso existente, recusando sobrescrever: {case}"
        )

    case.mkdir()
    for f in ["EGG_MODEL_ECL.DATA",
              "ACTIVE.INC", "mDARCY.INC"]:
        shutil.copy2(m.TEMPLATE/f, case/f)

    (case/"SCHEDULE_NEW.INC").write_text(
        m.make_schedule(q)
    )

    save(case/"INPUTS.json", {
        "requested": q,
        "source": sources[name],
        "hashes": {
            f.name: sha(f) for f in case.iterdir()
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
        "taskset", "-c", str(min(os.sched_getaffinity(0))),
        "mpirun", "-np", "1",
        str(m.FLOW), "EGG_MODEL_ECL.DATA"
    ]

    with (case/"flow.log").open("w") as log:
        r = subprocess.run(
            cmd, cwd=case, env=env,
            stdout=log, stderr=subprocess.STDOUT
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
        result["FWIT_OPM_sm3"] <= ref["epsilon_FWIT"]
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
    print(json.dumps(result, indent=2), flush=True)

print("CAMPANHA CONCLUIDA", flush=True)
