import json
from pathlib import Path
from collections import Counter, defaultdict
from math import comb

base = Path("avaliacao")
resultados = json.loads(
    (base / "resultados_candidatos.json").read_text())
mapa = json.loads(
    (base / "mapa_restrito.json").read_text())
matriz = json.loads(
    Path("../matriz.json").read_text())

meta = {x["run_id"]: x for x in matriz}
assert len(resultados) == 79
assert len(meta) == 80
assert len(mapa) == 79
assert len(set(mapa.values())) == 79
assert len({x["candidate"] for x in resultados}) == 79

saida = {}

for criterio in ("primary", "historical"):
    pares = defaultdict(dict)
    contagem = {"A": Counter(), "B": Counter()}

    for r in resultados:
        m = meta[mapa[r["candidate"]]]
        cond = m["condition"]
        status = r[criterio]
        contagem[cond][status] += 1
        assert cond not in pares[m["pair"]]
        pares[m["pair"]][cond] = status

    completos = [
        p for p in pares.values()
        if set(p) == {"A", "B"}
    ]
    assert len(completos) == 39

    ok = "FIVE_POINTS_CONSISTENT"
    n = len(completos)

    aa = sum(p["A"] == ok and p["B"] == ok
             for p in completos)
    bb = sum(p["A"] != ok and p["B"] == ok
             for p in completos)
    cc = sum(p["A"] == ok and p["B"] != ok
             for p in completos)
    dd = n - aa - bb - cc

    k = bb + cc
    pv = min(1, 2 * sum(comb(k, i)
             for i in range(min(bb, cc)+1))/2**k)

    saida[criterio] = {
        "contagem_total": contagem,
        "pares_completos": n,
        "ambos_consistentes": aa,
        "somente_B_consistente": bb,
        "somente_A_consistente": cc,
        "nenhum_consistente": dd,
        "taxa_A": (aa+cc)/n,
        "taxa_B": (aa+bb)/n,
        "diferenca_B_A": (bb-cc)/n,
        "mcnemar_p": pv
    }

Path("RESULTADO_AB.json").write_text(
    json.dumps(saida, indent=2))
print(json.dumps(saida, indent=2))
