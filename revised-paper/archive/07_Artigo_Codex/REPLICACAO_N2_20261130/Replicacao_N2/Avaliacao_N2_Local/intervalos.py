import json
from math import sqrt, comb
from pathlib import Path
from statistics import NormalDist

def wilson(k, n, alpha=0.05):
    z = NormalDist().inv_cdf(1-alpha/2)
    p = k/n
    d = 1+z*z/n
    c = (p+z*z/(2*n))/d
    h = z*sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return [max(0,c-h), min(1,c+h)]

def resumo(n, ambos, so_b, so_a):
    k = so_b+so_a
    p = min(1, 2*sum(comb(k,i)
            for i in range(min(so_b,so_a)+1))/2**k)
    lb, ub = wilson(so_b,n,0.025)
    la, ua = wilson(so_a,n,0.025)
    return {
        "pares": n,
        "A": (ambos+so_a)/n,
        "IC95_A": wilson(ambos+so_a,n),
        "B": (ambos+so_b)/n,
        "IC95_B": wilson(ambos+so_b,n),
        "diferenca_B_A": (so_b-so_a)/n,
        "IC95_B_A_conservador": [lb-ua,ub-la],
        "mcnemar_p": p
    }

r = json.loads(Path("RESULTADO_AB.json").read_text())

out = {}
for nome, x in r.items():
    out[nome] = resumo(
        x["pares_completos"],
        x["ambos_consistentes"],
        x["somente_B_consistente"],
        x["somente_A_consistente"])

out["sensibilidade"] = resumo(39,37,1,1)
out["original_N2"] = resumo(16,10,6,0)

Path("sensibilidade/INTERVALOS.json").write_text(
    json.dumps(out,indent=2))

print(json.dumps(out,indent=2))
