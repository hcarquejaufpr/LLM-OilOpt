"""Extração somente de leitura de 51 outputs OPM existentes, sem simulação."""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from opm.io.ecl import ESmry

ROOT = Path('${PROJECT_ROOT}')
BASE = ROOT / '03_Modelo_Reduzido/P2_ARTIGO_20261022'
OUT = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def csvrows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

cal = csvrows(BASE / 'P2_CAMADA1_DATASET.csv')
ids = {r['case_id'] for r in cal}
assert len(cal) == len(ids) == 51
assert Counter(r['source'] for r in cal) == {'stage2': 27, 'p2_e1': 12, 'p2_e3': 12}

# Filter eligible identifiers before consuming any measurement from Stage2.
stage2_path = ROOT / '03_Modelo_Reduzido/CAMPANHA_CONTROLADA_ETAPA2_20261019/REQUESTED_VS_REALIZED.csv'
stage2 = [r for r in csvrows(stage2_path) if r['case_id'] in ids]
paths = {r['case_id']: Path(r['summary_path']) for r in stage2}
expected = {(r['case_id'], r['well']): int(r['derating_steps']) for r in stage2}
inputs = [BASE/'P2_CAMADA1_DATASET.csv', stage2_path]
for source, table, dirname in [
    ('p2_e1', 'P2_E1_REQUESTED_VS_REALIZED.csv', 'cases'),
    ('p2_e3', 'P2_E3_REQUESTED_VS_REALIZED.csv', 'cases_e3'),
]:
    inp = BASE / table
    inputs.append(inp)
    selected = [r for r in csvrows(inp) if r['case_id'] in ids]
    expected.update({(r['case_id'], r['well']): int(r['derating_steps']) for r in selected})
    for r in cal:
        if r['source'] == source:
            paths[r['case_id']] = BASE / dirname / r['case_id'] / 'EGG_MODEL_ECL.SMSPEC'
assert set(paths) == ids and len(expected) == 408

source_hashes = {str(p): sha(p) for p in inputs}
for p in paths.values():
    for suffix in ['.SMSPEC', '.UNSMRY', '.ESMRY']:
        q = p.with_suffix(suffix)
        if q.exists():
            source_hashes[str(q)] = sha(q)

counts = Counter()
by_source = {}
by_case = {}
anomalies = []
fields = ['case_id', 'source', 'well', 'time_days', 'requested_sm3_day',
          'WWIR_sm3_day', 'WBHP_barsa', 'partial_rate', 'pressure_ge419_999']
with gzip.open(OUT/'series_temporais_cal51.csv.gz', 'wt', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for c in cal:
        cid = c['case_id']
        local = Counter()
        summary = ESmry(str(paths[cid]))
        times = [float(x) for x in summary['TIME']]
        assert len(times) == 120 and abs(times[-1] - 3600) < 1e-6
        assert all(b > a for a, b in zip(times, times[1:]))
        for i in range(1, 9):
            well = f'INJECT{i}'
            req = float(c[f'{well}_req'])
            rates = [float(x) for x in summary[f'WWIR:{well}']]
            bhps = [float(x) for x in summary[f'WBHP:{well}']]
            assert len(rates) == len(bhps) == len(times)
            n_derated = 0
            for t, rate, bhp in zip(times, rates, bhps):
                assert all(math.isfinite(x) for x in [t, rate, bhp])
                derated = rate < req - 1e-4
                partial = rate > 0 and derated
                hit = bhp >= 419.999
                n_derated += derated
                local['records'] += 1
                local['derated'] += derated
                local['partial'] += partial
                local['partial_and_pressure'] += partial and hit
                local['partial_without_pressure'] += partial and not hit
                local['zero_rate'] += rate == 0
                if partial and not hit:
                    anomalies.append(dict(case_id=cid,well=well,time_days=t,rate=rate,WBHP=bhp))
                w.writerow(dict(case_id=cid,source=c['source'],well=well,time_days=t,
                    requested_sm3_day=req,WWIR_sm3_day=rate,WBHP_barsa=bhp,
                    partial_rate=partial,pressure_ge419_999=hit))
            assert n_derated == expected[(cid, well)], (cid, well, n_derated, expected[(cid, well)])
        by_case[cid] = dict(local)
        by_source.setdefault(c['source'], Counter()).update(local)
        counts.update(local)

changed = [p for p,h in source_hashes.items() if sha(Path(p)) != h]
result = dict(natureza='Extração documental e aritmética de séries OPM já existentes; não é nova simulação',
    leitor='opm.io.ecl.ESmry já instalado',scenarios=51,well_scenario_pairs=408,
    criteria={'partial':'WWIR > 0 and WWIR < requested - 1e-4 Sm3/day',
        'pressure':'WBHP >= 419.999 BARSA','universe':'51 IDs do dataset final, 120 relatórios por cenário e 8 injetores'},
    counts=dict(counts),by_source={k:dict(v) for k,v in by_source.items()},by_case=by_case,
    anomalies=anomalies,source_hashes=source_hashes,sources_changed=changed,
    temporal_csv_sha256=sha(OUT/'series_temporais_cal51.csv.gz'))
(OUT/'RESULTADO_TEMPORAL.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
assert not changed
print(json.dumps({'counts':dict(counts),'by_source':result['by_source'],'sources_checked':len(source_hashes),'changed':changed},ensure_ascii=False))
