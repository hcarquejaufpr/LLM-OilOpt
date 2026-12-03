#!/usr/bin/env python3
"""Revisão exclusivamente gráfica; lê valores existentes, sem ajustar modelos."""
from pathlib import Path
import csv
import hashlib
import json
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/fig04-editorial-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from PIL import Image

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
ROOT = BASE.parents[1]
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
protected = {str(p.relative_to(BASE)): sha(p) for p in BASE.rglob('*')
             if p.is_file() and OUT not in p.parents}
sources = {}
def read_csv(p):
    sources[str(p.relative_to(ROOT))] = sha(p)
    with p.open() as f:
        return list(csv.DictReader(f))

cal = read_csv(ROOT / '03_Modelo_Reduzido/P2_ARTIGO_20261022/P2_CAMADA1_DATASET.csv')
totals = read_csv(BASE / 'politicas_totais.csv')
rows = read_csv(BASE / 'dados_poco_cenario.csv')
ranges = read_csv(BASE / 'dominio_calibracao.csv')
prior = json.loads((BASE / 'MANIFESTO_FONTES.json').read_text())['fontes_sha256']
delivery = json.loads((BASE / 'MANIFESTO_ENTREGA.json').read_text())
for name in ['politicas_totais.csv', 'dados_poco_cenario.csv', 'dominio_calibracao.csv',
             'figuras/fig04_dominio.svg', 'figuras/fig04_dominio.png']:
    assert sha(BASE / name) == delivery[name], name
for name, digest in sources.items():
    if name in prior:
        assert digest == prior[name], name
assert len(cal) == 51 and len({r['case_id'] for r in cal}) == 51
assert len(totals) == 10 and len(rows) == 488
groups = ['N0/N1', 'N2']
policies = ['P1', 'P2', 'P3', 'P4', 'P5']
qcal = [float(r['Qtotal_req']) for r in cal]
rcal = [float(r['Qtotal_real']) for r in cal]
assert (min(qcal), max(qcal)) == (556., 636.)
for g in groups:
    refpath = ROOT / '05_Experimentos_LLM/P2_COMPLEMENTAR_MUNDI' / ('N1' if g == 'N0/N1' else 'N2') / 'evaluator_private/REFERENCIA_P2_PRIVADA_V3.json'
    sources[str(refpath.relative_to(ROOT))] = sha(refpath)
    assert sha(refpath) == prior[str(refpath.relative_to(ROOT))]
    ref = json.loads(refpath.read_text())['policies']
    for p in policies:
        rr = [r for r in rows if r['group'] == g and r['case_id'] == p]
        tt = next(r for r in totals if r['group'] == g and r['policy'] == p)
        assert len(rr) == 8
        assert [float(next(r['q'] for r in rr if r['well'] == f'INJECT{i}'))
                for i in range(1, 9)] == ref[p]['requested']
        for key, col in [('Q', 'q'), ('R_model', 'r_pwl'), ('R_OPM', 'r_OPM')]:
            assert abs(sum(float(r[col]) for r in rr) - float(tt[key])) < 1e-8
for i in range(1, 9):
    well = f'INJECT{i}'
    vals = [float(r['q']) for r in rows if r['group'] == 'cal51' and r['well'] == well]
    bb = next(r for r in ranges if r['well'] == well)
    assert (min(vals), max(vals)) == (float(bb['q_min']), float(bb['q_max']))

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8,
    'axes.titlesize': 9, 'axes.labelsize': 8, 'legend.fontsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False,
    'svg.fonttype': 'none', 'savefig.dpi': 300})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 6.4))
fig.subplots_adjust(left=.10, right=.985, bottom=.31, top=.92, wspace=.35)
colors = {'N0/N1': '#0072B2', 'N2': '#D55E00'}
markers = {'N0/N1': '^', 'N2': 's'}
names = {'N0/N1': 'Formulação original', 'N2': 'Formulação ampliada'}
a.axvspan(556, 636, color='#dddddd', alpha=.35, zorder=0)
a.scatter(qcal, rcal, s=15, color='#666666', alpha=.6,
          label='51 cenários de calibração', zorder=2)
for g in groups:
    tt = [r for r in totals if r['group'] == g]
    x = [float(r['Q']) for r in tt]
    y = [float(r['R_model']) for r in tt]
    # Nested hollow/filled glyphs keep coincident P1/P2 visible at exact coordinates.
    a.plot(x, y, color=colors[g], marker=markers[g], ms=6 if g == groups[0] else 3,
           mfc='white' if g == groups[0] else colors[g], mew=.8, lw=.7,
           label=names[g] + ' — MILP', zorder=3)
    a.scatter(x, [float(r['R_OPM']) for r in tt], color=colors[g],
              marker='x' if g == groups[0] else '+', s=32 if g == groups[0] else 21,
              linewidths=.8, label=names[g] + ' — OPM Flow', zorder=4)
# One policy label per pair of formulations, without duplicating coincident text.
for j, p in enumerate(policies):
    tt = [r for r in totals if r['policy'] == p]
    x = np.mean([float(r['Q']) for r in tt])
    y = np.mean([float(r['R_model']) for r in tt])
    a.annotate(p, (x, y), xytext=(7, -13 if p == 'P5' else 7),
               textcoords='offset points', fontsize=7, color='#333333')
a.set(title='(a) Vazões totais solicitadas\ne realizadas',
      xlabel='Vazão total solicitada (Sm³/d)', ylabel='Vazão total realizada (Sm³/d)')
# Original numeric limits and ticks, reconstructed from the original autoscaling.
a.set_xlim(min(float(r['Q']) for r in totals) - .05*(max(qcal)-min(float(r['Q']) for r in totals)),
           max(float(r['Q']) for r in totals) + .05*(max(qcal)-min(float(r['Q']) for r in totals)))
a.set_ylim(420 - .05*(max(rcal)-420), max(rcal) + .05*(max(rcal)-420))
a.set_xticks([450, 500, 550, 600]); a.set_yticks([450, 500, 550, 600])

for i in range(8):
    well = f'INJECT{i+1}'
    bb = next(r for r in ranges if r['well'] == well)
    b.plot([float(bb['q_min']), float(bb['q_max'])], [i, i],
           color='#999999', lw=4, solid_capstyle='butt', zorder=1)
    # Ten display lanes per injector. Only the categorical ordinate is offset;
    # every flow remains at its original abscissa, including all coincidences.
    for j, p in enumerate(policies):
        for k, g in enumerate(groups):
            val = next(float(r['q']) for r in rows
                       if r['group'] == g and r['case_id'] == p and r['well'] == well)
            offset = -.40 + (2*j+k)*(.8/9)
            b.scatter(val, i+offset, s=8, marker=markers[g],
                      color=plt.cm.viridis(j/4), edgecolor='k', linewidth=.25, zorder=3)
b.set_yticks(range(8), [str(i) for i in range(1, 9)])
b.set_ylim(7.55, -.55); b.set_xlim(28.875, 152.625)
b.set_xticks([40, 60, 80, 100, 120, 140])
b.set(title='(b) Faixas individuais de\ncalibração e políticas',
      xlabel='Vazão solicitada individual (Sm³/d)', ylabel='Injetor')
for ax in (a, b):
    ax.grid(alpha=.15); ax.set_axisbelow(True)
ha, la = a.get_legend_handles_labels()
ha.append(Patch(facecolor='#dddddd', alpha=.35))
la.append('Faixa solicitada: 556–636 Sm³/d')
a.legend(ha, la,
         loc='upper left', bbox_to_anchor=(-.13, -.16), frameon=False,
         handlelength=2, labelspacing=.65, fontsize=7)
hp = [Line2D([], [], marker='o', ls='', color=plt.cm.viridis(j/4),
             label=p, ms=4) for j, p in enumerate(policies)]
lp = b.legend(handles=hp, ncol=3, loc='upper left', bbox_to_anchor=(-.02, -.16),
              frameon=False, columnspacing=1.2, handletextpad=.4, fontsize=7)
b.add_artist(lp)
hf = [Line2D([], [], marker=markers[g], ls='', color='#444444',
             label=names[g], ms=4) for g in groups]
hf.append(Line2D([], [], color='#999999', lw=4,
                 label='Faixa individual dos 51 cenários'))
b.legend(handles=hf, loc='upper left', bbox_to_anchor=(-.02, -.265),
         frameon=False, fontsize=7, labelspacing=.6)
fig.text(.5, .012, 'Faixas marginais; não representam o fecho convexo multidimensional.',
         ha='center', fontsize=7, color='#555555')
stem = OUT / 'fig04_dominio_revisada'
for ext in ['svg', 'png', 'tiff']:
    kw = {'pil_kwargs': {'compression': 'tiff_lzw'}} if ext == 'tiff' else {}
    fig.savefig(stem.with_suffix('.'+ext), dpi=300, **kw)
plt.close(fig)
assert all(sha(BASE / p) == h for p, h in protected.items())
raster = {}
for ext in ['png', 'tiff']:
    with Image.open(stem.with_suffix('.'+ext)) as im:
        raster[ext] = {'pixels': im.size, 'dpi': [float(v) for v in im.info['dpi']]}
        assert all(abs(x-300) < .01 for x in im.info['dpi'])
with Image.open(stem.with_suffix('.png')) as pn, Image.open(stem.with_suffix('.tiff')) as ti:
    assert np.array_equal(np.asarray(pn.convert('RGB')), np.asarray(ti.convert('RGB')))
manifest = {'fontes_sha256': sources, 'originais_preservados_sha256': protected,
    'checagens': {'cenarios': 51, 'politicas_por_formulacao': 5,
        'pontos_individuais_politicas': 80, 'totais_e_faixas_conferidos': True,
        'vazoes_identicas_as_referencias': True, 'raster_rgb_identico': True,
        'arquivos_preexistentes_inalterados': True},
    'raster': raster,
    'ambiente': {'matplotlib': matplotlib.__version__, 'numpy': np.__version__},
    'arquivos_sha256': {p.name: sha(p) for p in [Path(__file__),
        *(stem.with_suffix('.'+ext) for ext in ['svg', 'png', 'tiff'])]}}
(OUT / 'VERIFICACAO_INTEGRIDADE.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False)+'\n')
print(json.dumps(manifest['checagens'], ensure_ascii=False))
print(json.dumps(raster))
