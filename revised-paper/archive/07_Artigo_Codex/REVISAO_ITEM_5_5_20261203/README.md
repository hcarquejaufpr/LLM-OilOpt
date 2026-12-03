# Figuras candidatas e redação do item 5.5

Derivados editoriais preparados em 03/12/2026. O artigo, os resultados originais e o pacote candidato à publicação não foram alterados. Não foram executadas simulações, otimizações, campanhas experimentais ou ajustes de modelos.

## Entregas

- `fig55_previsoes_e_opm.{svg,pdf,png}`: candidata à substituição da Tabela 5, dois painéis, 150 × 83 mm.
- `fig55_ganhos_minima_dispersao.{svg,pdf,png}`: candidata à substituição da Tabela 6, barras divergentes, 150 × 47 mm.
- `PROPOSTA_ITEM_5_5.md`: redação candidata e legendas; não inseridas no manuscrito.
- `suplementos/S1_previsoes_e_simulacoes_completas.csv`: dez registros política–formulação, com previsões, resultados físicos, erros, solicitação total, orçamento, excedente, horizonte e pressão máxima.
- `suplementos/S1_caso_base_nominal.csv`: caso-base nominal físico, oito injetores a 79,5 Sm³/d.
- `suplementos/S2_comparacao_minima_dispersao_completa.csv`: cinco pares físicos da formulação original, com valores e percentuais completos e excedentes de orçamento.
- `suplementos/S3_sete_simulacoes_complementares.csv`: sete execuções, comparação com a respectiva referência física e atendimento do orçamento.
- `suplementos/original_*.csv`: sete cópias byte a byte das tabelas-fonte, incluindo tabela física completa e vazões por injetor; nomes históricos como “uniforme” são preservados nas cópias, mas o comparador é denominado mínima dispersão nos derivados.
- `TABELAS_SUPLEMENTARES.md`: visualização textual das tabelas consolidadas, com precisão preservada.
- `gerar_figuras.py`, `VERIFICACAO.json` e `SHA256SUMS`: cálculo reproduzível, fontes e verificações de integridade.

## Precisão, interpretação e escala editorial

Os números foram lidos diretamente de CSV/JSON originais, incluindo a precisão registrada nos benchmarks privados e nos resultados físicos. As verificações comparam os dez pares de valores previstos com os benchmarks e os vinte valores simulados com os resultados físicos. Não foi empregado dado já arredondado do manuscrito. As porcentagens são derivadas em aritmética decimal com 50 dígitos de precisão e não sofrem arredondamento intermediário; os rótulos gráficos e o texto têm arredondamento apenas visual. O desenho usa ponto flutuante apenas na renderização, sem deslocar pontos coincidentes.

Erro da Figura A: `100*(OPM-previsto)/previsto`; sinal positivo indica subestimação pelo modelo. Variação da Figura B: `100*(otimizada-minima_dispersao)/minima_dispersao`; FWIT negativo representa redução. Não confundir esses dois contrastes.

A largura adotada, 150 mm, corresponde à seção de corpo do template local `07_Artigo_SMNE/Mundi_etg_template_atual-v2.docx` (A4 com margens de 30 mm). Foram inspecionados os PNG finais; SVG preserva texto vetorial editável e PDF incorpora fontes. PNG a 300 dpi, aproximadamente 1771 × 980 e 1771 × 555 pixels. Altura conjunta: 130 mm, sem legendas externas. A economia efetiva de páginas só poderá ser conferida no manuscrito final.

As linhas da Figura A guiam a leitura entre políticas discretas, não estimam uma fronteira física contínua. A coincidência de marcadores é real; em particular, P1 e P2 de N2 reutilizam os resultados físicos originais. Não são repetições independentes. O caso-base é físico; não foi criada uma previsão para ele.

O comparador de mínima dispersão mantém a soma solicitada da solução original, fixa o injetor 1 e respeita limites individuais. Não impõe epsilon de FWIT: a igualdade operacional não é igualdade de água acumulada. O suplemento mantém as violações nas duas distribuições. A comparação é complementar, posterior ao experimento primário com LLMs.

A avaliação das sete execuções é igualmente complementar. A repetição de P5 é avaliada sobre FOPT/FWIT registrados, sem inferir variância de repetibilidade nem equivalência estatística geral. A tolerância de WBHP é 0,001 bar; horizonte admite diferença inferior a 10⁻⁶ dia. Os orçamentos acumulados de FWIT são confrontados diretamente com epsilon, sem tolerância adicional.

## Rastreabilidade e reprodução aritmética

As fontes efetivamente usadas, com caminhos relativos ao projeto e hashes SHA-256, estão em `VERIFICACAO.json`. As cópias integrais do suplemento foram verificadas por hash, e cada fonte foi novamente verificada ao fim da geração. A faixa total foi conferida nos registros dos 51 cenários. As análises geométricas existentes foram apenas consultadas, com conferência aritmética do certificado de separação q2 + q4; não foi resolvido novo problema de pertinência ao fecho convexo.

Ambiente utilizado: Python, Matplotlib, NumPy e Pillow, com versões de Python/Matplotlib registradas em `VERIFICACAO.json`. Executar, a partir de qualquer diretório:

```bash
/tmp/fig04-editorial-venv/bin/python ${PROJECT_ROOT}/07_Artigo_Codex/REVISAO_ITEM_5_5_20261203/gerar_figuras.py
```

Esse comando somente lê os caminhos originais e regenera derivados neste diretório. O ambiente temporário pode não persistir; para outro ambiente, instalar `matplotlib==3.11.2`, `numpy==2.3.5` e `pillow==13.0.0`. Não utiliza OPM Flow ou solver. Os resultados científicos permanecem congelados; os novos percentuais são cálculos descritivos desses resultados.

O ZIP e os hashes deste trabalho são independentes do pacote candidato `LLM-OilOpt-v1.1-paper`, que permanece preservado e sem publicação.
