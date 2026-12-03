# Revisão de déficit, clipping e WBHP — 30/11/2026

Começar pelo [relatório técnico](RELATORIO_TECNICO.md). As [propostas de revisão de 4.2/4.3 e respostas ao revisor](PROPOSTA_REVISAO_E_RESPOSTAS.md) estão separadas do manuscrito. As [tabelas completas](RESULTADOS_CALCULADOS.md) são geradas pelo código.

| Figura | PNG 300 dpi | SVG vetorial |
|---|---|---|
| Déficit antes/depois do clipping | [PNG](figuras/fig01_clipping.png) | [SVG](figuras/fig01_clipping.svg) |
| Vazões solicitadas e realizadas | [PNG](figuras/fig02_solicitada_realizada.png) | [SVG](figuras/fig02_solicitada_realizada.svg) |
| Déficit observado e WBHP | [PNG](figuras/fig03_deficit_WBHP.png) | [SVG](figuras/fig03_deficit_WBHP.svg) |
| Domínio e políticas | [PNG](figuras/fig04_dominio.png) | [SVG](figuras/fig04_dominio.svg) |

Prioridade para o corpo do artigo: domínio e associação com WBHP. Curvas de clipping e comparação detalhada das vazões podem permanecer no suplemento. As condições dos cortes analíticos e as limitações estão nas legendas propostas do relatório.

Código principal: [analisar.py](analisar.py); conferência física independente: [analise_darcy.py](analise_darcy.py). Dependências em [requirements.txt](requirements.txt). A execução exige os arquivos originais nas posições relativas do repositório; este pacote contém somente análises derivadas, sem redistribuir datasets ou resultados-fonte.

Pareceres: [Gauss](PARECER_GAUSS.md), [Darcy](PARECER_DARCY.md), [Newton](PARECER_NEWTON.md). Fontes da análise principal: [manifesto SHA-256](MANIFESTO_FONTES.json). A contagem literal de sinais deve ser lida com a [tabela de precisão](precisao_deficit.csv): um d negativo N0/N1 é zero numérico.

Nenhum artigo, modelo, benchmark ou resultado experimental foi modificado; nenhum OPM Flow foi executado.
