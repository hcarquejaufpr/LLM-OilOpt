# Figura 2 — revisão editorial de fig04_dominio

Entrega em 01/12/2026 para o item 4.4 — POLÍTICAS OPERACIONAIS E BENCHMARKS DE REFERÊNCIA. Versão separada; os arquivos originais e o gerador `../analisar.py` foram preservados. O manuscrito não foi editado.

Arquivos: [SVG vetorial](fig04_dominio_revisada.svg), [PNG](fig04_dominio_revisada.png) e [TIFF com compressão LZW sem perdas](fig04_dominio_revisada.tiff). Os dois formatos raster têm 2130 × 1920 pixels a 300 dpi; dimensão de composição 18,03 × 16,26 cm. O PNG registra 299,9994 dpi por arredondamento da unidade de metadados; o TIFF registra 300 dpi. Recomenda-se inserção na largura total disponível do artigo, mantendo a proporção.

## Alterações

- Painel (a): título “Vazões totais solicitadas e realizadas”; “51 cenários de calibração”; quatro séries renomeadas como “Formulação original — MILP”, “Formulação original — OPM Flow”, “Formulação ampliada — MILP” e “Formulação ampliada — OPM Flow”. Os nomes descrevem as referências matemáticas, sem confundi-las com níveis experimentais com LLMs.
- Destaque cinza discreto e legenda da faixa **solicitada** 556–636 Sm³/d. O sombreado horizontal da versão anterior foi retirado para tornar inequívoco que o novo destaque corresponde apenas à entrada solicitada. As observações realizadas foram mantidas integralmente.
- Painel (b): título “Faixas individuais de calibração e políticas”; barras cinza mantidas; cores P1–P5 preservadas exatamente pela mesma paleta viridis. Triângulos identificam a formulação original e quadrados, a ampliada, com legenda explícita.
- Os 80 marcadores individuais foram distribuídos em dez posições verticais por injetor para revelar coincidências; apenas a posição dentro da categoria foi deslocada. Nenhuma coordenada de vazão foi deslocada. No painel (a), símbolos de tamanhos diferentes tornam visíveis coincidências mantendo as coordenadas exatas. As legendas ficam fora dos gráficos, e cada política recebe um único rótulo no painel (a).
- Nota explícita distingue faixas marginais do fecho convexo multidimensional. As linhas entre políticas no painel (a), preservadas da versão original, são guias visuais; não representam soluções intermediárias validadas.

## Integridade e verificação

O código lê somente tabelas, dataset e referências já existentes, sem importar executores, simular, ajustar modelos ou otimizar políticas. Foram conferidos:

- 51 identificadores únicos de calibração, com a mesma fonte e SHA-256 do manifesto anterior;
- dez políticas (cinco por formulação), com as 80 vazões individuais exatamente iguais às referências originais;
- totais solicitados e realizados da tabela original, reconciliados com as linhas por injetor à tolerância de 10⁻⁸ Sm³/d, sem substituir nem arredondar os valores usados no desenho;
- extremos das oito faixas individuais, iguais aos dados dos 51 cenários;
- hashes das três tabelas e das figuras originais contra `../MANIFESTO_ENTREGA.json`;
- hashes de todos os arquivos preexistentes desta pasta de análise antes e depois da geração;
- resolução dos formatos raster e igualdade exata de seus pixels RGB.

Escalas numéricas lineares, limites dos eixos de vazão, unidades e resultados preservados. A altura foi ampliada para acomodar os marcadores e legendas. A inspeção visual do PNG final confirmou separação dos títulos, rótulos e legendas. O [registro de integridade](VERIFICACAO_INTEGRIDADE.json) contém hashes, contagens, resolução e ambiente.

## Legenda para o artigo

Figura 2 – Comparação entre as soluções das políticas operacionais e a cobertura dos dados de calibração do modelo reduzido: (a) vazões totais solicitadas e realizadas; (b) faixas de vazões individuais solicitadas (Elaborado pelos autores, 2026).

## Reprodução e handoff

Executar `python3 gerar_fig04_revisada.py` com as dependências de `requirements.txt`. O script resolve os caminhos relativamente ao projeto e escreve somente nesta pasta revisada. Ambiente utilizado nesta entrega: `/tmp/fig04-editorial-venv/bin/python`.

Trabalho concluído: três formatos exportados e dados conferidos; nenhum benchmark modificado. A inserção da Figura 2 no manuscrito permanece a cargo do autor, fora do escopo desta revisão gráfica.
