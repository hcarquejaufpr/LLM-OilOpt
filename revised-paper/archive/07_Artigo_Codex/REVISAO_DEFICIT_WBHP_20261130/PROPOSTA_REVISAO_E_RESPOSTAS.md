# Proposta editorial e respostas ao revisor

Texto candidato, separado do manuscrito. Fontes, coeficientes completos e conferências em `RELATORIO_TECNICO.md` e nos três pareceres. Nenhum documento do artigo foi alterado. A numeração 4.2/4.3 segue o pedido; a Rev2 local usa outras remissões internas, a harmonizar na incorporação aprovada.

## 1. Problemas estruturais

A descrição atual repete a construção incremental do modelo e a passagem de 39 para 51 casos, mas não define a função que produz dᵢ. Recomenda-se acrescentar essa função no fechamento do item 4.2 e explicitar sua transformação PWL no item 4.3, sem repetir a cronologia. Conservar a tabela de regimes de clipping e remeter à tabela de coeficientes no suplemento.

## 2. Problemas de argumento

A presença de WBHP=420 nos dados de origem não implica uma restrição de pressão satisfeita pelo MILP. A distinção entre aprendizado empírico da redução de entrega e garantia hidráulica precisa aparecer na própria definição da primeira camada. A permanência das políticas nos domínios de decisão também não implica interpolação na região amostrada.

## 3. Problemas de evidência

A calibração final usa 51 cenários de desenvolvimento, incluindo E3, e não constitui validação independente. A associação física usa estatísticas agregadas por poço–cenário. Não há identificação causal exclusiva do WBHP nem certificado de validade global da regressão. As figuras e a tabela de contingência sustentam apenas a interpretação qualificada proposta abaixo.

## 4. Problemas de clareza

Usar “vazão realizada prevista” para rᵢ e “média realizada no OPM Flow” para r̄ᵢᴼᴾᴹ. Evitar chamar rᵢ simplesmente de vazão “efetivamente realizada”. Distinguir S=Σq, dimensional, da forma normalizada U, denominada Q no benchmark. Se o artigo mantiver Q como normalização, substituir U por Q consistentemente, sem alterar o código ou os artefatos originais. Especificar pressão em bar absoluto e vazões em Sm³/d.

## 5. Proposta revisada

### Item 4.2 — complemento proposto

A primeira camada estima a redução média da entrega de água em relação aos setpoints de injeção. Seu alvo de ajuste é max(0,qᵢ−r̄ᵢᴼᴾᴹ), em que r̄ᵢᴼᴾᴹ é a média temporal ponderada da vazão de injeção no horizonte de 3.600 dias. Definindo S=Σⱼqⱼ, U=(S−600)/20 e xᵢ=(qᵢ−80)/20, a expressão ajustada é

\[
 d_i=a_i+b_ix_i+c_iU+e_ix_i^2+f_iU^2.
\]

Os coeficientes finais são apresentados no material suplementar. INJECT1 depende somente do total solicitado; INJECT3 contém termos linear e quadrático da solicitação individual e do total; INJECT6–INJECT8 possuem modelos afins nessas duas variáveis; e INJECT2, INJECT4 e INJECT5 têm déficit identicamente nulo. A regressão não impõe positividade à predição bruta. A entrega prevista é obtida por rᵢ=qᵢ−clip(dᵢ,0,qᵢ), garantindo 0≤rᵢ≤qᵢ.

O limite de pressão de fundo de 420 bar absoluto integra as simulações usadas na construção do modelo, mas o WBHP não é uma entrada da regressão. Nos 51 cenários, todos os 150 pares poço–cenário com déficit observado superior a 10⁻⁴ Sm³/d atingiram esse limite; outros oito pares chegaram a pelo menos 419,9 bar sem déficit significativo. O padrão é compatível com representação indireta de efeitos da limitação de entrega sob a configuração simulada. Entretanto, o déficit médio não identifica sua causa exclusiva, e o clipping não garante satisfação de uma restrição de pressão no modelo de otimização.

A base final cobre totais solicitados entre 556 e 636 Sm³/d e somas das médias realizadas entre 556 e 632,277 Sm³/d. As políticas P1–P3 do benchmark estão abaixo dessas duas faixas; P4 e P5 usam q₇=147 Sm³/d, acima do máximo individual amostrado de 139,5 Sm³/d. Além disso, todos os vetores de políticas estão fora do fecho convexo dos setpoints dos 51 cenários: q₂+q₄=69 Sm³/d nas políticas, enquanto essa soma é sempre pelo menos 89 Sm³/d na base de ajuste. A validação posterior no OPM Flow fornece verificações dessas decisões específicas, sem estabelecer validade global do modelo fora da cobertura de desenvolvimento.

**Nota editorial de aplicação:** o último parágrafo refere-se ao benchmark N0/v3 e N1 equivalente. Caso N2 integre o corpo do artigo, acrescentar: “Na extensão N2, P1–P3 também extrapolam inferiormente os totais; P5 usa q₇=147 e q₃=140,25 Sm³/d, superando os máximos calibrados 139,5 para ambos. N2/P4 permanece dentro dos intervalos marginais, porém também está fora do fecho convexo do ajuste.” Não substituir automaticamente os números originais por resultados N2.

### Item 4.3 — complemento proposto

Na primeira camada, os termos x₃² e U² são substituídos pelas interpolantes lineares por partes Lₓ(x₃) e Lᵤ(U), com 10 e 23 nós, respectivamente, mantendo os demais déficits afins ou nulos. Assim,

\[
 d_3^{PWL}=a_3+b_3x_3+c_3U+e_3L_x(x_3)+f_3L_U(U).
\]

Cada interpolante é representada por combinação convexa dos nós com adjacência SOS2 ou formulação MILP equivalente. O clipping é imposto por disjunção linear com seleção binária dos três regimes, de modo exato em relação ao déficit PWL especificado. Nos 51 cenários, os regimes baixo, intermediário e alto ocorreram em 220, 188 e 0 dos 408 pares poço–cenário; nas políticas P1–P5, em 25, 15 e 0 dos 40 pares, respectivamente. No ajuste, o regime baixo reúne 153 zeros estruturais e 67 predições negativas. Em N0/N1, esses valores se dividem em 9 negativos e 16 zeros à tolerância de 10⁻¹⁰ Sm³/d; em N2, em 10 negativos e 15 zeros. As contagens são iguais nas avaliações contínua e PWL.

A interpolação não extrapola os nós públicos; isso não equivale a operar dentro da região empiricamente coberta pelos 51 cenários. Os limites auxiliares de déficit e vazão realizada destinam-se à construção de constantes Big-M e não acrescentam restrições ao conjunto viável. WBHP≤420 bar permanece uma verificação externa pelo OPM Flow. Portanto, o gap zero certifica o ótimo global do MILP formulado, sem certificar pressão por meio do surrogate ou otimalidade física global do reservatório.

### Resposta proposta — comentário sobre WBHP

Propomos esclarecer nos itens 4.2 e4.3 que o modelo estima o déficit médio a partir das vazões solicitadas individuais e totais, utilizando respostas de simulações que já aplicavam o limite de WBHP de 420 bar absoluto. Nos 51 cenários de desenvolvimento, os 150 pares poço–cenário com déficit observado >10⁻⁴ Sm³/d atingiram 420 bar; nas políticas P1–P5, os 11 pares com déficit também atingiram o limite, tanto no benchmark N0/N1 como na extensão N2. Essa associação é compatível com uma representação empírica indireta da redução de entrega sob a configuração simulada, mas não demonstra causalidade exclusiva nem equivale a impor WBHP≤420 no MILP. O clipping apenas mantém a vazão prevista no intervalo [0,qᵢ]. A proposta inclui a expressão do déficit, os coeficientes no suplemento e a figura da associação com WBHP, preservando a pressão como verificação física externa.

### Resposta proposta — comentário sobre domínio de validade

A análise dos 51 cenários identificou totais solicitados de 556–636 Sm³/d e somas das médias realizadas de 556–632,277 Sm³/d; os intervalos individuais constam da tabela suplementar. P1–P3 encontram-se abaixo das duas faixas. No benchmark N0/N1, P4 e P5 usam q₇=147 Sm³/d, acima do máximo amostrado 139,5; em N2/P5, q₇=147 e q₃=140,25 também superam os máximos calibrados. Todas as políticas estão fora do fecho convexo dos setpoints de ajuste, mesmo quando seus totais e intervalos individuais se sobrepõem aos da base. Propomos explicitar essas extrapolações no texto e na figura de domínio. A avaliação do grafo PWL ocorre dentro dos seus nós públicos, mas isso não garante cobertura empírica da calibração. Os resultados existentes do OPM Flow verificam pontualmente as políticas e não estabelecem validade global fora da região amostrada.

As respostas estão redigidas como **propostas**, pois a revisão do manuscrito ainda não foi aplicada. Após incorporação aprovada, ajustar o tempo verbal e informar os números de página/figura da versão final.

### Figuras sugeridas

Priorizar `fig04_dominio` e `fig03_deficit_WBHP` no corpo; manter `fig01_clipping` e `fig02_solicitada_realizada` no suplemento. As legendas completas e condições dos cortes estão no relatório técnico. Se o artigo mantiver apenas o benchmark P2v3/N0, a versão final deve apresentar N2 em material suplementar ou em seção própria aprovada, preservando a separação entre formulações.

## 6. Avaliação de Henrique

- Aprovar a redação e o espaço destinado à tabela dos coeficientes e ao domínio individual.
- Confirmar a numeração corrente dos itens, equações e figuras antes da incorporação manual.
- Decidir se N2 pertence ao corpo do artigo ou somente ao suplemento.
- Aprovar a qualificação da associação com WBHP e a descrição explícita da extrapolação.
- Nenhuma alteração de critério, coeficiente ou formulação é proposta. Nenhum texto foi inserido automaticamente no artigo.
