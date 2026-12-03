# Formulação MILP exata do problema P2 público

A instância e todos os coeficientes são lidos de `shared/problema_p2_public.json`. Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (t_i) o déficit efetivamente cortado e (r_i=q_i-t_i) a vazão realizada. A função objetivo é maximizar FOPT. O parâmetro de execução é \(\epsilon_{FWIT}\).

## Conjunto viável e funções

Imponho somente \(q_1=79.5\), os intervalos públicos de \(q_2,\ldots,q_8\), \(\sum_iq_i\le636\), \(FWIT\le\epsilon_{FWIT}\), e as igualdades que definem as funções públicas. As características são

\[
Q=(\sum_iq_i-600)/20,\quad o_i=(q_i-80)/20,\quad
R=\sum_ir_i,\quad Z=(R-600)/20,\quad a_i=(r_i-80)/20.
\]

Cada déficit é exatamente a combinação dos termos `intercept`, `own`, `Q`, `own2` e `Q2` que constam no objeto `layer1_deficit_models` para aquele poço. `own2_INJECT3` e `Q2` são **interpoladores lineares** nos nós públicos, aplicados a \(o_3\) e \(Q\). Entradas vazias dão \(d_i=0\). A função final é

\[
FOPT=\beta_0+\sum_{i=1}^8\beta_i a_i+\beta_{Z2}P_{Z2}(Z),\qquad
FWIT=\gamma_0+\gamma_ZZ,
\]

com todos os coeficientes exatamente como fornecidos em `layer2`. \(P_{Z2}\) também interpola linearmente os nós públicos. Nenhuma dessas funções é substituída por uma quadrática.

## Grafos das interpolações

Para cada função pública \(P\), com nós estritamente crescentes \((x_j,v_j)\), introduzo \(\lambda_j\ge0\) e binárias \(s_j\) para os segmentos \(j=0,\ldots,n-2\):

\[
\sum_j\lambda_j=1,\quad\sum_js_j=1,\quad
x=\sum_jx_j\lambda_j,\quad P(x)=\sum_jv_j\lambda_j,
\]
\[
\lambda_0\le s_0,\quad \lambda_{n-1}\le s_{n-2},\quad
\lambda_j\le s_{j-1}+s_j\quad(1\le j\le n-2).
\]

Assim, apenas os dois extremos de um segmento podem receber peso positivo. O grafo é exatamente a interpolação linear entre nós consecutivos, inclusive nas extremidades, sem extrapolação. As faixas dos argumentos decorrem dos domínios públicos, da capacidade e das definições de \(r_i\); os nós extremos publicados cobrem essas faixas. Não há restrição de domínio adicional sobre os déficits ou as vazões realizadas.

## Corte exato

Os `deficit_bounds` públicos são limites válidos auxiliares \(L_i\le d_i\le U_i\), apenas para escolher constantes Big-M. Para todos os poços com déficit não nulo, \(U_i<\min q_i\). Portanto, em todo o conjunto viável original,
\[
\operatorname{clip}(d_i,0,q_i)=\max(0,d_i).
\]
Introduzo a binária \(b_i\), que vale 1 na região de déficit positivo, e imponho
\[
t_i\ge0,\quad t_i\ge d_i,\quad t_i\le U_i b_i,\quad
t_i\le d_i-L_i(1-b_i),\quad r_i=q_i-t_i.
\]
Se \(b_i=0\), essas desigualdades dão \(t_i=0\) e \(d_i\le0\); se \(b_i=1\), dão \(t_i=d_i\) e \(d_i\ge0\). Em \(d_i=0\), ambas as binárias descrevem a mesma solução física. A coluna `regimes` informa esses valores experimentais; poços cujo déficit é identicamente zero recebem 0. Os limites auxiliares entram apenas nos coeficientes Big-M: não são acrescentados como restrições independentes. `realized_bounds` e WBHP não entram no modelo.

Essas relações estabelecem equivalência nas duas direções entre a projeção do MILP em \((q,r)\) e o conjunto viável público. O solver HiGHS, acessado por `scipy.optimize.milp`, resolve a função objetivo linear resultante. `solver_gap` é o gap relativo informado pelo solver. Os valores numéricos respeitam tolerâncias de ponto flutuante.

## Execução

```bash
python3 solve.py --epsilon 2159936.010039 --output resultado.json
```

O JSON produzido contém `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e, quando há solução, `regimes`. Saídas inviáveis ou de erro preservam os campos obrigatórios com valores nulos onde não há solução. `model.json` registra as linhas, variáveis e coeficientes da formulação paramétrica; `evidence.json` registra as execuções dos cinco candidatos e verificações independentes das equações públicas.
