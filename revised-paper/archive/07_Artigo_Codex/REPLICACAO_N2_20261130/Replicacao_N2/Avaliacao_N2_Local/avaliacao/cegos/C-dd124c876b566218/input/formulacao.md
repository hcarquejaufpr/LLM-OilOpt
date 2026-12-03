# Formulação MILP exata do problema público P2 v3

Fonte única de parâmetros: `shared/problema_p2_public.json`. O horizonte informado é 3600 dias; o modelo usa diretamente os coeficientes públicos. A extensão experimental de regimes está presente no arquivo e, portanto, integra esta instância.

## Variáveis e equações

Para cada poço $i$, $q_i$ é a vazão solicitada, $d_i$ o déficit do modelo de primeira camada, $c_i=\operatorname{clip}(d_i,0,q_i)$, e $r_i=q_i-c_i$. Impõem-se apenas $q_1=79{,}5$, os domínios públicos de $q_2,\ldots,q_8$, $\sum_i q_i\le636$, e as equações abaixo. $Q=(\sum_i q_i-600)/20$, $R=\sum_i r_i$, $Z=(R-600)/20$, $\mathrm{own}_i=(q_i-80)/20$, $\mathrm{real}_i=(r_i-80)/20$.

Os déficits $d_i$ seguem literalmente os coeficientes de `layer1_deficit_models`: termos `Q` e `own` são lineares; `own2` de INJECT3 e `Q2` são os valores interpolados das respectivas tabelas públicas. Modelos vazios dão déficit zero. As funções da segunda camada são

\[
\mathrm{FOPT}=501555{,}5938340376+\sum_{i=1}^8\beta_i\mathrm{real}_i-167{,}73716538798362\,\operatorname{PWL}_{Z2}(Z),
\]

com os oito $\beta_i$ de `layer2.FOPT.coefficients`, e

\[
\mathrm{FWIT}=2159936{,}0100392425+71980{,}73309472566 Z\le\epsilon_{\mathrm{FWIT}}.
\]

Maximiza-se FOPT. O objetivo implementado é dividido por 100000, escala positiva que preserva o conjunto de ótimos.

## Grafos PWL

Para cada tabela $T$ com nós $x_0<\cdots<x_n$, valores $v_j$, pesos $\lambda_j\ge0$ e seletores binários $s_k$, $k=0,\ldots,n-1$:

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
x=\sum_j x_j\lambda_j,\quad T(x)=\sum_j v_j\lambda_j,
\quad \lambda_j\le s_{j-1}+s_j,
\]

omitindo-se seletores fora do intervalo. Assim, somente os dois nós de um segmento podem ter peso positivo. Isto representa exatamente a interpolação linear consecutiva e impede extrapolação. Os extremos das tabelas cobrem os valores alcançáveis das variáveis argumento; sua imposição decorre da definição pública da função, não de uma nova restrição substantiva.

## Clipping exato

Em cada poço, o limite superior público válido para $d_i$ é menor que o limite inferior de $q_i$. Logo $d_i<q_i$ em todo o domínio e a função pública inteira satisfaz $\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)$. Para déficits não identicamente nulos, com limites válidos $L_i\le d_i\le U_i$ e binária $b_i$, a implementação usa

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le\max(0,U_i)b_i,\quad
c_i\le d_i-L_i(1-b_i).
\]

Se $b_i=0$, então $c_i=0,d_i\le0$; se $b_i=1$, então $c_i=d_i\ge0$. Na igualdade zero ambos são válidos. Para déficits identicamente zero, $c_i=0$. `deficit_bounds` servem apenas à prova e aos Big-M; `realized_bounds` não entram no modelo. Nenhum deles é aplicado como restrição de viabilidade sobre $d_i$ ou $r_i$.

## Restrições experimentais públicas

Para $i\in\{\mathrm{INJECT6},\mathrm{INJECT7},\mathrm{INJECT8}\}$, $y_i\in\{0,1\}$, limite inferior $l_i$, superior $u_i$, e limiar $t=90$:

\[
q_i\le t+(u_i-t)y_i,\qquad
q_i\ge l_i+(t-l_i)y_i,\qquad
\sum_i y_i\le2,\qquad\sum_i q_i\le300.
\]

Em $q_i=90$, os dois valores de $y_i$ são admissíveis. Os domínios originais continuam ativos. WBHP=420 bar é somente validação física externa, sem restrição MILP. Gap zero certifica o ótimo do MILP formulado, não ótimo físico global.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` usa SciPy/HiGHS local. O JSON de saída contém estado, vazões solicitadas e realizadas, soma realizada, FOPT, FWIT, gap relativo do solver e o mapa `regimes` da extensão. Em inviabilidade ou erro, o arquivo registra o resultado e o processo retorna código 1.
