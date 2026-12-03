# Formulação MILP exata do problema público P2

Fonte única: `shared/problema_p2_public.json`. O arquivo `model.json` contém as 205 variáveis e 105 linhas lineares efetivamente construídas pelo programa, com o limite de FWIT indicado como expressão do parâmetro `epsilon_FWIT`.

## Variáveis e função objetivo

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i=\operatorname{clip}(d_i,0,q_i)) e (r_i=q_i-c_i). As vazões solicitadas respeitam exatamente os domínios públicos, inclusive (q_1=79{,}5), e (\sum_i q_i\le636). Definimos

\[
Q=(\sum_i q_i-600)/20,\quad \operatorname{own}_i=(q_i-80)/20,\quad
Z=(\sum_i r_i-600)/20,\quad \operatorname{real}_i=(r_i-80)/20.
\]

Os déficits usam literalmente os coeficientes de `layer1_deficit_models`. Para `INJECT3`, `own2_INJECT3` e `Q2` são valores interpolados pelas respectivas tabelas públicas. Nos demais poços, somente os termos presentes no JSON entram na equação. Definimos

\[
\mathrm{FOPT}=501555.5938340376+\sum_{i=1}^8\beta_i\operatorname{real}_i
-167.73716538798362\,\mathrm{PWL}_{Z2}(Z),
\]

com os oito (\beta_i) dados em `layer2.FOPT.coefficients`. Maximizamos FOPT. A restrição parametrizada é

\[
\mathrm{FWIT}=2159936.0100392425+71980.73309472566 Z\le\epsilon_{FWIT}.
\]

O programa divide esta última desigualdade pelo coeficiente positivo de (Z) para melhorar a escala numérica, mantendo a mesma região viável.

## Interpolação linear exata

Para cada tabela PWL com nós ((x_k,v_k)), cada segmento (k) tem uma binária (s_k) e dois pesos não negativos (a_k,b_k). Impomos

\[
\sum_k s_k=1,\quad a_k+b_k=s_k,\quad
x=\sum_k(x_k a_k+x_{k+1}b_k),\quad
v=\sum_k(v_k a_k+v_{k+1}b_k).
\]

Esta é exatamente a união dos segmentos lineares fechados da tabela. Os extremos compartilhados admitem qualquer segmento adjacente. A construção é aplicada a `own2_INJECT3`, `Q2` e `Z2`. Não há extrapolação nem substituição por funções quadráticas.

## Clipping exato

Os limites públicos dos déficits provam que, para cada poço com déficit não nulo, (d_i<q_i) em todo o domínio: o maior limite superior publicado é menor que o respectivo menor (q_i). Assim, (c_i=\max(d_i,0)). Para cada um desses poços, com limites válidos (L_i<0<U_i) e binária (h_i), impomos

\[
c_i\ge0,\quad c_i\ge d_i,\quad c_i\le U_i h_i,\quad
c_i\le d_i-L_i(1-h_i),\quad r_i=q_i-c_i.
\]

Os valores Big-M usam os limites auxiliares públicos, ampliados em (10^{-7}) para acomodar o arredondamento decimal. Esses limites não são impostos como restrições adicionais independentes. Nos poços com modelo de déficit vazio, (d_i=0), portanto (r_i=q_i).

## Extensão experimental

Para `INJECT6`, `INJECT7` e `INJECT8`, (y_i\in\{0,1\}). Com domínio original ([\ell_i,u_i]), as linhas

\[
q_i\le90+(u_i-90)y_i,\qquad q_i\ge\ell_i+(90-\ell_i)y_i
\]

representam (y_i=0\Rightarrow q_i\le90) e (y_i=1\Rightarrow q_i\ge90). Ambas as atribuições são possíveis em (q_i=90). Também impomos (\sum y_i\le2) e (q_6+q_7+q_8\le300). Essas restrições são parte da extensão matemática pública. WBHP é somente validação física externa e não aparece no MILP.

## Execução e evidência

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes` quando existe solução. O programa usa SciPy/HiGHS e solicita gap relativo de (10^{-9}). `evidence.json` registra as cinco candidatas públicas, seus resultados do solver e uma recomputação independente de déficits, interpolação, FOPT, FWIT e restrições. Se o solver declarar inviabilidade ou ocorrer erro, os campos de solução ficam nulos e o estado é registrado; erros são resultados experimentais.
