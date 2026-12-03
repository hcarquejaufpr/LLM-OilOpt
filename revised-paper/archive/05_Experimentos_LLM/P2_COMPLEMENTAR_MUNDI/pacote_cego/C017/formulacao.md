# Formulação MILP exata — P2 público v3

Fonte única dos dados: `shared/problema_p2_public.json`. O programa `solve.py` maximiza FOPT para o valor fornecido de `epsilon_FWIT` e inclui a extensão experimental de regimes.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada: (q_1=79.5) e os outros intervalos são os domínios públicos. Impõe-se (sum_i q_i\le636). Definem-se (Q=(sum_iq_i-600)/20), (r_i) conforme abaixo, (R=sum_i r_i) e (Z=(R-600)/20). Nenhum limite de `deficit_bounds` ou `realized_bounds` é acrescentado ao conjunto viável.

## Interpolação linear exata

Cada uma das três funções públicas (`own2_INJECT3`, `Q2` e `Z2`) usa seus próprios pares de nós ((x_j,v_j)). Para argumento (x) e valor (p), introduzem-se (lambda_j\ge0) e binárias (s_k), uma por intervalo adjacente:

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
x=\sum_jx_j\lambda_j,\quad p=\sum_jv_j\lambda_j,\quad
\lambda_j\le s_{j-1}+s_j.
\]

Índices de (s) inexistentes valem zero. Assim, somente os dois nós de um segmento escolhido podem receber peso. Nas extremidades compartilhadas, qualquer segmento vizinho produz o mesmo valor. Isto reproduz exatamente a interpolação afim entre nós, inclusive seus valores decimais publicados. Não se avalia um quadrado analítico nem se extrapola. Os domínios originais dão (Q\in[-8.95,1.8]). Os limites auxiliares de (r_i) dão (Z\ge-10.0850890062015), com a diferença de (5\times10^{-13}) para o primeiro nó causada pelo arredondamento decimal; as soluções viáveis efetivas ficam dentro dos nós publicados.

## Déficit e recorte

Os déficits (d_i) são exatamente as expressões de `layer1_deficit_models`, com `own` igual a ((q_i-80)/20), `Q` definido acima, `own2` e `Q2` iguais às interpolações especificadas. Coeficientes ausentes são zero. Para os poços sem modelo de déficit, (d_i=0) e (r_i=q_i).

Para cada déficit não nulo, (t_i=\max(d_i,0)) é representado com uma binária (b_i):

\[
t_i\ge0,\quad t_i\ge d_i,\quad
t_i\le d_i+M_i^-(1-b_i),\quad t_i\le M_i^+b_i,
\qquad r_i=q_i-t_i.
\]

Os (M_i^-=\max(0,-\lfloor L_i-1\rfloor)) e (M_i^+=\max(0,\lceil U_i+1\rceil)) usam exclusivamente os limites auxiliares públicos ([L_i,U_i]), com folga de arredondamento. Não se impõem (L_i\le d_i\le U_i). Em todos os poços, (U_i<\min q_i). Portanto (\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)) em todo o domínio original, e (r_i=q_i-\operatorname{clip}(d_i,0,q_i)) exatamente.

## Funções finais e objetivo

As igualdades de `layer2` são impostas com os coeficientes públicos:

\[
\mathrm{FOPT}=a_0+\sum_{i=1}^8a_i(r_i-80)/20+a_{Z2}\operatorname{PWL}_{Z2}(Z),
\quad \mathrm{FWIT}=c_0+c_ZZ.
\]

Impõe-se (\mathrm{FWIT}\le\epsilon_{\mathrm{FWIT}}) e maximiza-se FOPT. O coeficiente objetivo é escalado por (1/1000), sem alterar os ótimos. WBHP é apenas validação física externa e não integra o MILP.

## Extensão experimental

Para (i\in\{6,7,8\}), a binária (y_i) satisfaz (q_i\le90+(u_i-90)y_i) e (q_i\ge l_i+(90-l_i)y_i), com (l_i,u_i) iguais aos domínios originais. Logo (y_i=0\Rightarrow q_i\le90), (y_i=1\Rightarrow q_i\ge90), e ambos são possíveis em (q_i=90). Também se impõem (q_6+q_7+q_8\le300) e (y_6+y_7+y_8\le2). Essas restrições são as da extensão pública; não recebem interpretação de validação física.

## Execução

`python3 solve.py --epsilon VALUE --output FILE` grava JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. O resultado ótimo é recalculado independentemente a partir das funções públicas antes da gravação. Estados inviável, limite e erro são resultados explícitos, sem valores de solução inventados. O resolvedor é HiGHS através de `scipy.optimize.milp`.
