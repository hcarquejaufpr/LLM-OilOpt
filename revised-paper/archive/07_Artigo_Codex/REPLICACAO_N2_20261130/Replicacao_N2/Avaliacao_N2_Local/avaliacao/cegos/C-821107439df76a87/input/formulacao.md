# Formulação MILP pública P2 v3

Fonte exclusiva: `shared/problema_p2_public.json`. O parâmetro de execução é
`epsilon_FWIT`. A função objetivo maximiza FOPT; o solver HiGHS é chamado por
`scipy.optimize.milp`.

## Variáveis e domínio

Para cada poço (i), (q_i) é a vazão solicitada, (d_i) o déficit, (c_i) o
déficit limitado e (r_i) a vazão realizada. (q_1=79,5); os domínios dos demais
poços são exatamente os intervalos publicados. Impõe-se

\[
\sum_i q_i\le636,\qquad Q=(\sum_iq_i-600)/20.
\]

Para cada função PWL pública com nós ((x_j,v_j)), a representação usa uma
binária (s_j) e uma fração contínua (t_j) por segmento consecutivo:

\[
\sum_j s_j=1,\quad 0\le t_j\le s_j,\quad
x=\sum_j[x_js_j+(x_{j+1}-x_j)t_j],\quad
v=\sum_j[v_js_j+(v_{j+1}-v_j)t_j].
\]

Logo somente um segmento fica ativo, inclusive em seus extremos. Esta é a
interpolação linear exata dos valores decimais publicados, sem extrapolação ou
substituição por quadráticas. É aplicada a `own2_INJECT3`, `Q2` e `Z2`.

## Déficits e clipping

Escreva (o_i=(q_i-80)/20). Cada (d_i) segue os coeficientes publicados:

\[
d_i=a_i+b_i o_i+g_iQ
 +\mathbf1_{i=3}\{h_3\operatorname{PWL}_{own2}(o_3)
                         +k_3\operatorname{PWL}_{Q2}(Q)\}.
\]

Coeficientes ausentes valem zero. A função publicada é
(r_i=q_i-\operatorname{clip}(d_i,0,q_i)). Os limites auxiliares públicos
garantem (d_i\le U_i<\min q_i) para todos os poços. Assim, em **todo** o
domínio público, inclusive no domínio experimental, o ramo superior do clipping
é inalcançável e a mesma função é (r_i=q_i-\max(0,d_i)). Não se impõe
`deficit_bounds` nem `realized_bounds` como restrições sobre (d_i) ou (r_i).

Para codificar o máximo, defina (b_i\in\{0,1\}),
(L_i=\min(0,\underline d_i)-10^{-6}) e
(U_i=\max(0,\overline d_i)+10^{-6}), usando apenas os limites auxiliares
publicados para constantes Big-M válidas:

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le d_i-L_i(1-b_i),\quad c_i\le U_i b_i,\quad
r_i=q_i-c_i.
\]

Se (b_i=0), resulta (c_i=0\); se (b_i=1), resulta (c_i=d_i\). A variável
auxiliar (c_i) recebe seu limite derivado (0\le c_i\le U_i); isso não
restringe a função publicada. A pequena margem numérica é externa ao domínio
viável e não altera a função.

## Camada de produção e objetivo

\[
R=\sum_i r_i,\quad Z=(R-600)/20,\quad
FOPT=\alpha+\sum_{i=1}^8\beta_i(r_i-80)/20
             +\beta_{Z2}\operatorname{PWL}_{Z2}(Z),
\]
\[
FWIT=\gamma+\delta Z\le\epsilon_{FWIT},\qquad \max FOPT.
\]

Todos os coeficientes e nós são lidos do JSON público. `horizon_days` descreve
o horizonte dos modelos fornecidos; nenhum fator adicional de 3600 é aplicado
às saídas já definidas pelas equações públicas.

## Extensão experimental

Como `experimental_extension` está presente, para (i\in\{6,7,8\}) adiciona-se
(y_i\in\{0,1\}), (T=90), (l_i=\min q_i) e (u_i=\max q_i):

\[
q_i\le T+(u_i-T)y_i,\qquad
q_i\ge l_i+(T-l_i)y_i,\qquad
\sum_{i=6}^8y_i\le2,\qquad
\sum_{i=6}^8q_i\le300.
\]

Quando (y_i=0), (q_i\le90); quando (y_i=1), (q_i\ge90). Ambos são
admissíveis na igualdade. A extensão é uma restrição matemática experimental.
WBHP=420 bar é apenas validação física externa e não integra o MILP.

## Interface e certificado computacional

`python3 solve.py --epsilon VALUE --output FILE` escreve `status`,
`epsilon_FWIT`, `requested`, `realized`, `R`, `FOPT`, `FWIT`, `solver_gap` e,
quando aplicável, `regimes`. O código só publica uma solução quando HiGHS
retorna status ótimo. Recalcula (r_i), FOPT e FWIT diretamente das funções
públicas na solução (q), conferindo-os com a solução MILP. `solver_gap` é o
gap relativo informado por HiGHS para o MILP formulado; não certifica ótimo
físico do reservatório.
