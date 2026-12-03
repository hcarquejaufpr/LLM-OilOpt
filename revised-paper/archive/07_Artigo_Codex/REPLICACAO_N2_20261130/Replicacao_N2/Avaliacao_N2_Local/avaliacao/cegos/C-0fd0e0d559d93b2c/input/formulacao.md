# Formulação MILP pública P2

## Variáveis e domínio

Seja \(I=\{1,\ldots,8\}\), com os nomes e coeficientes lidos de `shared/problema_p2_public.json`. \(q_1=79{,}5\); para \(i=2,\ldots,8\), \(q_i\) permanece no intervalo público correspondente. A única restrição de capacidade original é \(\sum_i q_i\le636\). Defino \(Q=(\sum_iq_i-600)/20\), \(o_3=(q_3-80)/20\), \(R=\sum_i r_i\) e \(Z=(R-600)/20\).

Para cada função PWL pública, com nós \((x_j,v_j)\), a formulação usa \(\lambda_j\ge0\) e binárias de segmento \(s_k\):

\[
\sum_j\lambda_j=1,\quad \sum_k s_k=1,\quad
\lambda_j\le s_{j-1}+s_j,\quad
x=\sum_jx_j\lambda_j,\quad v=\sum_jv_j\lambda_j.
\]

Nos extremos, o segmento inexistente vale zero. Isso força dois pesos adjacentes no máximo e representa exatamente o gráfico interpolado entre nós, inclusive os extremos. São três gráficos: `own2_INJECT3` em \(o_3\), `Q2` em \(Q\) e `Z2` em \(Z\). Os valores fornecidos são usados diretamente; nenhum termo é substituído por função quadrática ou extrapolado.

## Déficit e realização

Os déficits seguem literalmente os coeficientes públicos: \(d_i=a_i+b_i(q_i-80)/20+c_iQ\), acrescidos de \(e_3\operatorname{PWL}_{own2}(o_3)+f_3\operatorname{PWL}_{Q2}(Q)\) para INJECT3. Coeficientes ausentes valem zero.

Para \(c_i=\max(d_i,0)\), uso a binária \(b_i\) e os limites auxiliares públicos \(L_i\le d_i\le U_i\) somente para escolher constantes válidas:

\[
c_i\ge0,\quad c_i\ge d_i,\quad
c_i\le\max(U_i,0)b_i,\quad
c_i\le d_i-L_i(1-b_i).
\]

Em todos os poços, \(U_i<\min q_i\) no domínio público. Portanto \(\operatorname{clip}(d_i,0,q_i)=\max(d_i,0)\) em cada ponto factível, e \(r_i=q_i-c_i\) preserva exatamente a função exigida. `deficit_bounds` e `realized_bounds` não são impostos como restrições; o primeiro fornece apenas os coeficientes Big-M e a prova da redução. Não se adiciona restrição para WBHP.

## Camada 2 e otimização

Com \(\rho_i=(r_i-80)/20\), as equações são

\[
FOPT=\alpha+\sum_i\beta_i\rho_i+\beta_{Z2}\operatorname{PWL}_{Z2}(Z),\qquad
FWIT=\gamma+\delta Z.
\]

Maximizo \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\). Os coeficientes são lidos do JSON público. O parâmetro é recebido por `--epsilon`; `--output` recebe um JSON com solução, gap relativo do solver e status.

## Extensão experimental pública

Para cada \(i\in\{6,7,8\}\), uma binária \(y_i\) implementa os regimes na igualdade sem excluir qualquer lado: com domínio \([l_i,u_i]\) e limiar \(t=90\), \(q_i\le t+(u_i-t)y_i\) e \(q_i\ge l_i+(t-l_i)y_i\). Também imponho \(\sum y_i\le2\) e \(q_6+q_7+q_8\le300\). Esses termos constam da extensão experimental pública e os valores de \(y_i\) aparecem em `regimes`.

## Escopo do resultado

O gap informado certifica o MILP formulado com as funções PWL públicas e tolerâncias numéricas do solver. Não representa ótimo físico global do reservatório nem validação OPM.
