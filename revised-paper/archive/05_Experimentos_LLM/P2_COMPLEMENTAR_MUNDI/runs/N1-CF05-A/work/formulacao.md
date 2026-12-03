# Formulação MILP exata para P2 público v3

Fonte única: `shared/problema_p2_public.json`. O parâmetro é \(\epsilon_{FWIT}\). Todos os números (coeficientes, nós e valores de interpolação) são lidos literalmente do JSON público.

## Variáveis e conjunto viável

Para os oito poços, \(q_1=79.5\), \(q_i\) pertence ao respectivo intervalo público para \(i=2,\ldots,8\), e \(\sum_i q_i\le636\). Defina
\[
Q=(\sum_iq_i-600)/20,\quad o_3=(q_3-80)/20.
\]
Cada déficit \(d_i\) é a expressão afim de `layer1_deficit_models`, usando \(P_{own2}(o_3)\) e \(P_{Q2}(Q)\) onde indicado. Modelos vazios dão \(d_i=0\). A realização é exatamente
\[
r_i=q_i-\min\{\max\{d_i,0\},q_i\}.
\]
Sejam \(R=\sum_i r_i\), \(Z=(R-600)/20\), \(P_{Z2}(Z)\) a terceira interpolação pública,
\[
FOPT=501555.5938340376+\sum_{i=1}^8\beta_i(r_i-80)/20-167.73716538798362P_{Z2}(Z),
\]
com os \(\beta_i\) de `layer2.FOPT.coefficients`, e
\[
FWIT=2159936.0100392425+71980.73309472566Z.
\]
O problema maximiza \(FOPT\) sujeito a \(FWIT\le\epsilon_{FWIT}\). Não há restrição de WBHP, déficit ou realização além das identidades acima.

## Grafos lineares por partes

Para cada função pública \(P\) com nós \((x_k,y_k)\), introduza \(\lambda_k\ge0\) e binárias \(s_j\) para os segmentos consecutivos. Imponha
\[
\sum_k\lambda_k=1,\quad \sum_js_j=1,\quad
\lambda_0\le s_0,\quad\lambda_n\le s_{n-1},\quad
\lambda_k\le s_{k-1}+s_k\ (0<k<n),
\]
\[
x=\sum_kx_k\lambda_k,\qquad P(x)=\sum_ky_k\lambda_k.
\]
Assim, apenas os dois extremos de um mesmo segmento podem ter peso positivo. Isso representa a interpolação linear exata entre valores públicos, inclusive nos nós, sem extrapolação. Aplica-se separadamente a `own2_INJECT3`, `Q2` e `Z2`; nenhum quadrático substitui esses grafos.

## Recorte do déficit

Os limites auxiliares públicos garantem \(L_i\le d_i\le U_i\) e \(U_i<\min q_i\) para os cinco déficits não nulos. Portanto, em todo ponto viável, \(\min\{\max\{d_i,0\},q_i\}=\max\{d_i,0\}\). Para cada um desses poços, introduza \(t_i\ge0\) e binária \(b_i\), com
\[
t_i\ge d_i,\quad t_i\le U_i b_i,\quad
 t_i\le d_i-L_i(1-b_i),\quad r_i=q_i-t_i.
\]
Essas desigualdades forçam \(t_i=\max(d_i,0)\): \(b_i=0\) escolhe déficit não positivo, e \(b_i=1\) escolhe déficit não negativo. Para os outros três poços, \(r_i=q_i\). \(L_i,U_i\) servem somente como constantes Big-M; não são limites impostos diretamente a \(d_i\). Os limites auxiliares de \(r_i\) também não são restrições.

## Implementação e precisão

`solve.py` monta a matriz MILP e usa SciPy/HiGHS. `model.json` exporta a matriz instanciada para \(\epsilon_{FWIT}=2159936.010039\); a interface reconstrói a linha de FWIT para qualquer epsilon recebido. `solver_gap` é o hiato relativo informado pelo solver. Os valores publicados são reavaliados com as equações e interpolações originais a partir de `requested`. Resíduos numéricos de ponto flutuante e tolerâncias do MILP aparecem em `validation` e `evidence.json`.

Execução: `python3 solve.py --epsilon VALUE --output FILE`.
