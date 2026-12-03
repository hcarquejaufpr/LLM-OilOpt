# Formulação MILP do problema público P2 v3

Fonte exclusiva: `shared/problema_p2_public.json`. Os números decimais dos nós e coeficientes são usados como publicados. O modelo maximiza FOPT para o parâmetro `epsilon_FWIT`, incluindo a extensão experimental de regimes.

## Variáveis e funções

Para os oito poços, `q_i` é a vazão pedida e `r_i` a realizada. `q_1=79.5`; os demais `q_i` têm exatamente os intervalos publicados. Impõe-se `Σq_i ≤ 636`. Definem-se `Q=(Σq_i−600)/20`, `own_i=(q_i−80)/20`, `Z=(Σr_i−600)/20` e `real_i=(r_i−80)/20`.

Cada função PWL publicada é interpolação linear **entre seus nós consecutivos**, sem extrapolação. Para uma função com nós `(x_j,v_j)`, cada segmento `j` tem binária `b_j` e fração contínua `t_j`:

```text
Σ_j b_j = 1,       0 ≤ t_j ≤ b_j
x = Σ_j [x_j b_j + (x_{j+1}−x_j)t_j]
y = Σ_j [v_j b_j + (v_{j+1}−v_j)t_j]
```

As três instâncias são `own2_INJECT3(own_3)`, `Q2(Q)` e `Z2(Z)`. A escolha de um segmento limita o argumento ao intervalo desse segmento e representa exatamente a poligonal publicada. Os nomes `own2`, `Q2` e `Z2` identificam tabelas PWL; seus valores **não são substituídos** por quadrados analíticos.

O déficit `d_i` é a expressão linear de `layer1_deficit_models`, usando as saídas PWL para os termos `own2` e `Q2`. Modela-se `s_i=max(d_i,0)` e `r_i=q_i−s_i`. Para cada poço com déficit não identicamente nulo, seja `L_i ≤ d_i ≤ U_i` o intervalo auxiliar público (com expansão numérica externa de `10⁻⁷`) e `c_i` uma binária:

```text
s_i ≥ 0,          s_i ≥ d_i
s_i ≤ d_i − L_i(1−c_i)
s_i ≤ U_i c_i
```

Para os poços 2, 4 e 5, `d_i=0` e `r_i=q_i`. Em todos os poços com déficit variável, `U_i+10⁻⁷` é menor que o mínimo público de `q_i`. Portanto, em todo o domínio permitido, `clip(d_i,0,q_i)=max(d_i,0)`; a simplificação preserva exatamente `r_i=q_i−clip(d_i,0,q_i)`. Os intervalos auxiliares de déficit são usados somente nos Big-M. `deficit_bounds` e `realized_bounds` **não entram como restrições independentes**.

FOPT é `β₀+Σ_i β_i real_i+β_Z2 Z2(Z)`. FWIT é `γ₀+γ_Z Z`. Maximiza-se FOPT sujeito a `FWIT≤epsilon_FWIT`. A implementação minimiza a parte variável de `−FOPT/1000`, transformação que preserva o argmax.

## Extensão experimental

Para `i∈{6,7,8}`, a binária `y_i` indica regime alto. Com `a_i` e `b_i` como limites originais de `q_i`, e limiar `T=90`:

```text
q_i ≤ T+(b_i−T)y_i
q_i ≥ a_i+(T−a_i)y_i
Σ_{i=6}^8 q_i ≤ 300
Σ_{i=6}^8 y_i ≤ 2
```

Em `q_i=90`, ambos os valores de `y_i` são possíveis. Os domínios originais continuam valendo. A extensão é uma restrição matemática experimental, sem interpretação de validação física.

## Interface e limites

`python3 solve.py --epsilon VALUE --output FILE` escreve JSON com `status`, `epsilon_FWIT`, `requested`, `realized`, `R=Σr_i`, `FOPT`, `FWIT`, `solver_gap` e `regimes`. Um caso inviável conserva os campos quantitativos como `null`. O HiGHS via `scipy.optimize.milp` resolve o MILP; `solver_gap` é o gap relativo informado pelo solver. A checagem posterior recalcula déficit, clipping, PWL, FOPT, FWIT e restrições diretamente a partir do JSON público. A formulação é exata como MILP para as funções publicadas; valores computados estão sujeitos às tolerâncias numéricas do solver.

WBHP=420 bar é validação física externa e não integra o MILP. Um gap zero certifica o modelo matemático formulado nas tolerâncias do solver, sem afirmar ótimo físico global.
