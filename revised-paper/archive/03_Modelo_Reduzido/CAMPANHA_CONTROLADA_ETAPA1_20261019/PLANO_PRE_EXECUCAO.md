# Etapa1 autorizada HC — 13 casos apenas

Autorização: mensagem HC de19/10/2026 aprova alternativa3 e exclusivamente13 casos após apresentação prévia. Matriz apresentada no chat antes de lançar Flow. Quatro fixos INJECT1/2/4/5=79,5; livres q3/6/7/8; T3600; capacidade campo<=636; controle WBHP420bar existente. Os35restantes não estão autorizados nem incluídos no manifesto/supervisor.

`matriz_13_casos.csv` é manifesto imutável de setpoints, hash em `pre_execucao/verificacao_matriz.json`. C001 é centro/controlado70 nos quatro livres. C002–C004 variam sóq3; C005–C007 sóq6; C008–C010 sóq7; C011–C013 sóq8; níveis59,5/79,5/100, demais70. O centro compartilhado permite contrastes individuais sem13baselines duplicados. Caso-base histórico todos79,5 permanece comparação externa exposta; não adicionamos14º caso.

Verificação anterior ao launch:13vetores únicos; livres59,5..100 dentro limites marginais observados; total587,5..628<=636; desenho linear posto5/5, quadrático aditivo9/9, hinge provisório79,5 posto9/9. OFAT não testa interações; totais abaixo de636 são nova amostragem controlada explicitamente aprovada, não extrapolação preditiva histórica apresentada como fato.

Inputs novos em `casos/C001..C013`: whitelist DATA/ACTIVE/mDARCY e SCHEDULE com apenas taxas novas. Todos os demais controles, realização, produtores e horizonte preservados. Recibos SHA256 por caso; nenhum resultado histórico copiado. FontecasoUbuntu documentada nos recibos.

Supervisor host com lock/pgrep,sequencial,CPU0,2OMP2nice10,RAM>=1,5GiB,swapgrowth<=64MiB/5s; monitorRAM/swap/load/PSI; flaginstabilidade ou jittermonitor>15s e pressãomoderada reduzem próximos paraCPU2OMP1nice15; grave pausa somentepróprioFlow, nãoalheios. Não mede latênciaSSH diretamente. QuatroFlowobsoletos foram identificados porPID/start/cwd, ausênciaCPU e >10h, e encerrados comSIGTERM antes; evidência em `pre_execucao/limpeza_processos_obsoletos.json`.

Métricas físicas: sériesWWIR/WBHP e cumulativosFOPT/FWIT/FWPT nativos. Tempo/fração>=419,9e>=420 são aproximações de degrau endpoint direito entre reports; máximoWBHP é amostrado. Déficit integradoWWIR também aproximado; não substituiWWITnativo indisponível. Não criar limiar físico arbitrário de aprovação.

Após13: parar, extrair, analisar com Gauss/Fisher/Bernoulli/Popper, reportar ajustes exploratórios sem substituir referência e propor revisão dos35. Manuscrito intocado; Obsidian/checklist/Drive somente ao final.
