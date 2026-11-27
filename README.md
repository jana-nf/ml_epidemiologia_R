# Aprendizado de Máquina na Epidemiologia: Previsão de Atividade do Vírus do Nilo Ocidental

Estudo de caso aplicado em **R** sobre vigilância epidemiológica preditiva: a partir de notificações recentes e sazonalidade, é possível estimar se um estado notificará atividade do vírus do Nilo Ocidental nas próximas quatro semanas?

## Visão Geral e Problema

Em vigilância epidemiológica, eventos positivos costumam ser raros. No painel analisado (`wnv_state_week.csv`, 10.239 observações estado-semana entre 2022 e 2025), apenas **6,5%** das observações em 2025 (e **11,5%** no recorte sazonal das semanas 18 a 44) apresentaram atividade nas quatro semanas seguintes.

Com o limiar padrão de classificação (`0,50`), modelos aparentemente precisos podem exibir **alta acurácia** (90,7%) acompanhada de **baixa sensibilidade** (39,0%), deixando escapar a maior parte das janelas de atividade viral.

## Solução Implementada

1. **Pipeline reprodutível e defensivo em R:**
   - Criação automática de diretórios de saída (`figuras/` e `resultados/`).
   - Verificação de dependências (`rpart`, `rpart.plot`, `ranger`) e padronização de níveis categóricos entre treino e teste.
   - Proteção contra divisão por zero no cálculo de métricas em matrizes de confusão `2x2`.
2. **Validação temporal sem vazamento de dados:**
   - Treinamento com dados históricos (`2022–2024`) e avaliação cega em dados futuros (`2025`).
3. **Análise de limiares e comparação de modelos:**
   - Varredura de limiares (`0,10` a `0,90`) com visualização do *trade-off* entre **sensibilidade** e **especificidade**.
   - Comparação entre **Árvore de Decisão** (`rpart`), **Regressão Logística** (`glm`) e **Random Forest** (`ranger`), avaliando AUC, Valor Preditivo Positivo (PPV) e impacto de falsos alarmes.

## Principais Resultados (Teste 2025)

| Modelo | Recorte / Configuração | AUC | Sensibilidade | Especificidade | Observação |
| :--- | :--- | :---: | :---: | :---: | :--- |
| Árvore de Decisão (`rpart`) | Semanas 18–44 (limiar `0,50`) | — | 39,0% | 97,5% | Acurácia de 90,7%, mas baixa detecção |
| Regressão Logística (`glm`) | Painel completo (limiar `0,09` / val.) | 0,914 | 81,8% | 86,9% | PPV de 30,3% |
| Random Forest (`ranger`) | Painel completo (limiar `0,08` / val.) | 0,893 | 70,5% | 92,5% | PPV de 39,5% |

## Salvaguardas de Interpretação Epidemiológica

- **Associação não é causalidade:** a importância de variáveis como casos recentes (`cases_last4`, `cases_last8`) ou sazonalidade (`week_sin`, `week_cos`) indica poder preditivo, não efeito causal.
- **Viés de vigilância:** contagens notificadas refletem também práticas locais de testagem e reporte.
- **Limitações de escopo:** o modelo não incorpora dados climáticos, vetoriais, populacionais ou de intervenções, constituindo uma demonstração analítica e didática — não um sistema operacional de alerta precoce.

## Estrutura do Projeto

```text
├── data/processed/wnv_state_week.csv   # Base semanal por estado (2022–2025)
├── scripts/                            # Scripts em R (árvore, limiares e comparação de modelos)
├── figuras/                            # Gráficos de distribuição, árvore e curvas de limiar
└── resultados/                         # Previsões, matrizes de confusão e métricas exportadas
