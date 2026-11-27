# ==============================================================================
# Introdução ao Aprendizado de Máquina na Epidemiologia
#
# Pergunta de pesquisa:
# Dados recentes de vigilância ajudam a prever se um estado notificará
# atividade do vírus do Nilo Ocidental nas próximas quatro semanas?
# ==============================================================================

# Preparar diretórios e verificar pacotes necessários
dir.create("figuras", showWarnings = FALSE, recursive = TRUE)
dir.create("resultados", showWarnings = FALSE, recursive = TRUE)

pacotes_necessarios <- c("rpart", "rpart.plot")
pacotes_faltantes <- pacotes_necessarios[
  !vapply(pacotes_necessarios, requireNamespace, logical(1), quietly = TRUE)
]

if (length(pacotes_faltantes) > 0) {
  stop(
    "Pacotes ausentes: ", paste(pacotes_faltantes, collapse = ", "),
    "\nInstale antes de executar com: install.packages(c(",
    paste(sprintf('"%s"', pacotes_faltantes), collapse = ", "), "))"
  )
}

library(rpart)
library(rpart.plot)

# Carregar e preparar a base de dados
caminho_dados <- if (file.exists("C:/Users/Cliente/Downloads/wnv_state_week.csv")) {
  "C:/Users/Cliente/Downloads/wnv_state_week.csv"
} else {
  "wnv_state_week.csv"
}

dados_wnv <- read.csv(caminho_dados, stringsAsFactors = FALSE)

# Manter apenas as semanas da temporada de transmissão (semanas 18 a 44)
dados_wnv <- subset(
  dados_wnv,
  week >= 18 & week <= 44,
  select = c(
    state, region, year, week, cases_last4,
    active_weeks_last8, activity_next_4w
  )
)

# Renomear colunas para facilitar a interpretação em português
names(dados_wnv) <- c(
  "estado", "regiao", "ano", "semana", "casos_ultimas_4sem",
  "semanas_ativas_8sem", "desfecho"
)

# Remover linhas com valores ausentes nas variáveis do modelo
variaveis_modelo <- c(
  "regiao", "ano", "semana", "casos_ultimas_4sem",
  "semanas_ativas_8sem", "desfecho"
)
dados_wnv <- dados_wnv[complete.cases(dados_wnv[, variaveis_modelo]), ]

dados_wnv$regiao <- factor(dados_wnv$regiao)
dados_wnv$desfecho <- factor(
  ifelse(dados_wnv$desfecho == "yes", "sim", "nao"),
  levels = c("nao", "sim")
)

# Explorar a distribuição do desfecho (desbalanceamento de classes)
head(dados_wnv)
tabela_desfecho <- table(dados_wnv$desfecho)
print(tabela_desfecho)
print(round(prop.table(tabela_desfecho), 3))

png("figuras/01-distribuicao-desfecho.png", width = 1000, height = 650, res = 150)
barplot(
  prop.table(tabela_desfecho),
  col = c("#D9D9D9", "#6A3D9A"),
  ylim = c(0, 1),
  main = "O estado notificará atividade do vírus nas próximas 4 semanas?",
  ylab = "Proporção de semanas-estado",
  xlab = "Desfecho observado"
)
dev.off()

# Divisão temporal: treino (até 2024) e teste futuro (2025)
treino <- subset(dados_wnv, ano <= 2024)
teste <- subset(dados_wnv, ano == 2025)

if (nrow(treino) == 0 || nrow(teste) == 0) {
  stop("Base de treino (<= 2024) ou de teste (2025) está vazia. Verifique a coluna 'ano'.")
}

# Garantir os mesmos níveis categóricos entre treino e teste
treino$regiao <- factor(treino$regiao, levels = levels(dados_wnv$regiao))
teste$regiao <- factor(teste$regiao, levels = levels(dados_wnv$regiao))
treino$desfecho <- factor(treino$desfecho, levels = c("nao", "sim"))
teste$desfecho <- factor(teste$desfecho, levels = c("nao", "sim"))

cat("Observações de treino (<= 2024):", nrow(treino), "\n")
cat("Observações de teste (2025):", nrow(teste), "\n")

# Treinar uma árvore de decisão interpretável
arvore <- rpart(
  desfecho ~ semana + casos_ultimas_4sem + semanas_ativas_8sem + regiao,
  data = treino,
  method = "class",
  control = rpart.control(maxdepth = 3, minsplit = 30, cp = 0.005)
)

print(arvore)

png("figuras/02-arvore-decisao.png", width = 1500, height = 900, res = 150)
rpart.plot(
  arvore,
  type = 2,
  extra = 104,
  fallen.leaves = TRUE,
  box.palette = "Purples",
  main = "Árvore de Decisão — Previsão de Atividade Viral (4 semanas)"
)
dev.off()

# Gerar probabilidades e previsões no conjunto de teste (2025)
matriz_prob <- predict(arvore, newdata = teste, type = "prob")
teste$probabilidade_sim <- if ("sim" %in% colnames(matriz_prob)) {
  matriz_prob[, "sim"]
} else {
  rep(0, nrow(teste))
}

limiar_padrao <- 0.50
teste$previsto <- factor(
  ifelse(teste$probabilidade_sim >= limiar_padrao, "sim", "nao"),
  levels = c("nao", "sim")
)

# Avaliar desempenho com matriz de confusão protegida
matriz_confusao <- table(
  Observado = factor(teste$desfecho, levels = c("nao", "sim")),
  Previsto = factor(teste$previsto, levels = c("nao", "sim"))
)
print(matriz_confusao)

total_n <- sum(matriz_confusao)
vp <- matriz_confusao["sim", "sim"] # Verdadeiros Positivos
vn <- matriz_confusao["nao", "nao"] # Verdadeiros Negativos
reais_sim <- sum(matriz_confusao["sim", ])
reais_nao <- sum(matriz_confusao["nao", ])

acuracia <- if (total_n > 0) (vp + vn) / total_n else NA_real_
sensibilidade <- if (reais_sim > 0) vp / reais_sim else NA_real_
especificidade <- if (reais_nao > 0) vn / reais_nao else NA_real_

desempenho <- data.frame(
  metrica = c("acuracia", "sensibilidade", "especificidade"),
  valor = c(acuracia, sensibilidade, especificidade),
  stringsAsFactors = FALSE
)
print(desempenho)

# Avaliar diferentes limiares de probabilidade no conjunto de teste (2025)
limiares <- seq(0.10, 0.90, by = 0.10)
observado_fator <- factor(teste$desfecho, levels = c("nao", "sim"))

comparacao_limiares <- do.call(
  rbind,
  lapply(limiares, function(lim) {
    prev_lim <- factor(
      ifelse(teste$probabilidade_sim >= lim, "sim", "nao"),
      levels = c("nao", "sim")
    )
    mc <- table(Observado = observado_fator, Previsto = prev_lim)
    
    vp_l <- mc["sim", "sim"]
    vn_l <- mc["nao", "nao"]
    fp_l <- mc["nao", "sim"]
    fn_l <- mc["sim", "nao"]
    n_l <- sum(mc)
    obs_sim <- vp_l + fn_l
    obs_nao <- vn_l + fp_l
    
    data.frame(
      limiar = lim,
      vp = vp_l,
      fp = fp_l,
      vn = vn_l,
      fn = fn_l,
      acuracia = if (n_l > 0) (vp_l + vn_l) / n_l else NA_real_,
      sensibilidade = if (obs_sim > 0) vp_l / obs_sim else NA_real_,
      especificidade = if (obs_nao > 0) vn_l / obs_nao else NA_real_,
      stringsAsFactors = FALSE
    )
  })
)

print(round(comparacao_limiares, 3))

png("figuras/03-sensibilidade-especificidade-limiares.png", width = 1100, height = 700, res = 150)
plot(
  comparacao_limiares$limiar,
  comparacao_limiares$sensibilidade,
  type = "b",
  pch = 19,
  lty = 1,
  col = "#6A3D9A",
  ylim = c(0, 1),
  main = "Sensibilidade e Especificidade por Limiar de Probabilidade (2025)",
  xlab = "Limiar de probabilidade",
  ylab = "Valor da métrica"
)
lines(
  comparacao_limiares$limiar,
  comparacao_limiares$especificidade,
  type = "b",
  pch = 17,
  lty = 2,
  col = "#4D4D4D"
)
grid(nx = NA, ny = 10, lty = "dotted", col = "#E0E0E0")
legend(
  "bottomleft",
  legend = c("Sensibilidade", "Especificidade"),
  col = c("#6A3D9A", "#4D4D4D"),
  pch = c(19, 17),
  lty = c(1, 2),
  bty = "n"
)
dev.off()

# Exportar tabelas de resultados
write.csv(teste, "C:/Users/Cliente/Downloads/holdout-predictions.csv", row.names = FALSE)
write.csv(as.data.frame(matriz_confusao), "C:/Users/Cliente/Downloads/intro-confusion-matrix.csv", row.names = FALSE)
write.csv(desempenho, "C:/Users/Cliente/Downloads/intro-performance.csv", row.names = FALSE)
write.csv(comparacao_limiares, "C:/Users/Cliente/Downloads/selected-thresholds.csv", row.names = FALSE)

# Salvaguardas de interpretação epidemiológica
cat(
  "\nNOTA METODOLÓGICA:\n",
  "- O modelo aprendeu padrões históricos (2022-2024) e foi testado em 2025.\n",
  "- As previsões refletem associação estatística e práticas de vigilância,\n",
  "  não relações causais nem um sistema operacional de alerta precoce.\n"
)


# ==============================================================================
# Comparação entre Regressão Logística e Random Forest (wnv_state_week.csv)
# Objetivo: treinar em 2022–2024 e verificar o PPV no teste de 2025 ao fixar
# sensibilidade mínima de 80% (sensibilidade >= 0.80)
# ==============================================================================

# Verificar pacote ranger (usado no pipeline principal para Random Forest)
if (!requireNamespace("ranger", quietly = TRUE)) {
  stop("Instale o pacote 'ranger' antes de executar: install.packages('ranger')")
}
library(ranger)

# Ler e preparar a base completa (semanas 1 a 53)
caminho_dados <- if (file.exists("C:/Users/Cliente/Downloads/wnv_state_week.csv")) {
  "C:/Users/Cliente/Downloads/wnv_state_week.csv"
} else {
  "wnv_state_week.csv"
}

wnv <- read.csv(caminho_dados, stringsAsFactors = FALSE)

preditores <- c(
  "active_weeks_last8", "cases_lag1", "cases_lag2", "cases_lag4",
  "cases_last4", "cases_last8", "region", "week_cos", "week_sin"
)

wnv <- wnv[complete.cases(wnv[, c(preditores, "year", "activity_next_4w")]), ]
wnv$region <- factor(wnv$region)
wnv$outcome <- factor(wnv$activity_next_4w, levels = c("no", "yes"))

treino <- subset(wnv, year <= 2024)
teste  <- subset(wnv, year == 2025)

treino$region <- factor(treino$region, levels = levels(wnv$region))
teste$region  <- factor(teste$region, levels = levels(wnv$region))

formula_modelo <- as.formula(
  paste("outcome ~", paste(preditores, collapse = " + "))
)

# Ajustar Regressão Logística (glm binomial)
modelo_log <- glm(
  formula_modelo,
  data = treino,
  family = binomial(link = "logit")
)
prob_log <- predict(modelo_log, newdata = teste, type = "response")

# Ajustar Random Forest probabilístico (ranger)
set.seed(42)
modelo_rf <- ranger(
  formula = formula_modelo,
  data = treino,
  num.trees = 500,
  probability = TRUE
)
prob_rf <- predict(modelo_rf, data = teste)$predictions[, "yes"]

# Função para calcular AUC e encontrar o maior limiar com sensibilidade >= 0.80
avaliar_modelo_80sens <- function(nome_modelo, observado, prob_yes, alvo_sens = 0.80) {
  y_bin <- as.integer(observado == "yes")
  
  # AUC via estatística de Mann-Whitney / Wilcoxon
  n_pos <- sum(y_bin == 1)
  n_neg <- sum(y_bin == 0)
  auc <- if (n_pos > 0 && n_neg > 0) {
    (sum(rank(prob_yes)[y_bin == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  } else {
    NA_real_
  }
  
  grade_limiares <- seq(0.001, 0.999, by = 0.001)
  resultados_grade <- lapply(grade_limiares, function(lim) {
    pred <- ifelse(prob_yes >= lim, "yes", "no")
    vp <- sum(observado == "yes" & pred == "yes")
    fn <- sum(observado == "yes" & pred == "no")
    fp <- sum(observado == "no"  & pred == "yes")
    vn <- sum(observado == "no"  & pred == "no")
    
    sens <- if ((vp + fn) > 0) vp / (vp + fn) else NA_real_
    spec <- if ((vn + fp) > 0) vn / (vn + fp) else NA_real_
    ppv  <- if ((vp + fp) > 0) vp / (vp + fp) else NA_real_
    
    data.frame(
      limiar = lim, vp = vp, fp = fp, vn = vn, fn = fn,
      sensibilidade = sens, especificidade = spec, ppv = ppv
    )
  })
  
  df_grade <- do.call(rbind, resultados_grade)
  validos <- subset(df_grade, !is.na(sensibilidade) & sensibilidade >= alvo_sens)
  
  if (nrow(validos) == 0) {
    stop("Nenhum limiar atingiu a sensibilidade alvo para ", nome_modelo)
  }
  
  # Maior limiar que ainda garante sensibilidade >= alvo_sens (minimiza falsos positivos)
  melhor <- validos[which.max(validos$limiar), ]
  
  data.frame(
    modelo = nome_modelo,
    auc_2025 = round(auc, 4),
    limiar_80sens = melhor$limiar,
    sensibilidade = round(melhor$sensibilidade, 4),
    especificidade = round(melhor$especificidade, 4),
    ppv = round(melhor$ppv, 4),
    vp = melhor$vp,
    fp = melhor$fp,
    fn = melhor$fn,
    vn = melhor$vn,
    stringsAsFactors = FALSE
  )
}

# Comparar os dois modelos no teste de 2025
comparacao_2025 <- rbind(
  avaliar_modelo_80sens("Regressão Logística", teste$outcome, prob_log, alvo_sens = 0.80),
  avaliar_modelo_80sens("Random Forest (ranger)", teste$outcome, prob_rf, alvo_sens = 0.80)
)

print(comparacao_2025, row.names = FALSE)