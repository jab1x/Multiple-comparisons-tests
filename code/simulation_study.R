# =============================================================================
# Симуляційне дослідження методів множинних порівнянь
# для лог-рангового тесту у кривих виживання
#
# Підхід:
# - глобальний K-sample log-rank тест: асимптотичний + перестановочний p-value;
# - попарні порівняння: перестановочні p-value;
# - множинні поправки: Bonferroni, Holm, step-down max-T, step-down min-P;
#
#
# Налаштування через env:
#   EXAMPLE_PERM   — кількість перестановок для ілюстративних прикладів
#                    (synthetic / Rossi). Більше = точніші p-значення
#   N_SIM          — кількість Монте-Карло ітерацій у симуляційному дослідженні
#                    (оцінка FWER та потужності)
#   N_PERM         — кількість перестановок всередині кожної ітерації симуляції
#   ALPHA          — рівень значущості для контролю FWER (за замовч. 0.05)
#   N_CORES        — кількість ядер CPU для паралельних обчислень
#   SEED_EXAMPLES  — seed для генерації ілюстративних датасетів
#   SEED_TYPE1     — seed для симуляції помилки І роду
#   SEED_POWER     — seed для симуляції потужності
# =============================================================================

library(survival)
library(parallel)

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || is.na(x)) y else x
}

get_env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(as.integer(default))
  }

  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) {
    as.integer(default)
  } else {
    parsed
  }
}

get_env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(as.numeric(default))
  }

  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) {
    as.numeric(default)
  } else {
    parsed
  }
}

cat("Кількість ядер:", detectCores(), "\n")

CONFIG <- list(
  example_perm = max(19L, get_env_int("EXAMPLE_PERM", 1999L)),
  sim_n = max(20L, get_env_int("N_SIM", 1000L)),
  sim_perm = max(19L, get_env_int("N_PERM", 199L)),
  alpha = get_env_num("ALPHA", 0.05),
  n_cores = max(1L, get_env_int("N_CORES", detectCores() - 1L)),
  seed_examples = get_env_int("SEED_EXAMPLES", 20260325L),
  seed_type1 = get_env_int("SEED_TYPE1", 20260326L),
  seed_power = get_env_int("SEED_POWER", 20260327L)
)

# ==============================================================
# ГЕНЕРАЦІЯ ДАНИХ
# ==============================================================

generate_survival_data <- function(group_sizes, hazard_rates, shape = 1,
                                   censoring_rate = 0.3, seed = NULL,
                                   labels = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  if (length(group_sizes) != length(hazard_rates)) {
    stop("group_sizes та hazard_rates мають мати однакову довжину.")
  }
  if (any(group_sizes <= 0) || any(hazard_rates <= 0)) {
    stop("group_sizes та hazard_rates мають бути додатними.")
  }

  k <- length(group_sizes)
  if (is.null(labels)) {
    labels <- paste("Група", seq_len(k))
  }

  time_vec <- numeric()
  event_vec <- integer()
  group_vec <- integer()

  for (j in seq_len(k)) {
    n_j <- group_sizes[j]
    hazard_j <- hazard_rates[j]

    # Для Weibull(shape, scale = s): HR між групами дорівнює
    # lambda_j / lambda_ref, якщо s = lambda^(-1 / shape).
    scale_j <- hazard_j^(-1 / shape)
    event_times <- rweibull(n_j, shape = shape, scale = scale_j)

    if (censoring_rate > 0 && censoring_rate < 1) {
      mean_event_time <- scale_j * gamma(1 + 1 / shape)
      censor_rate_j <- censoring_rate / ((1 - censoring_rate) * mean_event_time)
      cens_times <- rexp(n_j, rate = censor_rate_j)
    } else {
      cens_times <- rep(Inf, n_j)
    }

    obs_time <- pmin(event_times, cens_times)
    obs_event <- as.integer(event_times <= cens_times)

    time_vec <- c(time_vec, obs_time)
    event_vec <- c(event_vec, obs_event)
    group_vec <- c(group_vec, rep(j, n_j))
  }

  data.frame(
    time = time_vec,
    event = event_vec,
    group = factor(group_vec, labels = labels)
  )
}

# ==============================================================
# ДОПОМІЖНІ ФУНКЦІЇ ДЛЯ ЛОГ-РАНГУ І ПЕРЕСТАНОВОК
# ==============================================================

build_pair_index <- function(group_levels) {
  t(combn(seq_along(group_levels), 2))
}

build_pair_labels <- function(pair_index, group_levels) {
  apply(pair_index, 1, function(idx) {
    paste(group_levels[idx[1]], "vs", group_levels[idx[2]])
  })
}

logrank_z_two_group <- function(time, event, group1_indicator) {
  if (length(time) == 0 || sum(event) == 0) {
    return(0)
  }

  event_times <- sort(unique(time[event == 1]))
  if (length(event_times) == 0) {
    return(0)
  }

  observed_minus_expected <- 0
  variance_sum <- 0

  for (t_i in event_times) {
    at_risk <- time >= t_i
    n1 <- sum(at_risk & group1_indicator)
    n2 <- sum(at_risk & !group1_indicator)
    n_total <- n1 + n2

    d1 <- sum(time == t_i & event == 1 & group1_indicator)
    d2 <- sum(time == t_i & event == 1 & !group1_indicator)
    d_total <- d1 + d2

    if (d_total == 0 || n_total <= 1) {
      next
    }

    expected_1 <- d_total * n1 / n_total
    variance_1 <- d_total * (n_total - d_total) * n1 * n2 /
      (n_total^2 * (n_total - 1))

    observed_minus_expected <- observed_minus_expected + (d1 - expected_1)
    variance_sum <- variance_sum + variance_1
  }

  if (!is.finite(variance_sum) || variance_sum <= 0) {
    return(0)
  }

  observed_minus_expected / sqrt(variance_sum)
}

pairwise_logrank_z <- function(time, event, group_int, pair_index, pair_labels) {
  z_values <- numeric(nrow(pair_index))

  for (i in seq_len(nrow(pair_index))) {
    g1 <- pair_index[i, 1]
    g2 <- pair_index[i, 2]
    idx <- group_int %in% c(g1, g2)

    z_values[i] <- logrank_z_two_group(
      time = time[idx],
      event = event[idx],
      group1_indicator = group_int[idx] == g1
    )
  }

  names(z_values) <- pair_labels
  z_values
}

global_logrank_chisq <- function(time, event, group_factor) {
  suppressWarnings(
    survdiff(Surv(time, event) ~ group_factor)$chisq
  )
}

permutation_marginal_p_matrix <- function(abs_observed, abs_permuted) {
  all_stats <- rbind(abs_observed, abs_permuted)
  p_matrix <- matrix(NA_real_, nrow = nrow(all_stats), ncol = ncol(all_stats))
  colnames(p_matrix) <- colnames(abs_permuted)

  for (j in seq_len(ncol(all_stats))) {
    rank_min <- rank(all_stats[, j], ties.method = "min")
    p_matrix[, j] <- (nrow(all_stats) - rank_min + 1) / nrow(all_stats)
  }

  p_matrix
}

stepdown_maxT_pvalues <- function(abs_observed, abs_permuted) {
  m <- length(abs_observed)
  permutation_count <- nrow(abs_permuted)
  order_idx <- order(abs_observed, decreasing = TRUE)
  adjusted_ordered <- numeric(m)

  for (j in seq_len(m)) {
    reference_max <- apply(abs_permuted[, order_idx[j:m], drop = FALSE], 1, max)
    adjusted_ordered[j] <- (1 + sum(reference_max >= abs_observed[order_idx[j]])) /
      (permutation_count + 1)
  }

  adjusted_ordered <- cummax(adjusted_ordered)
  adjusted <- numeric(m)
  adjusted[order_idx] <- adjusted_ordered
  adjusted
}

stepdown_minP_pvalues <- function(observed_raw_p, permutation_raw_p) {
  m <- length(observed_raw_p)
  permutation_count <- nrow(permutation_raw_p)
  order_idx <- order(observed_raw_p, decreasing = FALSE)
  adjusted_ordered <- numeric(m)

  for (j in seq_len(m)) {
    reference_min <- apply(permutation_raw_p[, order_idx[j:m], drop = FALSE], 1, min)
    adjusted_ordered[j] <- (1 + sum(reference_min <= observed_raw_p[order_idx[j]])) /
      (permutation_count + 1)
  }

  adjusted_ordered <- cummax(adjusted_ordered)
  adjusted <- numeric(m)
  adjusted[order_idx] <- adjusted_ordered
  adjusted
}

permutation_pairwise_analysis <- function(df, n_perm = 999, seed = NULL,
                                          compute_global = TRUE) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  group_levels <- levels(df$group)
  pair_index <- build_pair_index(group_levels)
  pair_labels <- build_pair_labels(pair_index, group_levels)

  time <- df$time
  event <- df$event
  group_int <- as.integer(df$group)

  observed_z <- pairwise_logrank_z(time, event, group_int, pair_index, pair_labels)
  observed_abs <- abs(observed_z)
  asymptotic_p <- 2 * pnorm(-observed_abs)

  permuted_z <- matrix(NA_real_, nrow = n_perm, ncol = length(observed_z))
  colnames(permuted_z) <- pair_labels

  permuted_global <- if (compute_global) numeric(n_perm) else NULL

  for (b in seq_len(n_perm)) {
    perm_group <- sample(group_int, length(group_int), replace = FALSE)
    permuted_z[b, ] <- pairwise_logrank_z(
      time = time,
      event = event,
      group_int = perm_group,
      pair_index = pair_index,
      pair_labels = pair_labels
    )

    if (compute_global) {
      permuted_global[b] <- global_logrank_chisq(
        time = time,
        event = event,
        group_factor = factor(perm_group, levels = seq_along(group_levels),
                              labels = group_levels)
      )
    }
  }

  abs_permuted <- abs(permuted_z)
  marginal_p_matrix <- permutation_marginal_p_matrix(observed_abs, abs_permuted)
  permutation_p <- marginal_p_matrix[1, ]
  permutation_raw_for_resamples <- marginal_p_matrix[-1, , drop = FALSE]

  bonferroni_p <- p.adjust(permutation_p, method = "bonferroni")
  holm_p <- p.adjust(permutation_p, method = "holm")
  maxT_p <- stepdown_maxT_pvalues(observed_abs, abs_permuted)
  minP_p <- stepdown_minP_pvalues(permutation_p, permutation_raw_for_resamples)

  observed_global_chisq <- global_logrank_chisq(time, event, df$group)
  global_p_asym <- 1 - pchisq(observed_global_chisq, df = length(group_levels) - 1)
  global_p_perm <- if (compute_global) {
    (1 + sum(permuted_global >= observed_global_chisq)) / (n_perm + 1)
  } else {
    NA_real_
  }

  table_out <- data.frame(
    comparison = pair_labels,
    asymptotic_p = asymptotic_p,
    permutation_p = permutation_p,
    bonferroni_p = bonferroni_p,
    holm_p = holm_p,
    maxT_p = maxT_p,
    minP_p = minP_p,
    stringsAsFactors = FALSE
  )

  list(
    table = table_out,
    observed_z = observed_z,
    global_chisq = observed_global_chisq,
    global_p_asym = global_p_asym,
    global_p_perm = global_p_perm,
    pair_labels = pair_labels
  )
}

# ==============================================================
# ОПИСОВА СТАТИСТИКА І ЗБЕРЕЖЕННЯ
# ==============================================================

group_summary <- function(df) {
  groups <- levels(df$group)
  summary_df <- do.call(rbind, lapply(groups, function(g) {
    sub <- df[df$group == g, , drop = FALSE]
    data.frame(
      group = g,
      n = nrow(sub),
      events = sum(sub$event),
      censored = nrow(sub) - sum(sub$event),
      censoring_pct = 100 * mean(1 - sub$event),
      median_time = median(sub$time),
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary_df) <- NULL
  summary_df
}

print_group_summary <- function(summary_df) {
  cat("\n  Описова статистика:\n")
  for (i in seq_len(nrow(summary_df))) {
    row <- summary_df[i, ]
    cat(sprintf(
      "    %s: n=%d, подій=%d, цензуровано=%d (%.0f%%), медіана=%.2f\n",
      row$group, row$n, row$events, row$censored, row$censoring_pct, row$median_time
    ))
  }
}

print_pairwise_table <- function(result_table) {
  cat("\n  Зведена таблиця p-значень:\n")
  cat(sprintf(
    "  %-25s %8s %8s %8s %8s %8s %8s\n",
    "Порівняння", "Асимпт.", "Перест.", "Бонф.", "Холм", "max-T", "min-P"
  ))
  cat("  ", paste(rep("-", 95), collapse = ""), "\n")

  for (i in seq_len(nrow(result_table))) {
    row <- result_table[i, ]
    cat(sprintf(
      "  %-25s %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f\n",
      row$comparison,
      row$asymptotic_p,
      row$permutation_p,
      row$bonferroni_p,
      row$holm_p,
      row$maxT_p,
      row$minP_p
    ))
  }
}

write_pairwise_results <- function(result_table, filename) {
  write.csv(result_table, file = filename, row.names = FALSE)
  cat(sprintf("  Таблицю збережено: %s\n", filename))
}

write_group_summary <- function(summary_df, filename) {
  write.csv(summary_df, file = filename, row.names = FALSE)
  cat(sprintf("  Описову статистику збережено: %s\n", filename))
}

# ==============================================================
# ГРАФІКИ
# ==============================================================

plot_km <- function(df, title, filename) {
  surv_obj <- Surv(df$time, df$event)
  fit <- survfit(surv_obj ~ group, data = df)

  png(filename, width = 900, height = 560, res = 150)
  colors <- c("#0B6E4F", "#C84C09", "#3B6FB6", "#8B1E3F")
  plot(
    fit,
    col = colors[seq_along(levels(df$group))],
    lwd = 2.4,
    xlab = "Час",
    ylab = "S(t)",
    main = title,
    mark.time = TRUE
  )
  grid(col = "#D8D8D8")
  legend(
    "topright",
    legend = levels(df$group),
    col = colors[seq_along(levels(df$group))],
    lwd = 2.4,
    cex = 0.85,
    bty = "n"
  )
  dev.off()
  cat(sprintf("  Графік збережено: %s\n", filename))
}

plot_event_summary <- function(summary_df, title, filename) {
  mat <- rbind(summary_df$events, summary_df$censored)
  colnames(mat) <- summary_df$group
  rownames(mat) <- c("Подія", "Цензурування")

  png(filename, width = 900, height = 560, res = 150)
  barplot(
    mat,
    beside = FALSE,
    col = c("#0B6E4F", "#D9D9D9"),
    main = title,
    ylab = "Кількість спостережень",
    border = NA
  )
  legend("topright", legend = rownames(mat), fill = c("#0B6E4F", "#D9D9D9"), bty = "n")
  dev.off()
  cat(sprintf("  Графік збережено: %s\n", filename))
}

plot_pairwise_heatmap <- function(result_table, title, filename) {
  method_labels <- c("Асимпт.", "Перест.", "Bonf.", "Holm", "max-T", "min-P")
  mat <- t(as.matrix(result_table[, c(
    "asymptotic_p",
    "permutation_p",
    "bonferroni_p",
    "holm_p",
    "maxT_p",
    "minP_p"
  )]))

  display_mat <- pmin(mat, 0.15)
  palette_colors <- colorRampPalette(c("#0B6E4F", "#EADFC8", "#C84C09"))(100)

  png(filename, width = 980, height = 620, res = 150)
  par(mar = c(9, 10, 3, 2))
  image(
    x = seq_len(ncol(display_mat)),
    y = seq_len(nrow(display_mat)),
    z = t(display_mat[nrow(display_mat):1, , drop = FALSE]),
    col = palette_colors,
    axes = FALSE,
    xlab = "",
    ylab = "",
    zlim = c(0, 0.15),
    main = title
  )
  axis(1, at = seq_len(ncol(display_mat)), labels = result_table$comparison,
       las = 2, cex.axis = 0.85)
  axis(2, at = seq_len(nrow(display_mat)), labels = rev(method_labels),
       las = 2, cex.axis = 0.9)

  for (x in seq_len(ncol(display_mat) + 1)) {
    abline(v = x - 0.5, col = "white", lwd = 1)
  }
  for (y in seq_len(nrow(display_mat) + 1)) {
    abline(h = y - 0.5, col = "white", lwd = 1)
  }

  for (col_idx in seq_len(ncol(mat))) {
    for (row_idx in seq_len(nrow(mat))) {
      y_pos <- nrow(mat) - row_idx + 1
      text(
        x = col_idx,
        y = y_pos,
        labels = sprintf("%.3f", mat[row_idx, col_idx]),
        cex = 0.75
      )
    }
  }

  mtext("Значення > 0.15 обрізано для контрастності шкали", side = 1, line = 7.2, cex = 0.8)
  dev.off()
  cat(sprintf("  Графік збережено: %s\n", filename))
}

plot_simulation_panel <- function(result_matrix, title, ylab, filename, alpha_line = NULL) {
  colors <- c("#C84C09", "#3B6FB6", "#0B6E4F", "#8B1E3F", "#B38B00")

  png(filename, width = 980, height = 620, res = 150)
  par(mar = c(10, 4.5, 3, 1))
  barplot(
    t(result_matrix),
    beside = TRUE,
    col = colors,
    border = NA,
    las = 2,
    cex.names = 0.82,
    ylab = ylab,
    main = title,
    ylim = c(0, max(0.08, min(1, max(result_matrix) * 1.15)))
  )
  if (!is.null(alpha_line)) {
    abline(h = alpha_line, lty = 2, lwd = 2, col = "#444444")
  }
  legend(
    "topright",
    legend = c("Без корекції", "Bonferroni", "Holm", "max-T", "min-P"),
    fill = colors,
    cex = 0.82,
    bty = "n"
  )
  dev.off()
  cat(sprintf("Графік збережено: %s\n", filename))
}

plot_simulation_combined <- function(fwer_matrix, power_matrix, filename) {
  colors <- c("#C84C09", "#3B6FB6", "#0B6E4F", "#8B1E3F", "#B38B00")

  png(filename, width = 1400, height = 560, res = 150)
  par(mfrow = c(1, 2), mar = c(9, 4.5, 3, 1))

  barplot(
    t(fwer_matrix),
    beside = TRUE,
    col = colors,
    border = NA,
    las = 2,
    cex.names = 0.75,
    ylab = "FWER",
    main = "Помилка І роду"
  )
  abline(h = 0.05, lty = 2, lwd = 2, col = "#444444")
  legend("topright", legend = c("Без корекції", "Bonferroni", "Holm", "max-T", "min-P"),
         fill = colors, cex = 0.72, bty = "n")

  barplot(
    t(power_matrix),
    beside = TRUE,
    col = colors,
    border = NA,
    las = 2,
    cex.names = 0.75,
    ylab = "Power",
    main = "Потужність",
    ylim = c(0, 1)
  )
  legend("topright", legend = c("Без корекції", "Bonferroni", "Holm", "max-T", "min-P"),
         fill = colors, cex = 0.72, bty = "n")

  dev.off()
  cat(sprintf("Графік збережено: %s\n", filename))
}

# ==============================================================
# АНАЛІЗ ОКРЕМОГО ДАТАСЕТУ
# ==============================================================

analyze_dataset <- function(df, dataset_label, prefix, n_perm, seed) {
  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(dataset_label, "\n")

  summary_df <- group_summary(df)
  print_group_summary(summary_df)

  results <- permutation_pairwise_analysis(df, n_perm = n_perm, seed = seed, compute_global = TRUE)

  cat("  Глобальний тест:\n")
  cat(sprintf(
    "    Асимптотичний: chi^2=%.4f, p=%.6f\n",
    results$global_chisq, results$global_p_asym
  ))
  cat(sprintf(
    "    Перестановочний (B=%d): p=%.6f\n",
    n_perm, results$global_p_perm
  ))

  print_pairwise_table(results$table)

  write_group_summary(summary_df, sprintf("%s_group_summary_R.csv", prefix))
  write_pairwise_results(results$table, sprintf("%s_pairwise_results_R.csv", prefix))

  plot_km(df, sprintf("Криві Каплана-Маєра: %s", dataset_label),
          sprintf("kaplan_meier_%s_R.png", prefix))
  plot_event_summary(summary_df, sprintf("Події та цензурування: %s", dataset_label),
                     sprintf("event_censoring_%s_R.png", prefix))
  plot_pairwise_heatmap(results$table, sprintf("Попарні p-значення: %s", dataset_label),
                        sprintf("pairwise_heatmap_%s_R.png", prefix))

  list(summary = summary_df, results = results)
}

# ==============================================================
# ОДНА ІТЕРАЦІЯ МОНТЕ-КАРЛО
# ==============================================================

single_sim_type1 <- function(seed_i, group_sizes, hazard_rates_null, shape,
                             censoring_rate, alpha, n_perm) {
  df <- generate_survival_data(
    group_sizes = group_sizes,
    hazard_rates = hazard_rates_null,
    shape = shape,
    censoring_rate = censoring_rate,
    seed = seed_i
  )

  analysis <- permutation_pairwise_analysis(
    df = df,
    n_perm = n_perm,
    seed = seed_i + 100000L,
    compute_global = FALSE
  )

  c(
    raw = as.integer(any(analysis$table$permutation_p < alpha)),
    bonf = as.integer(any(analysis$table$bonferroni_p < alpha)),
    holm = as.integer(any(analysis$table$holm_p < alpha)),
    maxT = as.integer(any(analysis$table$maxT_p < alpha)),
    minP = as.integer(any(analysis$table$minP_p < alpha))
  )
}

single_sim_power <- function(seed_i, group_sizes, hazard_rates_alt, shape,
                             censoring_rate, alpha, n_perm, true_diff_indices) {
  df <- generate_survival_data(
    group_sizes = group_sizes,
    hazard_rates = hazard_rates_alt,
    shape = shape,
    censoring_rate = censoring_rate,
    seed = seed_i
  )

  analysis <- permutation_pairwise_analysis(
    df = df,
    n_perm = n_perm,
    seed = seed_i + 200000L,
    compute_global = FALSE
  )

  table_out <- analysis$table
  any_true <- function(pvals) {
    any(pvals[true_diff_indices] < alpha)
  }

  c(
    raw = as.integer(any_true(table_out$permutation_p)),
    bonf = as.integer(any_true(table_out$bonferroni_p)),
    holm = as.integer(any_true(table_out$holm_p)),
    maxT = as.integer(any_true(table_out$maxT_p)),
    minP = as.integer(any_true(table_out$minP_p))
  )
}

# ==============================================================
# ПАРАЛЕЛЬНИЙ ЗАПУСК
# ==============================================================

simulation_helper_names <- c(
  "build_pair_index",
  "build_pair_labels",
  "generate_survival_data",
  "global_logrank_chisq",
  "logrank_z_two_group",
  "pairwise_logrank_z",
  "permutation_marginal_p_matrix",
  "permutation_pairwise_analysis",
  "stepdown_maxT_pvalues",
  "stepdown_minP_pvalues",
  "single_sim_type1",
  "single_sim_power"
)

evaluate_type1_error <- function(n_sim, group_sizes, hazard_rates_null,
                                 shape = 1, censoring_rate = 0.3,
                                 alpha = 0.05, n_perm = 199,
                                 master_seed = 42, n_cores = CONFIG$n_cores) {
  set.seed(master_seed)
  seeds <- sample.int(2^31 - 1, n_sim)

  if (n_cores <= 1L) {
    results <- lapply(
      seeds,
      single_sim_type1,
      group_sizes = group_sizes,
      hazard_rates_null = hazard_rates_null,
      shape = shape,
      censoring_rate = censoring_rate,
      alpha = alpha,
      n_perm = n_perm
    )
  } else {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    clusterExport(cl, simulation_helper_names, envir = globalenv())
    clusterEvalQ(cl, library(survival))

    results <- parLapply(
      cl, seeds, single_sim_type1,
      group_sizes = group_sizes,
      hazard_rates_null = hazard_rates_null,
      shape = shape,
      censoring_rate = censoring_rate,
      alpha = alpha,
      n_perm = n_perm
    )
  }

  res_mat <- do.call(rbind, results)
  colMeans(res_mat)
}

evaluate_power <- function(n_sim, group_sizes, hazard_rates_alt,
                           shape = 1, censoring_rate = 0.3,
                           alpha = 0.05, n_perm = 199,
                           master_seed = 123, true_diff_indices,
                           n_cores = CONFIG$n_cores) {
  set.seed(master_seed)
  seeds <- sample.int(2^31 - 1, n_sim)

  if (n_cores <= 1L) {
    results <- lapply(
      seeds,
      single_sim_power,
      group_sizes = group_sizes,
      hazard_rates_alt = hazard_rates_alt,
      shape = shape,
      censoring_rate = censoring_rate,
      alpha = alpha,
      n_perm = n_perm,
      true_diff_indices = true_diff_indices
    )
  } else {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    clusterExport(cl, simulation_helper_names, envir = globalenv())
    clusterEvalQ(cl, library(survival))

    results <- parLapply(
      cl, seeds, single_sim_power,
      group_sizes = group_sizes,
      hazard_rates_alt = hazard_rates_alt,
      shape = shape,
      censoring_rate = censoring_rate,
      alpha = alpha,
      n_perm = n_perm,
      true_diff_indices = true_diff_indices
    )
  }

  res_mat <- do.call(rbind, results)
  colMeans(res_mat)
}

# ==============================================================
# КОНКРЕТНІ АНАЛІЗИ
# ==============================================================

analyze_synthetic <- function() {
  df <- generate_survival_data(
    group_sizes = c(24, 24, 24),
    hazard_rates = c(1.0, 0.70, 0.40),
    shape = 1,
    censoring_rate = 0.20,
    seed = CONFIG$seed_examples,
    labels = c("Контроль", "Терапія A", "Терапія B")
  )

  analyze_dataset(
    df = df,
    dataset_label = "СИНТЕТИЧНІ ДАНІ: 3 терапевтичні групи",
    prefix = "synthetic",
    n_perm = CONFIG$example_perm,
    seed = CONFIG$seed_examples + 1L
  )
}

analyze_rossi <- function() {
  Rossi <- tryCatch({
    if (!requireNamespace("carData", quietly = TRUE)) {
      install.packages("carData", repos = "https://cloud.r-project.org", quiet = TRUE)
    }
    data(Rossi, package = "carData", envir = environment())
    get("Rossi", envir = environment())
  }, error = function(e) {
    read.csv("https://vincentarelbundock.github.io/Rdatasets/csv/carData/Rossi.csv")
  })

  Rossi$risk_group <- factor(
    ifelse(Rossi$prio <= 1, 1,
           ifelse(Rossi$prio <= 3, 2, 3)),
    labels = c("Низький (0-1)", "Помірний (2-3)", "Високий (4+)")
  )

  df <- data.frame(
    time = Rossi$week,
    event = Rossi$arrest,
    group = Rossi$risk_group
  )

  analyze_dataset(
    df = df,
    dataset_label = "Rossi Recidivism",
    prefix = "rossi",
    n_perm = CONFIG$example_perm,
    seed = CONFIG$seed_examples + 2L
  )
}

run_simulation_study <- function() {
  n_sim <- CONFIG$sim_n
  n_perm <- CONFIG$sim_perm
  alpha <- CONFIG$alpha

  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat(sprintf(
    "СИМУЛЯЦІЙНЕ ДОСЛІДЖЕННЯ: N_SIM=%d, N_PERM=%d, ядер=%d\n",
    n_sim, n_perm, CONFIG$n_cores
  ))
  cat(paste(rep("=", 70), collapse = ""), "\n")

  cat("\nЧАСТИНА 1: ПОМИЛКА І РОДУ (FWER)\n")
  type1_scenarios <- list(
    "n=15, ценз.20%" = list(gs = c(15, 15, 15), hr = c(1, 1, 1), cr = 0.2),
    "n=15, ценз.50%" = list(gs = c(15, 15, 15), hr = c(1, 1, 1), cr = 0.5),
    "n=10, ценз.20%" = list(gs = c(10, 10, 10), hr = c(1, 1, 1), cr = 0.2),
    "n=(10,15,20)" = list(gs = c(10, 15, 20), hr = c(1, 1, 1), cr = 0.3)
  )

  results_type1 <- list()
  for (scenario_name in names(type1_scenarios)) {
    scenario <- type1_scenarios[[scenario_name]]
    cat(sprintf("\n  Сценарій: %s\n", scenario_name))
    fwer <- evaluate_type1_error(
      n_sim = n_sim,
      group_sizes = scenario$gs,
      hazard_rates_null = scenario$hr,
      censoring_rate = scenario$cr,
      alpha = alpha,
      n_perm = n_perm,
      master_seed = CONFIG$seed_type1,
      n_cores = CONFIG$n_cores
    )
    results_type1[[scenario_name]] <- fwer
    cat(sprintf(
      "    raw: %.4f | bonf: %.4f | holm: %.4f | maxT: %.4f | minP: %.4f\n",
      fwer["raw"], fwer["bonf"], fwer["holm"], fwer["maxT"], fwer["minP"]
    ))
  }

  cat("\nЧАСТИНА 2: ПОТУЖНІСТЬ\n")
  power_scenarios <- list(
    "HR=1.5, ценз.20%" = list(gs = c(15, 15, 15), hr = c(1, 1, 1.5), cr = 0.2),
    "HR=2.0, ценз.20%" = list(gs = c(15, 15, 15), hr = c(1, 1, 2.0), cr = 0.2),
    "HR=2.0, ценз.50%" = list(gs = c(15, 15, 15), hr = c(1, 1, 2.0), cr = 0.5),
    "HR=2.0, n=(10,15,20)" = list(gs = c(10, 15, 20), hr = c(1, 1, 2.0), cr = 0.3)
  )

  # Порядок пар для 3 груп: (1,2), (1,3), (2,3)
  true_diff_indices <- c(2, 3)
  results_power <- list()

  for (scenario_name in names(power_scenarios)) {
    scenario <- power_scenarios[[scenario_name]]
    cat(sprintf("\n  Сценарій: %s\n", scenario_name))
    power_est <- evaluate_power(
      n_sim = n_sim,
      group_sizes = scenario$gs,
      hazard_rates_alt = scenario$hr,
      censoring_rate = scenario$cr,
      alpha = alpha,
      n_perm = n_perm,
      master_seed = CONFIG$seed_power,
      true_diff_indices = true_diff_indices,
      n_cores = CONFIG$n_cores
    )
    results_power[[scenario_name]] <- power_est
    cat(sprintf(
      "    raw: %.4f | bonf: %.4f | holm: %.4f | maxT: %.4f | minP: %.4f\n",
      power_est["raw"], power_est["bonf"], power_est["holm"],
      power_est["maxT"], power_est["minP"]
    ))
  }

  fwer_mat <- do.call(rbind, results_type1)
  power_mat <- do.call(rbind, results_power)

  write.csv(data.frame(scenario = rownames(fwer_mat), fwer_mat),
            file = "simulation_type1_results_R.csv", row.names = FALSE)
  write.csv(data.frame(scenario = rownames(power_mat), power_mat),
            file = "simulation_power_results_R.csv", row.names = FALSE)
  cat("Таблиці збережено: simulation_type1_results_R.csv, simulation_power_results_R.csv\n")

  plot_simulation_panel(
    result_matrix = fwer_mat,
    title = "Помилка І роду (FWER)",
    ylab = "Ймовірність помилки",
    filename = "simulation_fwer_R.png",
    alpha_line = alpha
  )
  plot_simulation_panel(
    result_matrix = power_mat,
    title = "Потужність",
    ylab = "Power",
    filename = "simulation_power_R.png",
    alpha_line = NULL
  )
  plot_simulation_combined(
    fwer_matrix = fwer_mat,
    power_matrix = power_mat,
    filename = "simulation_results_R.png"
  )

  list(type1 = fwer_mat, power = power_mat)
}

# ==============================================================
# ГОЛОВНИЙ БЛОК
# ==============================================================

main <- function() {
  cat("Модуль: simulation_study.R\n")
  cat("Дипломна робота: Множинні порівняння гіпотез на основі\n")
  cat("лог-рангового тесту у кривих виживання\n\n")
  cat(sprintf(
    "Налаштування: EXAMPLE_PERM=%d | N_SIM=%d | N_PERM=%d | ALPHA=%.3f | CORES=%d\n",
    CONFIG$example_perm, CONFIG$sim_n, CONFIG$sim_perm, CONFIG$alpha, CONFIG$n_cores
  ))

  t_start <- proc.time()

  synthetic_res <- analyze_synthetic()
  rossi_res <- analyze_rossi()
  simulation_res <- run_simulation_study()

  elapsed <- (proc.time() - t_start)["elapsed"]

  cat("\n", paste(rep("=", 70), collapse = ""), "\n")
  cat("ДОСЛІДЖЕННЯ ЗАВЕРШЕНО\n")
  cat(sprintf("Загальний час: %.1f хвилин\n", elapsed / 60))
  cat("Файли:\n")
  cat("  - kaplan_meier_synthetic_R.png\n")
  cat("  - event_censoring_synthetic_R.png\n")
  cat("  - pairwise_heatmap_synthetic_R.png\n")
  cat("  - kaplan_meier_rossi_R.png\n")
  cat("  - event_censoring_rossi_R.png\n")
  cat("  - pairwise_heatmap_rossi_R.png\n")
  cat("  - simulation_fwer_R.png\n")
  cat("  - simulation_power_R.png\n")
  cat("  - simulation_results_R.png\n")
  cat("  - synthetic_group_summary_R.csv\n")
  cat("  - synthetic_pairwise_results_R.csv\n")
  cat("  - rossi_group_summary_R.csv\n")
  cat("  - rossi_pairwise_results_R.csv\n")
  cat("  - simulation_type1_results_R.csv\n")
  cat("  - simulation_power_results_R.csv\n")
  cat(paste(rep("=", 70), collapse = ""), "\n")

  invisible(list(
    synthetic = synthetic_res,
    rossi = rossi_res,
    simulation = simulation_res
  ))
}

main()
