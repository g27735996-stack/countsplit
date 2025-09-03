library(ggplot2)
library(dplyr)
library(kpodclustr)
library(mclust)
library(furrr)
library(progressr)

handlers(handler_txtprogressbar(clear = FALSE))


# 随机缺失 + 聚类 + 回归
countsplit_cluster_summary <- function(X, ep, trueclusters=rep(1, NROW(X))) {
  n <- nrow(X)
  p <- ncol(X)
  total_elements <- n * p
  num_missing <- floor(total_elements * ep)
  
  missing_idx <- sample(1:total_elements, num_missing, replace = FALSE)
  X_cluster <- X
  X_regression <- matrix(NA, n, p)
  X_cluster[missing_idx] <- NA
  X_regression[missing_idx] <- X[missing_idx]
  
  # 聚类
  clusters_raw <- as.factor(kpod(X_cluster, 2)$cluster)
  
  # 多数表决，把簇标签和真实的L对齐（对应L=0的簇设为基准） 
  tab <- table(clusters_raw, trueclusters) 
  levs <- levels(clusters_raw) 
  col0 <- which(colnames(tab) %in% c("0", 0)) 
  ref_lev <- levs[which.max(tab[, col0])] 
  clusters <- stats::relevel(clusters_raw, ref = ref_lev)
  
  ari_score <- adjustedRandIndex(clusters, trueclusters)
  
  # 回归
  regression_results <- lapply(1:p, function(j) {
    y <- X_regression[, j]
    ok <- !is.na(y)
    if (length(unique(clusters[ok])) < 2) {
      return(c(coef = NA, pval = NA))
    }
    fit <- lm(y ~ clusters, subset = ok)
    coefs <- summary(fit)$coefficients
    if (nrow(coefs) < 2) {
      return(c(coef = NA, pval = NA))
    } else {
      return(c(coef = coefs[2, 1], pval = coefs[2, 4]))
    }
  })
  
  regression_df <- as.data.frame(do.call(rbind, regression_results))
  
  # 返回结果
  return(list(
    regression_df = regression_df,  
    ari = ari_score
  ))
}


# 单次实验
one_trial_summary <- function(n, p, sig_strength, ep, intercepts) {
  L <- sample(c(0,1), size=n, replace=TRUE)
  Fs <- rep(sig_strength, p)
  LFT <- outer(L, Fs)
  Lambda <- t(apply(LFT, 1, function(u) u + intercepts))
  X <- apply(Lambda, 2, function(u) rnorm(length(u), mean = u, sd = 1))
  
  res <- countsplit_cluster_summary(X, ep, L)
  
  list(
    regression_df = res$regression_df %>%
      mutate(sig_strength = sig_strength, ep = ep),
    ari = data.frame(sig_strength = sig_strength, ep = ep, ari = res$ari)
  )
}


# 参数设置
n_ <- 2000
p_ <- 2000
sig_strength_vals <- 0:5  
ep_vals <- c(0.1, 0.25, 0.5, 0.75, 0.9)

intercepts_cases <- list(
  rep(log(3), p_),     # Low intercept
  rep(log(25), p_)     # High intercept
)

case_names <- c("Low intercept", "High intercept")
n_reps <- 100 


# 并行运行
plan(multisession, workers = 8)
handlers(global = TRUE)

with_progress({
  p <- progressor(along = 1:n_reps)
  
  results <- future_map(1:n_reps, function(rep) {
    p()
    tmp_list <- list()
    for (ci in seq_along(intercepts_cases)) {
      intercepts <- intercepts_cases[[ci]]
      case_name <- case_names[ci]
      
      for (sig in sig_strength_vals) {
        for (ep in ep_vals) {
          tmp <- one_trial_summary(n_, p_, sig, ep, intercepts)
          tmp$regression_df$case <- case_name
          tmp$regression_df$rep <- rep
          tmp$ari$case <- case_name
          tmp$ari$rep <- rep
          tmp_list[[length(tmp_list)+1]] <- tmp
        }
      }
    }
    tmp_list
  })
})


# 整理结果
regression_all <- bind_rows(lapply(results, function(lst) bind_rows(lapply(lst, `[[`, "regression_df"))))
ari_all <- bind_rows(lapply(results, function(lst) bind_rows(lapply(lst, `[[`, "ari"))))


# 绘图数据

# 1.QQ plot
qq_data <- regression_all %>%
  filter(!is.na(pval)) %>%
  group_by(case, ep, sig_strength, rep) %>%
  mutate(theoretical = qunif(ppoints(n())),
         observed = sort(pval)) %>%
  ungroup()

# 2.ARI
ari_summary <- ari_all %>%
  group_by(case, ep, sig_strength) %>%
  summarise(mean_ari = mean(ari), .groups = "drop")

# 3.Power Curve
power_summary <- regression_all %>%
  filter(!is.na(coef)) %>%
  mutate(coef_abs = abs(coef),
         coef_bin = round(coef_abs, 3)) %>%
  group_by(case, ep, coef_bin) %>%
  summarise(power = mean(pval < 0.05, na.rm=TRUE), .groups = "drop") %>%
  filter(coef_bin <= 1)

# 4.MSE Boxplot
coef_mse_data <- regression_all %>%
  filter(!is.na(coef)) %>%
  mutate(true_coef = sig_strength,              
         sq_error = (coef - true_coef)^2) %>%   
  group_by(case, sig_strength, ep, rep) %>%
  summarise(mse = mean(sq_error, na.rm = TRUE), .groups = "drop")


# 绘图

# 1.QQ plot
ggplot(qq_data, aes(x = theoretical, y = observed, color = factor(ep))) +
  geom_point(alpha=0.4) +
  geom_abline(slope=1, intercept=0, linetype="dashed") +
  facet_wrap(case~ep) +
  labs(x = "Theoretical Quantiles", y = "Observed p-values",
       color = "Missing Rate (ep)") +
  theme_minimal()

# 2.ARI
ggplot(ari_summary, aes(x = sig_strength, y = mean_ari, color = factor(ep))) +
  geom_point(size=1) +
  geom_smooth(se = FALSE, method = "loess", span = 0.75) +
  facet_wrap(~ case) +
  labs(x = "Signal Strength", y = "Adjusted Rand Index (ARI)", 
       color = "Missing Rate (ep)") +
  theme_minimal() +
  scale_x_continuous(breaks = 0:5)

# 3.Power Curve
ggplot(power_summary, aes(x = coef_bin, y = power, color = factor(ep))) +
  geom_point(size=0.5) +
  geom_smooth(se=FALSE, method="glm", method.args=list(family="binomial")) +
  facet_wrap(~ case) +
  labs(x = "|Coefficient|", y = "P(pval < 0.05)", 
       color = "Missing Rate (ep)") +
  theme_minimal() +
  scale_x_continuous(limits = c(0, 1))

# 4.MSE Boxplot
ggplot(coef_mse_data, aes(x = factor(ep), y = mse, fill = factor(ep))) +
  geom_boxplot(outlier.size = 0.5) +
  facet_grid(case ~ sig_strength,
             labeller = labeller(sig_strength = label_value)) +
  labs(
    x = "Missing Rate (ep)",
    y = "Coefficient MSE",
    fill = "Missing Rate",
    subtitle = "Signal Strength"   
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 5),
    plot.subtitle = element_text(hjust = 0.5)  
  )
