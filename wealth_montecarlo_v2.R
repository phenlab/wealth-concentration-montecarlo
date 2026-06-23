# =====================================================================
# Wealth-concentration Monte Carlo — v2 (data-estimated)
# ---------------------------------------------------------------------
# What changed from v1:
#   * Drift, volatility, AND mean-reversion are now ESTIMATED from the
#     full WID annual series (1990-2024), not asserted.
#   * Four-rung ladder (top 1% / 0.1% / 0.01% / 0.001%).
#   * Parameter uncertainty is bootstrapped INTO the fan bands
#     (v1 bands showed only simulation noise).
#   * Endpoint robustness: re-run ending 2024 vs ending 2021.
#
# Model (unchanged structure, in wealth-ratio space):
#   R_t   = S_t / (1 - S_t)            ratio of top wealth to the rest
#   gap_t = log(R_t) - log(R_{t-1})    annual log-growth of that ratio
#   gap_t = mu + phi*(gap_{t-1}-mu) + sigma*eps_t      (AR(1))
#   S_t   = R_t / (1 + R_t)            back to a share, bounded in (0,1)
#
# Reproducible: set.seed(42). Reads data/wid_top_wealth_shares_world.csv.
# =====================================================================

set.seed(42)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
})

dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

# ---- 0. Load the validated WID data ----------------------------------
wid <- read.csv("data/wid_top_wealth_shares_world.csv", stringsAsFactors = FALSE)
stopifnot(all(c("percentile","year","value") %in% names(wid)))

rung_levels <- c("p99p100","p99.9p100","p99.99p100","p99.999p100")
rung_labels <- c("p99p100"="Top 1%","p99.9p100"="Top 0.1%",
                 "p99.99p100"="Top 0.01%","p99.999p100"="Top 0.001%")

# ---- 1. Parameter estimation ----------------------------------------
# Estimate (mu, phi, sigma) of the AR(1) gap model from a share series.
# mu  = mean annual gap (the drift)   -- robust, just the sample mean
# phi = lag-1 autocorrelation of the demeaned gap (the "momentum")
# sigma = sd of the AR(1) innovations
estimate_params <- function(years, shares) {
  o <- order(years); years <- years[o]; shares <- shares[o]
  R <- shares / (1 - shares)
  L <- log(R)
  g <- diff(L)                                 # annual gaps
  mu <- mean(g)
  dev <- g - mu
  if (length(dev) >= 3 && sum(dev^2) > 0) {
    phi <- sum(head(dev,-1) * tail(dev,-1)) / sum(dev^2)
    phi <- max(min(phi, 0.95), -0.5)           # keep it sane/stable
    e   <- tail(dev,-1) - phi * head(dev,-1)
    sigma <- sd(e)
  } else { phi <- 0; sigma <- sd(g) }
  list(mu = mu, phi = phi, sigma = sigma, g = g,
       s_last = tail(shares,1), year_last = tail(years,1),
       hist_pp_yr = (tail(shares,1) - shares[1]) / (tail(years,1) - years[1]) * 100,
       n = length(shares))
}

window_series <- function(perc, y0, y1) {
  d <- wid %>% filter(percentile == perc, year >= y0, year <= y1) %>% arrange(year)
  list(years = d$year, shares = d$value)
}

# ---- 2. Per-rung estimates (primary window 1995-2024) ---------------
Y0 <- 1995
param_table <- lapply(rung_levels, function(p){
  s <- window_series(p, Y0, 2024)
  est <- estimate_params(s$years, s$shares)
  data.frame(rung = rung_labels[p],
             mu = round(est$mu,4), phi = round(est$phi,3),
             sigma = round(est$sigma,4),
             hist_pp_per_yr = round(est$hist_pp_yr,3),
             s_2024 = round(est$s_last,4),
             n_years = est$n)
}) %>% bind_rows()

cat("\n==== Estimated parameters by rung (window", Y0, "-2024) ====\n")
print(param_table, row.names = FALSE)

# ---- 3. Bootstrap parameter uncertainty (moving-block) --------------
block_boot_params <- function(g, B = 2000, block = 4) {
  n <- length(g); if (n < block + 1) block <- max(2, floor(n/2))
  nb <- ceiling(n / block)
  draws <- matrix(NA_real_, B, 3, dimnames = list(NULL, c("mu","phi","sigma")))
  for (b in 1:B) {
    starts <- sample(1:(n - block + 1), nb, replace = TRUE)
    idx <- as.vector(vapply(starts, function(s) s:(s+block-1), integer(block)))[1:n]
    gb  <- g[idx]
    mu  <- mean(gb); dev <- gb - mu
    if (sum(dev^2) > 0) {
      phi <- sum(head(dev,-1)*tail(dev,-1)) / sum(dev^2)
      phi <- max(min(phi, 0.95), -0.5)
      e   <- tail(dev,-1) - phi*head(dev,-1); sigma <- sd(e)
    } else { phi <- 0; sigma <- sd(gb) }
    draws[b,] <- c(mu, phi, sigma)
  }
  draws[is.finite(rowSums(draws)), , drop = FALSE]
}

# ---- 4. Forward Monte Carlo with parameter uncertainty --------------
simulate <- function(s0, param_draws, n_paths = 20000, horizon = 100) {
  L <- rep(log(s0/(1-s0)), n_paths)
  pick <- param_draws[sample(nrow(param_draws), n_paths, replace = TRUE), , drop = FALSE]
  mu <- pick[,"mu"]; phi <- pick[,"phi"]; sigma <- pick[,"sigma"]
  gap_prev <- mu
  out <- matrix(NA_real_, n_paths, horizon + 1); out[,1] <- s0
  for (t in 1:horizon) {
    gap <- mu + phi*(gap_prev - mu) + rnorm(n_paths, 0, sigma)
    L <- L + gap
    out[, t+1] <- 1 / (1 + exp(-L))            # = R/(1+R) with R=exp(L)
    gap_prev <- gap
  }
  out
}

# Flexible version for the three "what-if" worlds (Finding 5).
#   mu_fixed       : override the drift with a fixed value (the "even stronger" world)
#   decay_halflife : let the drift decay over time toward 0 (the "fades out" world)
# In both cases the bootstrapped phi and sigma are kept, so parameter
# uncertainty still flows into every world.
simulate_world <- function(s0, param_draws, n_paths = 20000, horizon = 100,
                           mu_fixed = NA, decay_halflife = NA) {
  L <- rep(log(s0/(1-s0)), n_paths)
  pick <- param_draws[sample(nrow(param_draws), n_paths, replace = TRUE), , drop = FALSE]
  mu <- pick[,"mu"]; phi <- pick[,"phi"]; sigma <- pick[,"sigma"]
  if (!is.na(mu_fixed)) mu <- rep(mu_fixed, n_paths)         # elevated world
  lambda <- if (!is.na(decay_halflife)) log(2)/decay_halflife else 0
  gap_prev <- mu
  out <- matrix(NA_real_, n_paths, horizon + 1); out[,1] <- s0
  for (t in 1:horizon) {
    mu_t <- mu * exp(-lambda * t)                            # decays only if lambda>0
    gap  <- mu_t + phi*(gap_prev - mu_t) + rnorm(n_paths, 0, sigma)
    L <- L + gap
    out[, t+1] <- 1 / (1 + exp(-L))
    gap_prev <- gap
  }
  out
}

first_passage_year <- function(mat, thresh, base_year) {
  apply(mat, 1, function(r){ w <- which(r >= thresh); if(length(w)) base_year+(w[1]-1) else NA_integer_ })
}
prob_reached <- function(mat, thresh) {
  cmax <- t(apply(mat, 1, cummax)); colMeans(cmax >= thresh)
}

run_projection <- function(perc, y_end, n_paths = 20000, horizon = 100) {
  s <- window_series(perc, Y0, y_end)
  est <- estimate_params(s$years, s$shares)
  draws <- block_boot_params(est$g, B = 2000, block = 4)
  base_year <- est$year_last
  mat <- simulate(est$s_last, draws, n_paths, horizon)
  years <- base_year:(base_year + horizon)
  list(est = est, draws = draws, mat = mat, years = years, base_year = base_year)
}

# ---- 5. Primary projection: Top 0.01%, ending 2024 ------------------
MAIN <- "p99.99p100"
pr <- run_projection(MAIN, 2024)

q <- t(apply(pr$mat, 2, quantile, probs = c(.05,.25,.5,.75,.95), na.rm = TRUE))
fan <- data.frame(year = pr$years, p05=q[,1], p25=q[,2], p50=q[,3], p75=q[,4], p95=q[,5])

thr <- c(0.15, 0.20, 0.25)
fp <- lapply(thr, function(t) first_passage_year(pr$mat, t, pr$base_year))
names(fp) <- paste0(thr*100,"%")
med_cross <- sapply(fp, function(x) if(all(is.na(x))) NA else median(x, na.rm=TRUE))
never20  <- mean(is.na(fp[["20%"]]))
final_med <- fan$p50[nrow(fan)]

cat("\n==== Primary projection: Top 0.01%, window", Y0, "-2024 ====\n")
cat(sprintf("Estimated mu=%.4f  phi=%.3f  sigma=%.4f  (start share %.3f in %d)\n",
            pr$est$mu, pr$est$phi, pr$est$sigma, pr$est$s_last, pr$base_year))
cat("Median first-crossing year:\n")
for (nm in names(med_cross)) cat(sprintf("   %5s share : %s\n", nm,
                                         ifelse(is.na(med_cross[nm]), "not reached (median)", round(med_cross[nm]))))
cat(sprintf("Share never reaching 20%% within 100 yrs : %.1f%%\n", 100*never20))
cat(sprintf("Median projected share in %d            : %.1f%%\n", max(pr$years), 100*final_med))

# ---- 6. Endpoint robustness: re-run ending 2021 ---------------------
pr21 <- run_projection(MAIN, 2021)
fp21 <- first_passage_year(pr21$mat, 0.20, pr21$base_year)
cat("\n==== Endpoint robustness (Top 0.01%, 20% threshold) ====\n")
cat(sprintf("  ending 2024 : median crossing %s | mu=%.4f sigma=%.4f\n",
            round(median(fp[["20%"]], na.rm=TRUE)), pr$est$mu, pr$est$sigma))
cat(sprintf("  ending 2021 : median crossing %s | mu=%.4f sigma=%.4f\n",
            ifelse(all(is.na(fp21)),"not reached",round(median(fp21,na.rm=TRUE))),
            pr21$est$mu, pr21$est$sigma))

# ---- 6b. Finding 5: the three "what-if" worlds ---------------------
# All three reuse the bootstrapped parameters and 2024 start share from the
# base run; only the assumption about the future drift changes.
scen_draws <- pr$draws
s0_scen    <- pr$est$s_last
by_scen    <- pr$base_year

run_world <- function(mu_fixed = NA, decay = NA) {
  m <- simulate_world(s0_scen, scen_draws, n_paths = 20000, horizon = 100,
                      mu_fixed = mu_fixed, decay_halflife = decay)
  fp20 <- first_passage_year(m, 0.20, by_scen)
  list(p20 = mean(!is.na(fp20)),
       med20 = if (all(is.na(fp20))) NA else median(fp20, na.rm = TRUE),
       final_med = median(m[, ncol(m)], na.rm = TRUE))
}

w_keep <- run_world()                       # "it keeps going" (estimated drift)
w_up   <- run_world(mu_fixed = 0.05)        # "even stronger"  (drift = 0.05)
w_fade <- run_world(decay = 20)             # "it fades out"   (20-yr half-life)

cat("\n==== Finding 5: three worlds (Top 0.01%, reaching 20%) ====\n")
fmt <- function(w) sprintf("P(reach 20%% within 100y)=%3.0f%%   median crossing %-6s   median share 2124=%.0f%%",
                           100*w$p20, ifelse(is.na(w$med20),"never",round(w$med20)), 100*w$final_med)
cat("  keeps going  :", fmt(w_keep), "\n")
cat("  even stronger:", fmt(w_up),   "\n")
cat("  fades out    :", fmt(w_fade), "\n")

# ---- 7. Figures -----------------------------------------------------
# 7a. Ladder (absolute shares): the raw levels. Honest, but note it does NOT
#     show growth RATES, because equal pixels mean different proportions up
#     vs down the chart. Use 7a2 (indexed) to show who grew fastest.
hist_df <- wid %>% filter(percentile %in% rung_levels, year >= 1970, year <= 2024) %>%
  mutate(rung = factor(rung_labels[percentile], levels = rung_labels))
p_ladder <- ggplot(hist_df, aes(year, value, color = rung)) +
  geom_line(linewidth = 0.9) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "The ladder, absolute shares: each rung's slice of all world wealth",
       subtitle = "Deeper rungs are nested inside the ones above. For growth RATES, see the indexed version.",
       x = NULL, y = "Share of all world wealth", color = NULL) +
  theme_minimal(base_size = 12)
ggsave("figures/mc_ladder.png", p_ladder, width = 8, height = 5, dpi = 120)

# 7a2. Indexed ladder: each rung divided by its OWN 1995 value, so the lines
#      show how many times over each group's share has multiplied. THIS is the
#      figure that shows the tip pulling away fastest (the "higher = faster" claim).
base95 <- wid %>% filter(percentile %in% rung_levels, year == 1995) %>%
  select(percentile, base = value)
idx_df <- wid %>%
  filter(percentile %in% rung_levels, year >= 1995, year <= 2024) %>%
  left_join(base95, by = "percentile") %>%
  mutate(index = value / base,
         rung  = factor(rung_labels[percentile], levels = rung_labels))
p_ladder_idx <- ggplot(idx_df, aes(year, index, color = rung)) +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey60") +
  geom_line(linewidth = 0.9) +
  scale_y_continuous(labels = function(x) paste0(x, "x")) +
  labs(title = "The ladder, indexed: how much each rung's share has multiplied since 1995",
       subtitle = "Every line starts at 1x in 1995. The deeper the rung, the faster it climbs.",
       x = NULL, y = "Share relative to 1995 (1995 = 1x)", color = NULL) +
  theme_minimal(base_size = 12)
ggsave("figures/mc_ladder_indexed.png", p_ladder_idx, width = 8, height = 5, dpi = 120)
cat("\nLadder multiples (share in 2024 / share in 1995):\n")
print(idx_df %>% filter(year == 2024) %>%
        transmute(rung, multiple = round(index, 2)) %>% as.data.frame(), row.names = FALSE)


# 7b. Fan chart: Top 0.01% history + projected bands (param uncertainty included)
hist01 <- wid %>% filter(percentile == MAIN, year >= 1990, year <= 2024)
p_fan <- ggplot() +
  geom_ribbon(data = fan, aes(year, ymin = p05, ymax = p95), fill = "grey80") +
  geom_ribbon(data = fan, aes(year, ymin = p25, ymax = p75), fill = "grey65") +
  geom_line(data = fan, aes(year, p50), color = "firebrick", linewidth = 1) +
  geom_line(data = hist01, aes(year, value), color = "black", linewidth = 0.9) +
  geom_hline(yintercept = 0.20, linetype = "dashed", color = "grey40") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "Top 0.01% wealth share: measured history + projected futures",
       subtitle = "Bands include parameter uncertainty (bootstrapped), not just simulation noise",
       x = NULL, y = "Share of all world wealth") +
  theme_minimal(base_size = 12)
ggsave("figures/mc_fan_top001.png", p_fan, width = 8, height = 5, dpi = 120)

# 7c. First-passage histogram (20%)
fp20 <- fp[["20%"]]; fp20 <- fp20[!is.na(fp20)]
p_fp <- ggplot(data.frame(year = fp20), aes(year)) +
  geom_histogram(binwidth = 2, fill = "steelblue", color = "white") +
  geom_vline(xintercept = median(fp20), color = "firebrick", linewidth = 1) +
  labs(title = "When does the Top 0.01% share first reach 20%?",
       subtitle = paste0("Median ", round(median(fp20)),
                         " | ", round(100*never20,1), "% of futures never reach it within 100 yrs"),
       x = "Year", y = "Number of simulated futures") +
  theme_minimal(base_size = 12)
ggsave("figures/mc_firstpass_top001.png", p_fp, width = 8, height = 5, dpi = 120)

# 7d. Probability reached over time (15/20/25%)
prob_df <- bind_rows(lapply(thr, function(t)
  data.frame(year = pr$years, thresh = paste0(t*100,"%"), p = prob_reached(pr$mat, t))))
p_prob <- ggplot(prob_df, aes(year, p, color = thresh)) +
  geom_line(linewidth = 1) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0,1)) +
  labs(title = "Probability the Top 0.01% share has reached a threshold, by year",
       x = NULL, y = "Probability", color = "Threshold") +
  theme_minimal(base_size = 12)
ggsave("figures/mc_prob_top001.png", p_prob, width = 8, height = 5, dpi = 120)

# ---- 8. Save machine-readable outputs -------------------------------
write.csv(param_table, "output/params_by_rung.csv", row.names = FALSE)
write.csv(fan,        "output/fan_top001.csv",      row.names = FALSE)
summary_df <- data.frame(
  metric = c("mu_2024","phi_2024","sigma_2024","median_15pct","median_20pct",
             "median_25pct","never_20pct_within_100y","median_share_end","median_20pct_end2021"),
  value  = c(round(pr$est$mu,4), round(pr$est$phi,3), round(pr$est$sigma,4),
             med_cross["15%"], med_cross["20%"], med_cross["25%"],
             round(100*never20,1), round(100*final_med,1),
             ifelse(all(is.na(fp21)),NA,median(fp21,na.rm=TRUE))))
write.csv(summary_df, "output/key_results.csv", row.names = FALSE)

cat("\nDone. Figures in figures/, tables in output/.\n")
cat("Compare to v1 ASSERTED values: sigma was 0.06, phi was 0.60.\n")