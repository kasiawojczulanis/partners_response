# ============================================================
# The study: "Limited capacity for parental compensation under
# experimental handicap in a small pelagic seabird, the Little Auk"
#
# SCRIPT 3 of 3 — ECOLOGICAL CONSTRAINTS SIMULATION
# Question 3: Are there ecological limits that could constrain compensatory behaviour?
# ============================================================


# Basics -----
library(tidyverse)
library(data.table)
library(patchwork)

SEED <- 2026   
N_POOL <- 10000
N_SIM  <- 1000
T_MAX  <- 48 * 60   # 48 h window, in minutes

theme_set(theme_minimal(base_size = 12))

role_colors       <- c(control = "grey50", deploy = "tomato", partner = "darkorange")
sim_colors        <- c(Realistic = "#4C72B0", Efficient = "tomato")


# Data prep 
# activity-block durations, control birds only, early chick rearing, complete (non-truncated) intervals only
raw_dt <- readRDS("./Data/activity_controls_chr1.rds")

# Foraging-trip duration: 
# artifact screening (Supplementary) 

ff_all <- raw_dt %>% filter(behav_blocks == "foraging_flight")

ff25 <- ff_all %>%
  filter(tot_dur_min <= quantile(tot_dur_min, 0.25)) %>%
  ggplot(aes(x = tot_dur_min)) +
  geom_histogram(bins = 30, fill = "grey", color = "white", alpha = 0.85) +
  geom_vline(xintercept = 20, color = "tomato", linewidth = 1.1, linetype = "dashed") +
  scale_x_continuous(
    breaks = seq(0, max(ff_all$tot_dur_min, na.rm = TRUE), by = 5),
    expand = c(0.01, 0.01)
  ) +
  labs(x = "Duration (minutes)", y = "Count",
       title = "Short-flight durations", subtitle = "below 25th percentile") +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "gray30"),
        panel.grid.minor = element_blank())

ff75 <- ff_all %>%
  filter(tot_dur_min >= quantile(tot_dur_min, 0.75)) %>%
  ggplot(aes(x = tot_dur_min / 60)) +
  geom_histogram(bins = 30, fill = "grey", color = "white", alpha = 0.85) +
  geom_vline(xintercept = 24, color = "tomato", linewidth = 1.1, linetype = "dashed") +
  labs(x = "Duration (hours)", y = "Count",
       title = "Long-flight durations", subtitle = "above 75th percentile") +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "gray30"),
        panel.grid.minor = element_blank())

ff_artifacts <- ff25 + ff75 +
  plot_annotation(tag_levels = "A",
                  title = "Foraging-flight duration artefact screening")

ggsave("Plots/Supplementary_foraging_artifacts.png", ff_artifacts,
       width = 12, height = 5, dpi = 600, bg = "white")

# Artefact-free foraging-trip pool
ff_dur <- ff_all %>%
  filter(tot_dur_min > 20) %>%     # drop short artefacts
  filter(tot_dur_min <= 24 * 60)   # drop long artefacts

n_excluded <- nrow(ff_all) - nrow(ff_dur)
message(sprintf("Foraging-flight artefacts excluded: %d of %d (%.1f%%)",
                n_excluded, nrow(ff_all), 100 * n_excluded / nrow(ff_all)))


# Distribution diagnostics ----
# pooled vs. by season suplementary) 
p_forage_pooled <- ggplot(ff_dur, aes(x = log(tot_dur_min))) +
  geom_density(fill = "#4C72B0", alpha = 0.7, color = NA) +
  labs(title = "Foraging trips — years pooled", x = "log(duration, min)", y = "Density") +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

p_forage_season <- ggplot(ff_dur, aes(x = log(tot_dur_min))) +
  geom_density(fill = "#55A868", alpha = 0.7, color = NA) +
  facet_wrap(~season) +
  labs(title = "Foraging trips — by season", x = "log(duration, min)", y = "Density") +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

p_other <- raw_dt %>%
  filter(behav_blocks %in% c("colony", "nest", "latency")) %>%
  ggplot(aes(x = log(tot_dur_min))) +
  facet_grid(season ~ behav_blocks) +
  geom_density(fill = "#4C72B0", alpha = 0.7, color = NA) +
  labs(x = "log(duration, min)", y = "Density") +
  theme(panel.grid.minor = element_blank())

ff_dist <- p_forage_pooled + p_forage_season +
  plot_annotation(title = "Density distributions of foraging-trip duration",
                  theme = theme(plot.title = element_text(size = 18, face = "bold")))

ggsave("Plots/Suppl_foraging_distributions.png", ff_dist,
       width = 12, height = 5, dpi = 600, bg = "white")
ggsave("Plots/Suppl_other_activity_distributions.png", p_other,
       width = 12, height = 6, dpi = 600, bg = "white")

# No apparent bimodality within or across seasons for any category
# categories pooled across seasons for the simulation (see Methods in the main text)


# Build resampling pools ----- 
# bootstrap and KDE, both methods run
# (main text = KDE, Supplement = bootstrap)

get_pool <- function(df, state) {
  df %>% filter(behav_blocks == state) %>% pull(tot_dur_min)
}

pool_latency_raw <- get_pool(raw_dt, "latency")
pool_nest_raw    <- get_pool(raw_dt, "nest")
pool_colony_raw  <- get_pool(raw_dt, "colony")
pool_forage_raw  <- ff_dur$tot_dur_min   # artefact-screened, per fix above

# Bootstrap resampling 
bootstrap_sample <- function(n, x, seed) {
  set.seed(seed)
  sample(x, size = n, replace = TRUE)
}

# KDE-based resampling
# on the log scale (durations are right-skewed;
# sampling log(duration) and exponentiating avoids negative-tail
# leakage entirely, rather than post-hoc clipping dens$x >= 0, and is
# consistent with the log-scale diagnostics above) 

kde_sample <- function(n, x, seed, grid_n = 2048) {
  set.seed(seed)
  d <- density(log(x), n = grid_n)
  exp(sample(d$x, size = n, replace = TRUE, prob = d$y))
}

generate_pools <- function(method = c("kde", "bootstrap"), n = N_POOL, seed = SEED) {
  method <- match.arg(method)
  sampler <- if (method == "kde") kde_sample else bootstrap_sample
  list(
    forage  = sampler(n, pool_forage_raw,  seed),
    latency = sampler(n, pool_latency_raw, seed),
    nest    = sampler(n, pool_nest_raw,    seed),
    colony  = sampler(n, pool_colony_raw,  seed)
  )
}

pools_kde      <- generate_pools("kde")
pools_boot     <- generate_pools("bootstrap")


# Bootstrap vs KDE comparison -----
# (Supplementary)

df_pool_compare <- bind_rows(
  as_tibble(pools_boot) %>% mutate(method = "Bootstrap"),
  as_tibble(pools_kde)  %>% mutate(method = "KDE")
) %>%
  pivot_longer(cols = c(forage, latency, nest, colony),
               names_to = "variable", values_to = "value")

p_boot_kde <- ggplot(df_pool_compare, aes(x = value, color = method)) +
  geom_density(linewidth = 1.1) +
  facet_wrap(~variable, scales = "free") +
  labs(x = "Duration (minutes)", y = "Density",
       title = "Bootstrap vs. KDE resampling — pooled duration distributions")

ggsave("Plots/Suppl_bootstrap_vs_kde.png", p_boot_kde,
       width = 12, height = 6, dpi = 600, bg = "white")

# Simulation engine ----

simulate_one_day <- function(T_max, pool_forage, pool_latency, pool_nest, pool_colony) {
  t <- 0
  n_flights <- 0
  
  repeat {
    forage_time <- sample(pool_forage, 1)
    if (t + forage_time > T_max) break
    t <- t + forage_time
    n_flights <- n_flights + 1
    
    latency_time <- sample(pool_latency, 1)
    if (t + latency_time > T_max) break
    t <- t + latency_time
    
    nest_time <- sample(pool_nest, 1)
    if (t + nest_time > T_max) break
    t <- t + nest_time
    
    colony_time <- sample(pool_colony, 1)
    if (t + colony_time > T_max) break
    t <- t + colony_time
  }
  
  n_flights
}

run_simulation <- function(pools, n_sim = N_SIM, seed = SEED) {
  set.seed(seed)
  replicate(n_sim, simulate_one_day(T_MAX, pools$forage, pools$latency,
                                    pools$nest, pools$colony))
}

summarise_sim <- function(x) {
  tibble(
    n_sim  = length(x),
    median = median(x),
    q25    = quantile(x, 0.25),
    q75    = quantile(x, 0.75),
    min    = min(x),
    max    = max(x)
  )
}

plot_sim_hist <- function(x, title, fill = "grey", median_color = "tomato") {
  s <- summarise_sim(x)
  ggplot(tibble(n_flights = x), aes(x = n_flights)) +
    geom_histogram(binwidth = 1, fill = fill, color = "black", alpha = 0.5) +
    geom_vline(xintercept = s$min,    color = "grey40", linetype = "dotted", linewidth = 1) +
    geom_vline(xintercept = s$max,    color = "grey40", linetype = "dotted", linewidth = 1) +
    geom_vline(xintercept = s$q25,    color = "black",  linetype = "dashed", linewidth = 1) +
    geom_vline(xintercept = s$q75,    color = "black",  linetype = "dashed", linewidth = 1) +
    geom_vline(xintercept = s$median, color = median_color, linewidth = 1.1) +
    scale_x_continuous(breaks = seq(s$min, s$max, by = 1), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(title = title, 
         x = "Number of foraging trips per 48-hour", y = "Frequency") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))
}


# SIMULATION 1 — realistic time budget
# (main text, KDE)

results_realistic_kde  <- run_simulation(pools_kde)
results_realistic_boot <- run_simulation(pools_boot)   # Supplement robustness check

summary_realistic_kde  <- summarise_sim(results_realistic_kde)
summary_realistic_boot <- summarise_sim(results_realistic_boot)
summary_realistic_kde   
summary_realistic_boot

ps1 <- plot_sim_hist(results_realistic_kde,
                     title = "Realistic time budget")


# SIMULATION 2 — theoretical maximum 
# (non-foraging behaviour reduced to empirical 25th percentile; main text, KDE)

restrict_to_q25 <- function(pools) {
  pools$latency <- pools$latency[pools$latency <= quantile(pools$latency, 0.25)]
  pools$nest    <- pools$nest[pools$nest       <= quantile(pools$nest,    0.25)]
  pools$colony  <- pools$colony[pools$colony   <= quantile(pools$colony, 0.25)]
  pools
}

pools_kde_q25  <- restrict_to_q25(pools_kde)
pools_boot_q25 <- restrict_to_q25(pools_boot)

results_efficient_kde  <- run_simulation(pools_kde_q25)
results_efficient_boot <- run_simulation(pools_boot_q25)

summary_efficient_kde  <- summarise_sim(results_efficient_kde)
summary_efficient_boot <- summarise_sim(results_efficient_boot)
summary_efficient_kde   
summary_efficient_boot

ps2 <- plot_sim_hist(results_efficient_kde,
                     title = "Maximally-efficient time budget")


# Plot
plot_provisioning_ceiling <- ps1 + ps2 +
  plot_annotation(
    tag_levels = c( "A", "B"))

ggsave("Plots/Figure_5_provisioning_ceiling.pdf", plot_provisioning_ceiling,
       width = 12, height = 5, bg = "white")

# Bootstrap-based equivalent
# (Supplementary) 
ps1_boot <- plot_sim_hist(results_realistic_boot, "Realistic time budget")
ps2_boot <- plot_sim_hist(results_efficient_boot, "Maximally-efficient time budget")

plot_sim_suppl <- ps1_boot + ps2_boot +
  plot_annotation(tag_levels = c("A", "B"))

ggsave("Plots/Suppl_provisioning_ceiling_bootstrap.png", plot_sim_suppl,
       width = 12, height = 5, dpi = 600, bg = "white")


# # Syntehsis 
# # (not executed, for the presentation only)
# df_depl_obs <- readRDS("C:/Users/kasia/Dropbox/Working files/Projects/Partners_response/Data/nfeeds_chr1_df.rds") %>%
#   mutate(role = factor(partner_device_stat, levels = c("control", "deploy", "partner")),
#          nfeeds = as.integer(nfeeds))
# 
# obs_summary <- df_depl_obs %>%
#   filter(role %in% c("control", "partner")) %>%
#   group_by(role) %>%
#   summarise(mean_nfeeds = mean(nfeeds), median_nfeeds = median(nfeeds), n = n(), .groups = "drop")
# obs_summary
# 
# obs_control_mean <- obs_summary$mean_nfeeds[obs_summary$role == "control"]
# obs_partner_mean <- obs_summary$mean_nfeeds[obs_summary$role == "partner"]
# 
# add_observed_refs <- function(p) {
#   p +
#     geom_vline(xintercept = obs_control_mean, color = "firebrick", linetype = "longdash", linewidth = 1) +
#     geom_vline(xintercept = obs_partner_mean, color = "firebrick", linetype = "solid",    linewidth = 1) +
#     # Labels are pushed outward from their own line (control text ends at
#     # its line, partner text starts at its line) rather than stacked
#     # vertically, so they stay legible even when the two means are close
#     # together.
#     annotate("text", x = obs_control_mean, y = Inf, label = "control",
#              vjust = 1.5, hjust = 1.15, color = "firebrick", size = 3.5, fontface = "italic") +
#     annotate("text", x = obs_partner_mean, y = Inf, label = "partner",
#              vjust = 1.5, hjust = -0.15, color = "firebrick", size = 3.5, fontface = "italic")
# }
# 
# # median line recoloured to black here (median_color argument) so it reads
# # distinctly from the red observed-rate reference lines above
# p_synth_realistic <- add_observed_refs(
#   plot_sim_hist(results_realistic_kde,
#                 title = "Realistic time budget",
#                 median_color = "black")
# ) + theme_minimal(base_size = 13) + theme(panel.grid.minor = element_blank())
# 
# p_synth_efficient <- add_observed_refs(
#   plot_sim_hist(results_efficient_kde,
#                 title = "Maximally-efficient time budget",
#                 median_color = "black")
# ) + theme_minimal(base_size = 13) + theme(panel.grid.minor = element_blank())
# 
# p_synthesis <- (p_synth_realistic | p_synth_efficient) +
#   plot_layout(guides = "collect") +
#   plot_annotation(
#     title = "Observed provisioning rates against the realistic vs. efficient ceiling",
#     subtitle = "A: realistic time budget; B: maximally-efficient time budget. Red vertical lines: mean observed\nfeeding rate (control, partner). Black line = simulated median; black dashed = IQR; dotted = full range.",
#     tag_levels = "A"
#   ) &
#   theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 14))
# 
# p_synthesis
# 
# # Quantify both sides of the contrast:
# message(sprintf(
#   "Observed partner mean (%.2f) falls at the %.0fth percentile of the REALISTIC-budget simulation (median %.0f, IQR %.0f-%.0f) -> already near the natural ceiling.",
#   obs_partner_mean, 100 * mean(results_realistic_kde <= obs_partner_mean),
#   summary_realistic_kde$median, summary_realistic_kde$q25, summary_realistic_kde$q75
# ))
# message(sprintf(
#   "Observed partner mean (%.2f) falls at only the %.0fth percentile of the EFFICIENT-budget simulation (median %.0f, IQR %.0f-%.0f) -> nowhere near the behaviourally attainable maximum.",
#   obs_partner_mean, 100 * mean(results_efficient_kde <= obs_partner_mean),
#   summary_efficient_kde$median, summary_efficient_kde$q25, summary_efficient_kde$q75
# ))
# message(sprintf(
#   "Reaching the efficient-budget median (%.0f) would require partners to exceed their observed rate by %.0f%%.",
#   summary_efficient_kde$median, 100 * (summary_efficient_kde$median / obs_partner_mean - 1)
# ))
# message(sprintf(
#   "Control birds sit at the %.0fth / %.0fth percentile of the realistic / efficient simulations respectively.",
#   100 * mean(results_realistic_kde <= obs_control_mean), 100 * mean(results_efficient_kde <= obs_control_mean)
# ))
