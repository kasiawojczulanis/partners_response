# ============================================================
# The study: "Limited capacity for parental compensation under
# experimental handicap in a small pelagic seabird, the Little Auk"
#
# Script 1 of 3 — DURING-DEPLOYMENT ANALYSIS
# Question 1: Does the provisioning effort of a parent change when its partner is experimentally burdened?
# A) comparing provisioning rates among logger-equipped individuals, 
# their unmanipulated partners and parents from control pairs, all in respect to sex; 
# B) comparing the relationship between male and female provisioning effort in experimental and control nests.
# ============================================================

# Basics ----- 
library(tidyverse)
library(brms)
library(tidybayes)
library(bayesplot)
library(patchwork)
library(emmeans)
library(loo)
library(posterior)
library(scales)

prop_zero <- function(x) mean(x == 0)

options(mc.cores = parallel::detectCores())
CHAINS  <- 4
ITER    <- 4000
WARMUP  <- 1000
ADAPT_D <- 0.999
SEED    <- 2026
MAX_TREEDEPTH <- 15

theme_set(theme_minimal(base_size = 12))
tight_x_theme <- theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),  
    axis.title.x = element_text(size = 9)
  )



# Shared color palette (used identically across both scripts) 
sex_colors        <- c(m = "steelblue", f = "brown")
sex_colors_named  <- c(Male = "steelblue", Female = "brown")
role_colors        <- c(control = "grey50", deploy = "tomato", partner = "darkorange")
role_colors_named  <- c(Control = "grey50", Deploy = "tomato", Partner = "darkorange")
group_colors        <- c(control = "grey50", experimental = "tomato")
group_colors_named  <- c(Control = "grey50", Experimental = "tomato")

# color by the sex identity of the equipped bird (none = grey/control-like)
# (for the coordination analyses with sex of the equipped  considered)
sexdepl_colors <- c(none = "grey50", male_equipped = "steelblue", female_equipped = "brown")
sexdepl_colors_named <- c(Control = "grey50", `Male equipped` = "steelblue", `Female equipped` = "brown")


# Data prep -----
df_depl <- readRDS("C:/Users/kasia/Dropbox/Working files/Projects/Partners_response/Data/nfeeds_chr1_df.rds")

df_depl <- df_depl %>%
  mutate(
    bird_id     = paste0(sx, "_", nest),
    season      = factor(season),
    sx          = factor(sx, levels = c("m", "f")),
    nest        = factor(nest),
    device_type = if_else(nest_device_stat == "control", "control", nest_device_stat) %>%
      factor(levels = c("control", "gps", "acc")),
    group       = if_else(nest_device_stat == "control", "control", "experimental") %>%
      factor(levels = c("control", "experimental")),
    role        = factor(partner_device_stat, levels = c("control", "deploy", "partner")),
    nfeeds      = as.integer(nfeeds)
  )

# Sample sizes and sex ratios -----
# Suppl. Table S0
df_depl %>%
  distinct(season, nest, nest_device_stat) %>%
  count(season, nest_device_stat)

df_depl %>%
  filter(nest_device_stat %in% c("acc", "gps"), partner_device_stat == "deploy") %>%
  group_by(sx, nest_device_stat) %>%
  summarise(n = n(), .groups = "drop")


# Error distribution -----
# Poisson vs zero-inflated Poisson

df_depl %>%
  group_by(role) %>%
  summarise(mean = mean(nfeeds), var = var(nfeeds),
            prop_zero = mean(nfeeds == 0), n = n()) %>%
  mutate(pois_exp = exp(-mean), ratio = mean / var)

# Poisson (diagnostic baseline) 
priors_pois_depl <- c(
  prior(normal(0, 1), class = sd, group = season)
)

fit_poisson_depl <- brm(
  nfeeds ~ role * sx + (1 | nest) + (1 | season),
  data = df_depl, family = poisson(link = "log"),
  prior = priors_pois_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_poisson_depl)
prior_summary(fit_poisson_depl)

pars_poisson_depl <- c("b_Intercept", "b_roledeploy", "b_rolepartner")
mcmc_combo(as.array(fit_poisson_depl), combo = c("trace", "dens_overlay"), pars = pars_poisson_depl)

# Zero-inflation check: fails specifically for "deploy", motivating ZIP below
p1 <- pp_check(fit_poisson_depl, type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_poisson_depl, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)

combined <- p1 + p2 + plot_layout(ncol = 2) +
  theme(plot.tag = element_text(size = 14, face = "bold"))
ggsave("Plots/Supplementary_pp1.png", combined, width = 10, height = 5, dpi = 300)

# Zero-inflated Poisson, zi ~ role
priors_zip_depl <- c(
  prior(normal(0, 1), class = sd, group = season),
  prior(normal(0, 2), class = b, dpar = zi),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_zip_depl <- brm(
  bf(nfeeds ~ role * sx + (1 | nest) + (1 | season), zi ~ role),
  data = df_depl, family = zero_inflated_poisson(),
  prior = priors_zip_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_zip_depl)
rhat(fit_zip_depl)

# Zero-inflated Poisson, zi ~ 1 
priors_zip_depl_zi1 <- c(
  prior(normal(0, 1), class = sd, group = season),
  prior(normal(0, 2), class = b),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_zip_depl_zi1 <- brm(
  bf(nfeeds ~ role * sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df_depl, family = zero_inflated_poisson(),
  prior = priors_zip_depl_zi1,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),  # adapt_delta bumped, to eliminate divergences
  seed = SEED
)

summary(fit_zip_depl_zi1)
rhat(fit_zip_depl_zi1)

# Confirm 0 divergent transitions and inspect the season/nest variance geometry
pairs(fit_zip_depl_zi1, variable = c("sd_season__Intercept", "sd_nest__Intercept"),
      np = nuts_params(fit_zip_depl_zi1))

# Formal comparison: zi ~ role vs zi ~ 1 
fit_zip_depl     <- add_criterion(fit_zip_depl, "loo")
fit_zip_depl_zi1 <- add_criterion(fit_zip_depl_zi1, "loo")

loo_compare(fit_zip_depl, fit_zip_depl_zi1)
pareto_k_table(loo(fit_zip_depl))
pareto_k_table(loo(fit_zip_depl_zi1))

pp_check(fit_zip_depl,     type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
pp_check(fit_zip_depl_zi1, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)

# Decision: zi ~ 1 retained - statistically indistinguishable from zi ~ role,
# |elpd_diff| < 4; simpler and avoids a poorly identified zi_rolepartner
# coefficient, since "partner" had zero observed zero-counts


# Pooling over device type (gps vs acc) ----
# Family/zi structure carried forward unchanged (zero_inflated_poisson, zi ~ 1)
# fit on the experimental subset.

df_exp_depl <- df_depl %>% filter(group == "experimental")

# Sanity check: is zero-inflation still evident in this subset?
df_exp_depl %>%
  group_by(role) %>%
  summarise(mean = mean(nfeeds), var = var(nfeeds), prop_zero = mean(nfeeds == 0), n = n())

priors_pois_exp_depl <- c(
  prior(normal(0, 0.5), class = sd, group = season),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_device_depl <- brm(
  bf(nfeeds ~ role + sx + device_type + (1 | nest) + (1 | season), zi ~ 1),
  data = df_exp_depl, family = zero_inflated_poisson(),
  prior = priors_pois_exp_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

fit_devpooled_depl <- brm(
  bf(nfeeds ~ role + sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df_exp_depl, family = zero_inflated_poisson(),
  prior = priors_pois_exp_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_device_depl)
summary(fit_devpooled_depl)

# Convergence diagnostics
rhat(fit_device_depl); neff_ratio(fit_device_depl)
rhat(fit_devpooled_depl); neff_ratio(fit_devpooled_depl)

sum(nuts_params(fit_device_depl)$Value[nuts_params(fit_device_depl)$Parameter == "divergent__"])
sum(nuts_params(fit_devpooled_depl)$Value[nuts_params(fit_devpooled_depl)$Parameter == "divergent__"])

# Trace/density plots
pars_device_depl  <- c("b_Intercept", "b_rolepartner", "b_sxf", "b_device_typeacc")
pars_devpool_depl <- c("b_Intercept", "b_rolepartner", "b_sxf")

trace_device_depl <- mcmc_trace(as.array(fit_device_depl), pars = pars_device_depl,
                                 np = nuts_params(fit_device_depl)) + ggtitle("Device-type model: trace")
dens_device_depl  <- mcmc_dens_overlay(as.array(fit_device_depl), pars = pars_device_depl) +
  ggtitle("Device-type model: density")

trace_devpool_depl <- mcmc_trace(as.array(fit_devpooled_depl), pars = pars_devpool_depl,
                                  np = nuts_params(fit_devpooled_depl)) + ggtitle("Device-pooled model: trace")
dens_devpool_depl  <- mcmc_dens_overlay(as.array(fit_devpooled_depl), pars = pars_devpool_depl) +
  ggtitle("Device-pooled model: density")

combined_device_depl <- (trace_device_depl | dens_device_depl) / (trace_devpool_depl | dens_devpool_depl) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_depl_device_pooled_trace_density.png", combined_device_depl,
       width = 14, height = 14, dpi = 300, bg = "white")

# Posterior predictive checks
p1 <- pp_check(fit_device_depl,    type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_devpooled_depl, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_device_depl,    type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p4 <- pp_check(fit_devpooled_depl, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p5 <- pp_check(fit_device_depl,    type = "dens_overlay", ndraws = 100)
p6 <- pp_check(fit_devpooled_depl, type = "dens_overlay", ndraws = 100)

combined <- (p1 | p3 | p5) /  (p2 | p4 | p6) 

combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: deployment models",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_deploy.png", combined, 
       width = 10, height = 12, dpi = 600)

# Model comparison
fit_device_depl    <- add_criterion(fit_device_depl, "loo")
fit_devpooled_depl <- add_criterion(fit_devpooled_depl, "loo")

loo_compare(fit_device_depl, fit_devpooled_depl)
pareto_k_table(loo(fit_device_depl))
pareto_k_table(loo(fit_devpooled_depl))

# Decision: device_type pooled out
# (not credible, PPCs equivalent, pooled, model favoured by LOO)


# Pooling over seasons -----

priors_pois_depl2 <- c(
  prior(normal(0, 0.5), class = sd, group = season),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_season_depl <- brm(
  bf(nfeeds ~ role + sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df_depl, family = zero_inflated_poisson(),
  prior = priors_pois_depl2,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),  # adapt_delta bumped, to eliminate divergences
  seed = SEED
)

pairs(fit_season_depl, variable = c("sd_season__Intercept", "sd_nest__Intercept"),
      np = nuts_params(fit_season_depl))

summary(fit_season_depl)
rhat(fit_season_depl); neff_ratio(fit_season_depl)
sum(nuts_params(fit_season_depl)$Value[nuts_params(fit_season_depl)$Parameter == "divergent__"])  # confirm 0

fit_seaspooled_depl <- brm(
  bf(nfeeds ~ role + sx + (1 | nest), zi ~ 1),
  data = df_depl, family = zero_inflated_poisson(),
  prior = c(prior(normal(-2, 2), class = Intercept, dpar = zi)),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_seaspooled_depl)
rhat(fit_seaspooled_depl); neff_ratio(fit_seaspooled_depl)

p1 <- pp_check(fit_season_depl,     type = "stat", stat = "prop_zero", ndraws = 1000) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4)) 
p2 <- pp_check(fit_seaspooled_depl,     type = "stat", stat = "prop_zero", ndraws = 1000) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4)) 
p3 <- pp_check(fit_season_depl,     type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4))
p4 <- pp_check(fit_seaspooled_depl, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4))
p5 <- pp_check(fit_season_depl,     type = "dens_overlay", ndraws = 100) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4))
p6 <- pp_check(fit_seaspooled_depl, type = "dens_overlay", ndraws = 100) +
  tight_x_theme +
  scale_x_continuous(breaks = pretty_breaks(n = 4))

combined <- (p1 | p3 | p5) /  (p2 | p4 | p6) 

combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: season models",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_deploy_seas.png", combined, 
       width = 10, height = 12, dpi = 600)


pars_season_depl <- c("b_Intercept", "b_roledeploy", "b_rolepartner", "b_sxf")

trace_season_depl <- mcmc_trace(as.array(fit_season_depl), pars = pars_season_depl,
                                 np = nuts_params(fit_season_depl)) + ggtitle("Season model: trace")
dens_season_depl  <- mcmc_dens_overlay(as.array(fit_season_depl), pars = pars_season_depl) +
  ggtitle("Season model: density")

trace_seaspooled_depl <- mcmc_trace(as.array(fit_seaspooled_depl), pars = pars_season_depl,
                                     np = nuts_params(fit_seaspooled_depl)) + ggtitle("Pooled model: trace")
dens_seaspooled_depl  <- mcmc_dens_overlay(as.array(fit_seaspooled_depl), pars = pars_season_depl) +
  ggtitle("Pooled model: density")

combined_season_depl <- (trace_season_depl | dens_season_depl) / (trace_seaspooled_depl | dens_seaspooled_depl) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_depl_season_pooled_trace_density.png", combined_season_depl,
       width = 14, height = 14, dpi = 300, bg = "white")

fit_season_depl     <- add_criterion(fit_season_depl, "loo")
fit_seaspooled_depl <- add_criterion(fit_seaspooled_depl, "loo")

loo_compare(fit_season_depl, fit_seaspooled_depl)
pareto_k_table(loo(fit_season_depl))
pareto_k_table(loo(fit_seaspooled_depl))

# Decision: season pooled out 
# statistically indistinguishable by LOO, coefficients essentially unchanged, PPCs equivalent



# Final model: pooled over device type and season ----

priors_q1_depl <- c(
  prior(normal(0, 2), class = b),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_q1_depl <- brm(
  bf(nfeeds ~ role * sx + (1 | nest), zi ~ 1),
  data = df_depl, family = zero_inflated_poisson(),
  prior = priors_q1_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_q1_depl)
prior_summary(fit_q1_depl)
bayes_R2(fit_q1_depl)
rhat(fit_q1_depl); neff_ratio(fit_q1_depl)

pars_q1_depl <- c("b_Intercept", "b_roledeploy", "b_rolepartner", "b_sxf",
                   "b_roledeploy:sxf", "b_rolepartner:sxf")

trace_q1_depl <- mcmc_trace(as.array(fit_q1_depl), pars = pars_q1_depl,
                             np = nuts_params(fit_q1_depl)) +
ggtitle("Parents' response to burden (during deployment): trace")
dens_q1_depl  <- mcmc_dens_overlay(as.array(fit_q1_depl), pars = pars_q1_depl) +
ggtitle("Parents' response to burden (during deployment): density")

combined_q1_depl <- (trace_q1_depl | dens_q1_depl) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_depl_q1_trace_density.png", combined_q1_depl, width = 14, height = 8, dpi = 300, bg = "white")

# Diagnostics
draws_q1_depl <- as_draws_df(fit_q1_depl)
summarise_draws(draws_q1_depl, "rhat", "ess_bulk", "ess_tail") |> dplyr::arrange(dplyr::desc(rhat))
rstan::check_hmc_diagnostics(fit_q1_depl$fit)

# Posterior predictive checks
p1 <- pp_check(fit_q1_depl, type = "dens_overlay", ndraws = 100)
p2 <- pp_check(fit_q1_depl, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_q1_depl, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p4 <- pp_check(fit_q1_depl, type = "bars", ndraws = 100)
p5 <- pp_check(fit_q1_depl, type = "stat_2d", stat = c("mean", "var"))
combined <- (p1 | p2) / (p3 | p4) / p5
combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: final model/deployment",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_q1.png", combined, 
       width = 10, height = 11, dpi = 300)


yrep_q1_depl <- posterior_predict(fit_q1_depl)
disp_rep_q1_depl <- apply(yrep_q1_depl, 1, function(y) var(y) / mean(y))
disp_obs_q1_depl <- var(df_depl$nfeeds) / mean(df_depl$nfeeds)
mean(disp_rep_q1_depl >= disp_obs_q1_depl)   # dispersion Bayesian p-value

# Residuals
resids_q1_depl <- residuals(fit_q1_depl, type = "pearson")[, "Estimate"]
fitted_q1_depl <- fitted(fit_q1_depl)[, "Estimate"]
plot(fitted_q1_depl, resids_q1_depl, xlab = "Fitted", ylab = "Pearson residuals")
abline(h = 0, col = "red")

ranef(fit_q1_depl)$nest

summary(fit_q1_depl)$random


# Estimated marginal means and contrasts

emm_depl <- emmeans(fit_q1_depl, ~ role * sx, type = "response")
emm_depl

contrasts_within_sex_depl <- contrast(emm_depl, method = "revpairwise", by = "sx")
contrasts_within_sex_depl

contrasts_role_depl <- contrast(emm_depl, interaction = c("revpairwise", "revpairwise"))
contrasts_role_depl


# Bayesian posterior % change, by sex

draws_depl <- fit_q1_depl %>%
  epred_draws(
    newdata = expand.grid(
      role = factor(c("control", "deploy", "partner"), levels = c("control", "deploy", "partner")),
      sx   = factor(c("m", "f"), levels = c("m", "f"))
    ),
    re_formula = NA
  )

deploy_effect_depl <- draws_depl %>%
  ungroup() %>%
  filter(role %in% c("control", "deploy")) %>%
  select(sx, role, .draw, .epred) %>%
  pivot_wider(id_cols = c(sx, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (deploy - control) / control * 100)

partner_effect_depl <- draws_depl %>%
  ungroup() %>%
  filter(role %in% c("control", "partner")) %>%
  select(sx, role, .draw, .epred) %>%
  pivot_wider(id_cols = c(sx, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (partner - control) / control * 100)

deploy_summary_depl  <- deploy_effect_depl  %>% group_by(sx) %>% median_qi(pct_change, .width = 0.95)
partner_summary_depl <- partner_effect_depl %>% group_by(sx) %>% median_qi(pct_change, .width = 0.95)

deploy_summary_depl
partner_summary_depl

deploy_effect_depl %>% group_by(sx) %>% summarise(p_reduced = mean(pct_change < 0))

sex_diff_deploy_depl <- deploy_effect_depl %>%
  select(sx, .draw, pct_change) %>%
  pivot_wider(names_from = sx, values_from = pct_change) %>%
  mutate(diff = f - m)

sex_diff_deploy_depl %>% median_qi(diff, .width = 0.95)
mean(sex_diff_deploy_depl$diff > 0)
mean(sex_diff_deploy_depl$diff < 0)

sex_diff_partner_depl <- partner_effect_depl %>%
  select(sx, .draw, pct_change) %>%
  pivot_wider(names_from = sx, values_from = pct_change) %>%
  mutate(diff = f - m)

sex_diff_partner_depl %>% median_qi(diff, .width = 0.95)


# Figs ----

# pane A: observed vs. posterior predictive
pp_draws_depl <- fit_q1_depl %>%
  predicted_draws(
    newdata = expand.grid(
      role = factor(c("control", "deploy", "partner"), levels = c("control", "deploy", "partner")),
      sx   = factor(c("m", "f"), levels = c("m", "f"))
    ),
    re_formula = NA
  )

df_depl_relabel       <- df_depl       %>% mutate(sx = factor(sx, levels = c("m", "f"), labels = c("Male", "Female")))
pp_draws_depl_relabel <- pp_draws_depl %>% mutate(sx = factor(sx, levels = c("m", "f"), labels = c("Male", "Female")))

plot_q1_depl <- ggplot() +
  stat_boxplot(data = pp_draws_depl_relabel, aes(x = role, y = .prediction, fill = sx),
               position = position_dodge(0.75), width = 0.5, alpha = 0.35) +
  geom_boxplot(data = df_depl_relabel, aes(x = role, y = nfeeds, fill = sx),
               position = position_dodge(0.75), width = 0.3) +
  labs(x = "Group", y = "Number of feedings per 48-hour") +
  scale_fill_manual(values = sex_colors_named) +
  scale_x_discrete(labels = c(control = "Control", deploy = "Deploy", partner = "Partner")) +
  theme_minimal(base_size = 13) +
  guides(fill = "none")

ggsave("Plots/Q1a_nfeeds_depl.png", plot_q1_depl, width = 6, height = 4.5, dpi = 600)

# pane B: posterior effect-size plot 
effect_draws_depl <- bind_rows(
  deploy_effect_depl  %>% mutate(effect = "Deploy vs Control"),
  partner_effect_depl %>% mutate(effect = "Partner vs Control")
) %>%
  mutate(
    effect = factor(effect, levels = c("Partner vs Control", "Deploy vs Control")),
    sx = factor(sx, levels = c("m", "f"), labels = c("Male", "Female"))
  )

p_effects_depl <- ggplot(effect_draws_depl, aes(x = pct_change, y = effect, fill = sx)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  stat_halfeye(position = position_dodge(width = 0.6), .width = c(0.66, 0.95),
               point_interval = median_qi, slab_alpha = 0.65, height = 0.6) +
  scale_fill_manual(values = sex_colors_named) +
  labs(x = "Change in feeding rate relative to control (%)", y = NULL, fill = "Sex") +
  theme_minimal(base_size = 15) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

# Combined figure
p_combined_depl <- (plot_q1_depl | p_effects_depl) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 14))

p_combined_depl

ggsave("Plots/Q1_combined_depl.png", p_combined_depl, width = 13, height = 5.5, dpi = 600, bg = "white")


# Partner coordination (during deployment) ------
# bivariate ZIP models with correlated nest-level intercepts,
# zi ~ 1, LKJ(2) prior on the correlation.

df_wide_depl <- df_depl %>%
  select(nest, season, sx, nfeeds, group) %>%
  distinct() %>%
  pivot_wider(names_from = sx, values_from = nfeeds, names_prefix = "nfeeds_") %>%
  filter(!is.na(nfeeds_m), !is.na(nfeeds_f)) %>%
  mutate(seas_nest = paste0(season, "_", nest))

df_wide_depl %>%
  group_by(group) %>%
  summarise(pearson_r = cor(nfeeds_m, nfeeds_f), n = n())

priors_cor_depl <- c(
  prior(normal(0, 2), class = Intercept, resp = nfeedsm),
  prior(normal(0, 2), class = Intercept, resp = nfeedsf),
  prior(normal(-2, 2), class = Intercept, dpar = zi, resp = nfeedsm),
  prior(normal(-2, 2), class = Intercept, dpar = zi, resp = nfeedsf),
  prior(lkj(2), class = cor)
)

# Partner coordination (during deployment) - models

# control group
fit_cor_control_depl <- brm(
  bf(nfeeds_m ~ 1 + (1 |p| nest), zi ~ 1) +
  bf(nfeeds_f ~ 1 + (1 |p| nest), zi ~ 1) +
  set_rescor(FALSE),
  data = df_wide_depl %>% filter(group == "control"),
  family = zero_inflated_poisson(),
  prior = priors_cor_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)


# experimental_group
fit_cor_exp_depl <- update(fit_cor_control_depl,
                            newdata = df_wide_depl %>% filter(group == "experimental"),
                            seed = SEED)

summary(fit_cor_control_depl)
summary(fit_cor_exp_depl)

pars_cor_depl <- c("b_nfeedsm_Intercept", "b_nfeedsf_Intercept",
                    "sd_nest__nfeedsm_Intercept", "sd_nest__nfeedsf_Intercept",
                    "cor_nest__nfeedsm_Intercept__nfeedsf_Intercept")

trace_cor_control_depl <- mcmc_trace(as.array(fit_cor_control_depl), pars = pars_cor_depl,
                                      np = nuts_params(fit_cor_control_depl)) + ggtitle("Control model: trace")
dens_cor_control_depl  <- mcmc_dens_overlay(as.array(fit_cor_control_depl), pars = pars_cor_depl) +
  ggtitle("Control model: density")

trace_cor_exp_depl <- mcmc_trace(as.array(fit_cor_exp_depl), pars = pars_cor_depl,
                                  np = nuts_params(fit_cor_exp_depl)) + ggtitle("Experimental model: trace")
dens_cor_exp_depl  <- mcmc_dens_overlay(as.array(fit_cor_exp_depl), pars = pars_cor_depl) +
  ggtitle("Experimental model: density")

combined_cor_depl <- (trace_cor_control_depl | dens_cor_control_depl) / (trace_cor_exp_depl | dens_cor_exp_depl) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_depl_correlation_trace_density.png", combined_cor_depl, width = 14, height = 14, dpi = 600, bg = "white")

p1 <- pp_check(fit_cor_control_depl, resp = "nfeedsm", type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_cor_control_depl, resp = "nfeedsf", type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_cor_control_depl, resp = "nfeedsm", type = "dens_overlay", ndraws = 100)
p4 <- pp_check(fit_cor_control_depl, resp = "nfeedsf", type = "dens_overlay", ndraws = 100)

combined <- (p1 | p3) / (p2 | p4)
combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: correlation - control",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_q1_cor_ctrl.png", combined, 
       width = 10, height = 11, dpi = 300)

p1 <- pp_check(fit_cor_exp_depl, resp = "nfeedsm", type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_cor_exp_depl, resp = "nfeedsf", type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_cor_exp_depl, resp = "nfeedsm", type = "dens_overlay", ndraws = 100)
p4 <- pp_check(fit_cor_exp_depl, resp = "nfeedsf", type = "dens_overlay", ndraws = 100)

combined <- (p1 | p3) / (p2 | p4)
combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: correlation - experiment",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_q1_cor_exp.png", combined, 
       width = 10, height = 11, dpi = 300)

cor_param <- "cor_nest__nfeedsm_Intercept__nfeedsf_Intercept"
variables(fit_cor_control_depl)  # confirm exact name before relying on cor_param

cor_control_depl <- as_draws_df(fit_cor_control_depl)[[cor_param]]
cor_exp_depl     <- as_draws_df(fit_cor_exp_depl)[[cor_param]]

cor_summary_depl <- bind_rows(
  tibble(group = "control",      cor = cor_control_depl),
  tibble(group = "experimental", cor = cor_exp_depl)
) %>%
  group_by(group) %>%
  median_qi(cor, .width = 0.95)
cor_summary_depl

cor_diff_depl <- tibble(control = cor_control_depl, experimental = cor_exp_depl) %>%
  mutate(diff = experimental - control)
cor_diff_depl %>% median_qi(diff, .width = 0.95)
mean(cor_diff_depl$diff < 0)
mean(cor_exp_depl < 0)
mean(cor_control_depl > 0)

# Plots

p_scatter_depl <- ggplot(df_wide_depl, aes(x = nfeeds_m, y = nfeeds_f, color = group)) +
  geom_jitter(alpha = 0.6, width = 0.10, height = 0.10) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  scale_color_manual(values = group_colors,
                     labels = c(control = "Control", experimental = "Experimental")) +
  labs(x = "Male's number of feedings  per 48-hour", y = "Female's number of feedings  per 48-hour", color = NULL) +
  theme_minimal(base_size = 13)

p_cor_post_depl <- bind_rows(
  tibble(group = "Control",      cor = cor_control_depl),
  tibble(group = "Experimental", cor = cor_exp_depl)
) %>%
  ggplot(aes(x = cor, y = group, fill = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  stat_halfeye(alpha = 0.7, .width = c(0.66, 0.95), point_interval = median_qi) +
  scale_fill_manual(values = group_colors_named, guide = "none") +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Within-pair correlation (bivariate ZIP model)", y = NULL) +
  theme_minimal(base_size = 13)

p_fig2 <- (p_scatter_depl | p_cor_post_depl) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 14))

ggsave("Plots/Fig2_combined_depl.png", p_fig2, width = 11, height = 5, dpi = 600, bg = "white")



# Partners coordination, split by which sex was equipped ---
# (secondary/exploratory, for supplementary)

sex_depl_lookup_depl <- df_depl %>%
  distinct(nest, season, sx, role) %>%
  group_by(nest, season) %>%
  summarise(
    sex_depl = case_when(
      any(role == "deploy" & sx == "m") ~ "male_equipped",
      any(role == "deploy" & sx == "f") ~ "female_equipped",
      TRUE                              ~ "none"
    ),
    .groups = "drop"
  )

df_wide_eq_depl <- df_depl %>%
  select(nest, season, sx, nfeeds, group) %>%
  distinct() %>%
  pivot_wider(names_from = sx, values_from = nfeeds, names_prefix = "nfeeds_") %>%
  filter(!is.na(nfeeds_m), !is.na(nfeeds_f)) %>%
  left_join(sex_depl_lookup_depl, by = c("nest", "season")) %>%
  mutate(sex_depl = factor(sex_depl, levels = c("none", "male_equipped", "female_equipped")))

df_wide_eq_depl %>% count(sex_depl, group)

fit_cor_none_depl <- brm(
  bf(nfeeds_m ~ 1 + (1 |p| nest), zi ~ 1) +
    bf(nfeeds_f ~ 1 + (1 |p| nest), zi ~ 1) +
    set_rescor(FALSE),
  data = df_wide_eq_depl %>% filter(sex_depl == "none"),
  family = zero_inflated_poisson(),
  prior = priors_cor_depl,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

fit_cor_male_eq_depl <- update(fit_cor_none_depl,
                                newdata = df_wide_eq_depl %>% filter(sex_depl == "male_equipped"), seed = SEED)
fit_cor_fem_eq_depl  <- update(fit_cor_none_depl,
                                newdata = df_wide_eq_depl %>% filter(sex_depl == "female_equipped"), seed = SEED)

summary(fit_cor_none_depl)
summary(fit_cor_male_eq_depl)
summary(fit_cor_fem_eq_depl)

cor_draws_depl <- bind_rows(
  tibble(sex_depl = "none",            cor = as_draws_df(fit_cor_none_depl)[[cor_param]]),
  tibble(sex_depl = "male_equipped",   cor = as_draws_df(fit_cor_male_eq_depl)[[cor_param]]),
  tibble(sex_depl = "female_equipped", cor = as_draws_df(fit_cor_fem_eq_depl)[[cor_param]])
)

cor_draws_depl %>% group_by(sex_depl) %>% median_qi(cor, .width = 0.95)

cor_wide_depl <- cor_draws_depl %>%
  group_by(sex_depl) %>%
  mutate(.draw = row_number()) %>%
  pivot_wider(names_from = sex_depl, values_from = cor)

cor_wide_depl %>% mutate(diff = male_equipped - none)            %>% median_qi(diff, .width = 0.95)
cor_wide_depl %>% mutate(diff = female_equipped - none)          %>% median_qi(diff, .width = 0.95)
cor_wide_depl %>% mutate(diff = male_equipped - female_equipped) %>% median_qi(diff, .width = 0.95)

mean(cor_wide_depl$male_equipped   < 0)
mean(cor_wide_depl$female_equipped < 0)
mean(cor_wide_depl$none            < 0)

# Plots: sex-specific 
p_scatter_3grp_depl <- ggplot(df_wide_eq_depl, aes(x = nfeeds_m, y = nfeeds_f, color = sex_depl)) +
  geom_jitter(width = 0.15, height = 0.15, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(values = sexdepl_colors) +
  labs(x = "Male feeds / 48h", y = "Female feeds / 48h", color = NULL) +
  theme_minimal(base_size = 13)

p_cor_post_3grp_depl <- cor_draws_depl %>%
  mutate(sex_depl = factor(sex_depl, levels = c("none", "male_equipped", "female_equipped"),
                            labels = c("Control", "Male equipped", "Female equipped"))) %>%
  ggplot(aes(x = cor, fill = sex_depl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  stat_halfeye(alpha = 0.7, .width = c(0.66, 0.95)) +
  scale_fill_manual(values = sexdepl_colors_named) +
  labs(x = "Nest-level correlation between partners' feeding rates", y = NULL, fill = NULL) +
  theme_minimal(base_size = 13)

p_scatter_3grp_depl
p_cor_post_3grp_depl

ggsave("Plots/fig_partner_scatter_3grp__depl.png", p_scatter_3grp_depl, width = 6, height = 4.5, dpi = 600)
ggsave("Plots/fig_partner_correlation_posterior_3grp_depl.png", p_cor_post_3grp_depl, width = 6, height = 4.5, dpi = 600)
