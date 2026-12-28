# ============================================================
# Study: "Limited capacity for parental compensation under
# experimental handicap in a small pelagic seabird, the Little Auk"
#
# Script 2 of 3 — POST-REMOVAL ANALYSIS + TEMPORAL CONTRAST/CARRY-OVER
# Question 2: Do any effects of the burden persist after it is removed?
# (i.e. what is the feeding effort in respect to control, 
 # and does the magnitude of any carry-over relate to each bird's own behaviour during deployment?
#

# Basics ----
library(tidyverse)
library(brms)
library(tidybayes)
library(bayesplot)
library(patchwork)
library(emmeans)
library(loo)
library(posterior)

prop_zero <- function(x) mean(x == 0)

options(mc.cores = parallel::detectCores())
CHAINS  <- 4
ITER    <- 4000
WARMUP  <- 1000
ADAPT_D <- 0.999
SEED    <- 2026
MAX_TREEDEPTH <- 15

theme_set(theme_minimal(base_size = 12))

# Shared color palette (identical to Script 1) ---
sex_colors        <- c(m = "steelblue", f = "brown")
sex_colors_named  <- c(Male = "steelblue", Female = "brown")
role_colors        <- c(control = "grey50", deploy = "tomato", partner = "darkorange")
role_colors_named  <- c(Control = "grey50", Deploy = "tomato", Partner = "darkorange")
group_colors        <- c(control = "grey50", experimental = "tomato")
group_colors_named  <- c(Control = "grey50", Experimental = "tomato")
sexdepl_colors       <- c(none = "grey50", male_equipped = "steelblue", female_equipped = "brown")
sexdepl_colors_named <- c(Control = "grey50", `Male equipped` = "steelblue", `Female equipped` = "brown")

# Data prep -----
df <- readRDS("C:/Users/kasia/Dropbox/Working files/Projects/Partners_response/Data/nfeeds_chr2_df.rds")
df <- df %>% filter(season != "2020")

df <- df %>%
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

nrow(df)                       # 206
df %>% count(role)             # control 80, deploy 63, partner 63
df %>% distinct(season) %>% nrow()   # 4
df %>% count(season)


# Error distribution
# Poisson vs zero-inflated Poisson

df %>%
  group_by(role) %>%
  summarise(mean = mean(nfeeds), var = var(nfeeds), prop_zero = mean(nfeeds == 0), n = n()) %>%
  mutate(pois_exp = exp(-mean), ratio = mean / var)

fit_poisson <- brm(
  nfeeds ~ role * sx + (1 | nest),
  data = df, family = poisson(),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

# Overdispersion check
yrep <- posterior_predict(fit_poisson)
disp_rep <- apply(yrep, 1, function(y) var(y) / mean(y))
disp_obs <- var(df$nfeeds) / mean(df$nfeeds)
hist(disp_rep, breaks = 40); abline(v = disp_obs, col = "red", lwd = 2)
mean(disp_rep >= disp_obs)   # Bayesian p-value (~0.48 on the corrected data)

p1 <- pp_check(fit_poisson, type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_poisson, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)

combined <- p1 + p2 + plot_layout(ncol = 2) +
  theme(plot.tag = element_text(size = 14, face = "bold"))
ggsave("Plots/pp1_postremoval.png", combined, width = 10, height = 5, dpi = 600)

# Zero-inflated Poisson, zi ~ role
priors_zip <- c(
  prior(normal(0, 2), class = b, dpar = zi),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_zip <- brm(
  bf(nfeeds ~ role * sx + (1 | nest), zi ~ role),
  data = df, family = zero_inflated_poisson(),
  prior = priors_zip,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

rhat(fit_zip); neff_ratio(fit_zip)
np <- nuts_params(fit_zip)
sum(np$Value[np$Parameter == "divergent__"])
mcmc_pairs(as.array(fit_zip), pars = c("b_zi_Intercept", "b_zi_roledeploy", "b_zi_rolepartner"), np = np)
summary(fit_zip)   # zi_roledeploy / zi_rolepartner both far from credible -- zi ~ role not needed

# Poisson vs ZIP comparison 
fam_fits <- list(poisson = fit_poisson, zip = fit_zip) %>% map(add_criterion, criterion = "loo")
loo_compare(fam_fits[["poisson"]], fam_fits[["zip"]])   # elpd_diff ~ -12, se ~ 7.6 for poisson

pareto_k_table(loo(fam_fits[["poisson"]]))
pareto_k_table(loo(fam_fits[["zip"]]))

pp_check(fit_zip, type = "dens_overlay", ndraws = 100)
pp_check(fit_zip, type = "stat", stat = "prop_zero", ndraws = 1000)
pp_check(fit_zip, type = "bars", ndraws = 100)
pp_check(fit_zip, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)

yrep <- posterior_predict(fit_zip)
disp_rep <- apply(yrep, 1, function(y) var(y) / mean(y))
mean(disp_rep >= disp_obs)   # ~0.68

# Decision: ZIP retained (favoured by LOO; direction consistent even though
# the elpd_diff/SE ratio here is closer to ~1.6 than a strict >2 threshold)

# Zero-inflation structure: zi ~ role vs zi ~ 1

priors_zip_simple <- c(
  prior(normal(0, 2), class = b),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_zip_zi1 <- brm(
  bf(nfeeds ~ role * sx + (1 | nest), zi ~ 1),
  data = df, family = zero_inflated_poisson(),
  prior = priors_zip_simple,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_zip_zi1)
rhat(fit_zip_zi1)

fit_zip_zi1 <- add_criterion(fit_zip_zi1, "loo")
fit_zip     <- add_criterion(fit_zip, "loo")

loo_compare(fit_zip, fit_zip_zi1)   # elpd_diff ~ -1.6, se ~ 0.7 -- not credibly better
pareto_k_table(loo(fit_zip_zi1))

# Decision: zi ~ 1 retained (simpler model not credibly outperformed;
# consistent with the during-deployment analysis)

# Pooling over device  (post-removal)

df_exp <- df %>% filter(group == "experimental")
df_exp %>% count(device_type)

df_exp %>%
  group_by(role) %>%
  summarise(mean = mean(nfeeds), var = var(nfeeds), prop_zero = mean(nfeeds == 0), n = n())

df %>% distinct(season) %>% nrow()
df %>% count(season)

priors_pois_exp <- c(
  prior(normal(0, 0.5), class = sd, group = season),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_device <- brm(
  bf(nfeeds ~ role + sx + device_type + (1 | nest) + (1 | season), zi ~ 1),
  data = df_exp, family = zero_inflated_poisson(),
  prior = priors_pois_exp,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

fit_devpooled <- brm(
  bf(nfeeds ~ role + sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df_exp, family = zero_inflated_poisson(),
  prior = priors_pois_exp,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_device)     # device_typeacc = -0.16 [-0.33, -0.00] -- credible, CI edge
summary(fit_devpooled)

rhat(fit_device);    neff_ratio(fit_device)
rhat(fit_devpooled); neff_ratio(fit_devpooled)
sum(nuts_params(fit_device)$Value[nuts_params(fit_device)$Parameter == "divergent__"])
sum(nuts_params(fit_devpooled)$Value[nuts_params(fit_devpooled)$Parameter == "divergent__"])

# Trace / density plots 
pars_device  <- c("b_Intercept", "b_rolepartner", "b_sxf", "b_device_typeacc")
pars_devpool <- c("b_Intercept", "b_rolepartner", "b_sxf")

trace_device <- mcmc_trace(as.array(fit_device), pars = pars_device,
                                np = nuts_params(fit_device)) + ggtitle("Device-type model: trace")
dens_device  <- mcmc_dens_overlay(as.array(fit_device), pars = pars_device) +
  ggtitle("Device-type model: density")

trace_devpool <- mcmc_trace(as.array(fit_devpooled), pars = pars_devpool,
                                 np = nuts_params(fit_devpooled)) + ggtitle("Device-pooled model: trace")
dens_devpool  <- mcmc_dens_overlay(as.array(fit_devpooled), pars = pars_devpool) +
  ggtitle("Device-pooled model: density")

combined_device <- (trace_device | dens_device) / (trace_devpool | dens_devpool) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_device_pooled_trace_density.png", combined_device,
       width = 14, height = 14, dpi = 600, bg = "white")

# PPC battery 
p1 <- pp_check(fit_device,    type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_devpooled, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_device,    type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p4 <- pp_check(fit_devpooled, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p5 <- pp_check(fit_device,    type = "dens_overlay", ndraws = 100)
p6 <- pp_check(fit_devpooled, type = "dens_overlay", ndraws = 100)

combined <- (p1 | p3 | p5) /  (p2 | p4 | p6) 

combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: device models",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )
ggsave("Plots/Supplementary_ppcheck_deploy_postremoval.png", combined, 
       width = 10, height = 12, dpi = 600)



fit_device    <- add_criterion(fit_device, "loo")
fit_devpooled <- add_criterion(fit_devpooled, "loo")

loo_compare(fit_device, fit_devpooled)   # elpd_diff ~ -0.4, se ~ 2.0 -- inconclusive
pareto_k_table(loo(fit_device))
pareto_k_table(loo(fit_devpooled))

# Decision: device_type is quite informative  (device_typeacc credible, though
# its CI upper bound sits right at zero) but must NOT be added as a
# main-effect covariate alongside role in the full model (see also below)
# LOO comparison here is inconclusive. 

# Pooling over seasons

priors_pois2 <- c(
  prior(normal(0, 0.5), class = sd, group = season),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_season <- brm(
  bf(nfeeds ~ role + sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df, family = zero_inflated_poisson(),
  prior = priors_pois2,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

pairs(fit_season, variable = c("sd_season__Intercept", "sd_nest__Intercept"),
      np = nuts_params(fit_season))

summary(fit_season)   # roledeploy = -0.06 [-0.20, 0.08] -- not credible
rhat(fit_season); neff_ratio(fit_season)
sum(nuts_params(fit_season)$Value[nuts_params(fit_season)$Parameter == "divergent__"])

fit_seaspooled <- brm(
  bf(nfeeds ~ role + sx + (1 | nest), zi ~ 1),
  data = df, family = zero_inflated_poisson(),
  prior = c(prior(normal(-2, 2), class = Intercept, dpar = zi)),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_seaspooled)   # roledeploy = -0.11 [-0.23, 0.01] -- borderline, CI edge;
                          # NOT cleanly credible either, but the upper bound sits
                          # closer to zero than in fit_season (-0.20, 0.08) --
                          # pooling season still risks over-crediting the role
                          # effect relative to the season-adjusted model
rhat(fit_seaspooled); neff_ratio(fit_seaspooled)

# Trace/density plots (Supplementaries)

pars_season <- c("b_Intercept", "b_roledeploy", "b_rolepartner", "b_sxf")

trace_season <- mcmc_trace(as.array(fit_season), pars = pars_season,
                                np = nuts_params(fit_season)) + ggtitle("Season model: trace")
dens_season  <- mcmc_dens_overlay(as.array(fit_season), pars = pars_season) +
  ggtitle("Season model: density")

trace_seaspooled <- mcmc_trace(as.array(fit_seaspooled), pars = pars_season,
                                    np = nuts_params(fit_seaspooled)) + ggtitle("Pooled model: trace")
dens_seaspooled  <- mcmc_dens_overlay(as.array(fit_seaspooled), pars = pars_season) +
  ggtitle("Pooled model: density")

combined_season <- (trace_season | dens_season) / (trace_seaspooled | dens_seaspooled) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplementary_season_pooled_trace_density.png", combined_season,
       width = 14, height = 14, dpi = 300, bg = "white")

# PPC - battery 
p1 <- pp_check(fit_season,     type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_seaspooled, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_season,     type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p4 <- pp_check(fit_seaspooled, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p5 <- pp_check(fit_season,     type = "dens_overlay", ndraws = 100)
p6 <- pp_check(fit_seaspooled, type = "dens_overlay", ndraws = 100)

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

ggsave("Plots/Supplementary_ppcheck_seas.png", combined, 
       width = 10, height = 12, dpi = 600)


fit_season     <- add_criterion(fit_season, "loo")
fit_seaspooled <- add_criterion(fit_seaspooled, "loo")

loo_compare(fit_season, fit_seaspooled)   # elpd_diff ~ -9.7, se ~ 4.1 -- decisive,
                                          # season model clearly favoured
pareto_k_table(loo(fit_season))
pareto_k_table(loo(fit_seaspooled))

# Decision: KEEP season. LOO decisively favours the season model, and
# pooling season shifts roledeploy's CI meaningfully closer to excluding
# zero than the season-adjusted estimate supports -- season is retained
# in the final post-removal model below.


# Final model (post-removal) -----

# nfeeds ~ role * sx + (1 | nest) + (1 | season), zi ~ 1
# device_type is deliberately EXCLUDED (perfect collinearity with role).
# season is included
  
df %>% count(role, season)   # confirm role is NOT confounded with season

priors_post_final <- c(
  prior(normal(0, 2), class = b),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_post_final <- brm(
  bf(nfeeds ~ role * sx + (1 | nest) + (1 | season), zi ~ 1),
  data = df, family = zero_inflated_poisson(),
  prior = priors_post_final,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_post_final)

prior_summary(fit_post_final)
bayes_R2(fit_post_final)   
rhat(fit_post_final); neff_ratio(fit_post_final)
rstan::check_hmc_diagnostics(fit_post_final$fit)   

pars_post_final <- c("b_Intercept", "b_roledeploy", "b_rolepartner", "b_sxf",
                      "b_roledeploy:sxf", "b_rolepartner:sxf")

trace_post_final <- mcmc_trace(as.array(fit_post_final), pars = pars_post_final,
                                np = nuts_params(fit_post_final)) +
  ggtitle("Post-removal final model: trace")
dens_post_final  <- mcmc_dens_overlay(as.array(fit_post_final), pars = pars_post_final) +
  ggtitle("Post-removal final model: density")

combined_post_final <- (trace_post_final | dens_post_final) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Figure_S_postremoval_final_trace_density.png", combined_post_final,
       width = 14, height = 8, dpi = 300, bg = "white")

# Full PPC battery 
p1 <- pp_check(fit_post_final, type = "dens_overlay", ndraws = 100)
p2 <- pp_check(fit_post_final, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_post_final, type = "bars", ndraws = 100)
p4 <- pp_check(fit_post_final, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p5 <- pp_check(fit_post_final, type = "stat_2d", stat = c("mean", "var"))

combined <- (p1 | p2) / (p3 | p4) / p5
combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: final model/post-removal",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_ppcheck_seas_post_remova.png", combined, 
       width = 10, height = 11, dpi = 600)


yrep_post_final <- posterior_predict(fit_post_final)
disp_rep_post_final <- apply(yrep_post_final, 1, function(y) var(y) / mean(y))
disp_obs_post_final <- var(df$nfeeds) / mean(df$nfeeds)
mean(disp_rep_post_final >= disp_obs_post_final)   # ~0.84


# Estimated marginal means, contrasts, and posterior % change -----

emm <- emmeans(fit_post_final, ~ role * sx, type = "response")
emm
# control-m 8.64, deploy-m 7.58, partner-m 8.00,
# control-f 7.91, deploy-f 8.07, partner-f 8.37 (HPD intervals overlap heavily)

contrasts_within_sex <- contrast(emm, method = "revpairwise", by = "sx")
contrasts_within_sex   # no ratio's HPD excludes 1

contrasts_role <- contrast(emm, interaction = c("revpairwise", "revpairwise"))
contrasts_role   # role x sex interaction contrasts also not credible

draws <- fit_post_final %>%
  epred_draws(
    newdata = expand.grid(
      role = factor(c("control", "deploy", "partner"), levels = c("control", "deploy", "partner")),
      sx   = factor(c("m", "f"), levels = c("m", "f"))
    ),
    re_formula = NA
  )

deploy_effect <- draws %>%
  ungroup() %>%
  filter(role %in% c("control", "deploy")) %>%
  select(sx, role, .draw, .epred) %>%
  pivot_wider(id_cols = c(sx, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (deploy - control) / control * 100)

partner_effect <- draws %>%
  ungroup() %>%
  filter(role %in% c("control", "partner")) %>%
  select(sx, role, .draw, .epred) %>%
  pivot_wider(id_cols = c(sx, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (partner - control) / control * 100)

deploy_summary  <- deploy_effect  %>% group_by(sx) %>% median_qi(pct_change, .width = 0.95)
partner_summary <- partner_effect %>% group_by(sx) %>% median_qi(pct_change, .width = 0.95)
deploy_summary
# m: -11.9% [-25.7, 4.68]; f: +2.12% [-15.5, 23.3]
partner_summary
# m: -7.24% [-23.0, 11.7]; f: +6.14% [-10.8, 26.2]

deploy_effect %>% group_by(sx) %>% summarise(p_reduced = mean(pct_change < 0))
# m: 0.926, f: 0.412 -- suggestive in males, well short of 95% credibility

sex_diff_in_deploy_effect <- deploy_effect %>%
  select(sx, .draw, pct_change) %>%
  pivot_wider(names_from = sx, values_from = pct_change) %>%
  mutate(diff = f - m)
sex_diff_in_deploy_effect %>% median_qi(diff, .width = 0.95)   # 13.9 [-9.21, 38.1]
mean(sex_diff_in_deploy_effect$diff > 0)   # P(deploy effect less negative in females) = 0.881
mean(sex_diff_in_deploy_effect$diff < 0)

sex_diff_in_partner_effect <- partner_effect %>%
  select(sx, .draw, pct_change) %>%
  pivot_wider(names_from = sx, values_from = pct_change) %>%
  mutate(diff = f - m)
sex_diff_in_partner_effect %>% median_qi(diff, .width = 0.95)   # 13.5 [-10.3, 37.2]


# Plots -----

pp_draws <- fit_post_final %>%
  predicted_draws(
    newdata = expand.grid(
      role = factor(c("control", "deploy", "partner"), levels = c("control", "deploy", "partner")),
      sx   = factor(c("m", "f"), levels = c("m", "f"))
    ),
    re_formula = NA
  )

df_relabel       <- df %>% mutate(sx = factor(sx, levels = c("m", "f"), labels = c("Male", "Female")))
pp_draws_relabel <- pp_draws %>% mutate(sx = factor(sx, levels = c("m", "f"), labels = c("Male", "Female")))





p_ppcheck <- ggplot() +
  stat_boxplot(data = pp_draws_relabel, aes(x = role, y = .prediction, fill = sx),
               position = position_dodge(0.75), width = 0.5, alpha = 0.35) +
  geom_boxplot(data = df_relabel, aes(x = role, y = nfeeds, fill = sx),
               position = position_dodge(0.75), width = 0.3) +
  labs(x = "Parental role", y = "Number of feedings per 48-hour") +
  scale_fill_manual(values = sex_colors_named) +
  scale_x_discrete(labels = c(control = "Control", deploy = "Deployed", partner = "Partner")) +
  theme_minimal(base_size = 13) +
  guides(fill = "none")


p_effects <- ggplot(effect_draws, aes(x = pct_change, y = effect, fill = sx)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  stat_halfeye(position = position_dodge(width = 0.6), .width = c(0.66, 0.95),
               point_interval = median_qi, slab_alpha = 0.65, height = 0.6) +
  scale_fill_manual(values = sex_colors_named) +
  scale_y_discrete(labels = c("Deploy vs Control"  = "Deployed vs control",
                              "Partner vs Control" = "Partner vs control")) +
  labs(x = "Change in feeding rate relative to control (%)", y = NULL, fill = "Sex") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank())

p_combined_h <- (p_ppcheck | p_effects) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 16))

ggsave("Plots/Q2_combined_postremoval.png", p_combined_h,
       width = 13, height = 5.5, dpi = 600, bg = "white")




# Partner coordination  (post-removal) ----
# Bivariate ZIP models with correlated nest-level intercepts,
# zi ~ 1, LKJ(2) prior on the correlation.

priors_cor <- c(
  prior(normal(0, 2), class = Intercept, resp = nfeedsm),
  prior(normal(0, 2), class = Intercept, resp = nfeedsf),
  prior(normal(-2, 2), class = Intercept, dpar = zi, resp = nfeedsm),
  prior(normal(-2, 2), class = Intercept, dpar = zi, resp = nfeedsf),
  prior(lkj(2), class = cor)
)

# Reshape data
df_wide <- df %>%
  select(nest, season, sx, nfeeds, group) %>%
  distinct() %>%
  pivot_wider(names_from = sx, values_from = nfeeds, names_prefix = "nfeeds_") %>%
  filter(!is.na(nfeeds_m), !is.na(nfeeds_f)) %>%
  mutate(seas_nest = paste0(season, "_", nest))

df_wide %>% count(seas_nest) %>% filter(n > 1)   # sanity check: expect 0 rows

# Control - fit
fit_cor_control <- brm(
  bf(nfeeds_m ~ 1 + (1 |p| nest), zi ~ 1) +
    bf(nfeeds_f ~ 1 + (1 |p| nest), zi ~ 1) +
    set_rescor(FALSE),
  data = df_wide %>% filter(group == "control"),
  family = zero_inflated_poisson(),
  prior = priors_cor,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

# Experimental - fit
fit_cor_experimental <- update(fit_cor_control, newdata = df_wide %>% filter(group == "experimental"), seed = SEED)

# Trace/density plots
pars_cor <- c("b_nfeedsm_Intercept", "b_nfeedsf_Intercept",
                   "sd_nest__nfeedsm_Intercept", "sd_nest__nfeedsf_Intercept",
                   "cor_nest__nfeedsm_Intercept__nfeedsf_Intercept")

pars_exp <- c("b_nfeedsm_Intercept", "b_nfeedsf_Intercept",
              "sd_nest__nfeedsm_Intercept", "sd_nest__nfeedsf_Intercept",
              "cor_nest__nfeedsm_Intercept__nfeedsf_Intercept")
trace_cor_control <- mcmc_trace(as.array(fit_cor_control), pars = pars_cor,
                                     np = nuts_params(fit_cor_control)) + ggtitle("Control model: trace")
dens_cor_control  <- mcmc_dens_overlay(as.array(fit_cor_control), pars = pars_cor) +
  ggtitle("Control model: density")
trace_cor_exp <- mcmc_trace(as.array(fit_cor_experimental), pars = pars_cor,
                                 np = nuts_params(fit_cor_experimental)) + ggtitle("Experimental model: trace")
dens_cor_exp  <- mcmc_dens_overlay(as.array(fit_cor_experimental), pars = pars_cor) +
  ggtitle("Experimental model: density")

combined_cor_depl <- (trace_cor_control | dens_cor_control) / (trace_cor_exp| dens_cor_exp) +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")

ggsave("Plots/Supplemetary_postremoval_correlation_trace_density.png", combined_cor_depl, width = 14, height = 14, dpi = 300, bg = "white")

p1 <- pp_check(fit_cor_control, resp = "nfeedsm", type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_cor_control, resp = "nfeedsf", type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_cor_control, resp = "nfeedsm", type = "dens_overlay", ndraws = 100)
p4 <- pp_check(fit_cor_control, resp = "nfeedsf", type = "dens_overlay", ndraws = 100)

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

ggsave("Plots/Supplementary_ppcheck_q2_cor_ctrl.png", combined, 
       width = 10, height = 11, dpi = 600)

p1 <- pp_check(fit_cor_experimental, resp = "nfeedsm", type = "stat", stat = "prop_zero", ndraws = 1000)
p2 <- pp_check(fit_cor_experimental, resp = "nfeedsf", type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_cor_experimental, resp = "nfeedsm", type = "dens_overlay", ndraws = 100)
p4 <- pp_check(fit_cor_experimental, resp = "nfeedsf", type = "dens_overlay", ndraws = 100)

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

ggsave("Plots/Supplementary_ppcheck_q2_cor_exp.png", combined, 
       width = 10, height = 11, dpi = 600)


summary(fit_cor_control)
summary(fit_cor_experimental)

variables(fit_cor_control)
cor_param <- "cor_nest__nfeedsm_Intercept__nfeedsf_Intercept"

cor_draws_pooled <- bind_rows(
  tibble(group = "control",      cor = as_draws_df(fit_cor_control)[[cor_param]]),
  tibble(group = "experimental", cor = as_draws_df(fit_cor_experimental)[[cor_param]])
)

cor_draws_pooled %>% group_by(group) %>% median_qi(cor, .width = 0.95)

cor_wide_pooled <- cor_draws_pooled %>%
  group_by(group) %>% mutate(.draw = row_number()) %>%
  pivot_wider(names_from = group, values_from = cor)

cor_wide_pooled %>% mutate(diff = experimental - control) %>% median_qi(diff, .width = 0.95)
mean(cor_wide_pooled$control      < 0)
mean(cor_wide_pooled$experimental < 0)



p_scatter_pooled <- ggplot(df_wide, aes(x = nfeeds_m, y = nfeeds_f, color = group)) +
  geom_jitter(alpha = 0.6, width = 0.10, height = 0.10) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
  scale_color_manual(values = group_colors,
                     labels = c(control = "Control", experimental = "Experimental")) +
  labs(x = "Male's number of feedings per 48-hour", y = "Female's number of feedings per 48-hour", color = NULL) +
  theme_minimal(base_size = 13)

p_cor_post_pooled <- cor_draws_pooled %>%
  mutate(group = factor(group, levels = c("control", "experimental"),
                        labels = c("Control", "Experimental"))) %>%
  ggplot(aes(x = cor, y = group, fill = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  stat_halfeye(alpha = 0.7, .width = c(0.66, 0.95), point_interval = median_qi) +
  scale_fill_manual(values = group_colors_named, guide = "none") +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Within-pair correlation (bivariate ZIP model)", y = NULL) +
  theme_minimal(base_size = 13)

p_fig4 <- (p_scatter_pooled | p_cor_post_pooled) +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 14))

ggsave("Plots/Fig4_combined_postremoval.png", p_fig4, width = 11, height = 5, dpi = 600, bg = "white")


# Sex-specific: which sex was equipped (secondary/exploratory) ---
sex_depl_lookup <- df %>%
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

df_wide_eq <- df %>%
  select(nest, season, sx, nfeeds, group) %>%
  distinct() %>%
  pivot_wider(names_from = sx, values_from = nfeeds, names_prefix = "nfeeds_") %>%
  filter(!is.na(nfeeds_m), !is.na(nfeeds_f)) %>%
  left_join(sex_depl_lookup, by = c("nest", "season")) %>%
  mutate(sex_depl = factor(sex_depl, levels = c("none", "male_equipped", "female_equipped")))

df_wide_eq %>% count(sex_depl, group)   # none/control 40, male_equipped 35, female_equipped 28

fit_cor_none <- brm(
  bf(nfeeds_m ~ 1 + (1 |p| nest), zi ~ 1) +
    bf(nfeeds_f ~ 1 + (1 |p| nest), zi ~ 1) +
    set_rescor(FALSE),
  data = df_wide_eq %>% filter(sex_depl == "none"),
  family = zero_inflated_poisson(),
  prior = priors_cor,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

fit_cor_male_eq <- update(fit_cor_none, newdata = df_wide_eq %>% filter(sex_depl == "male_equipped"), seed = SEED)
fit_cor_fem_eq  <- update(fit_cor_none, newdata = df_wide_eq %>% filter(sex_depl == "female_equipped"), seed = SEED)

summary(fit_cor_none)
summary(fit_cor_male_eq)
summary(fit_cor_fem_eq)

cor_draws <- bind_rows(
  tibble(sex_depl = "none",            cor = as_draws_df(fit_cor_none)[[cor_param]]),
  tibble(sex_depl = "male_equipped",   cor = as_draws_df(fit_cor_male_eq)[[cor_param]]),
  tibble(sex_depl = "female_equipped", cor = as_draws_df(fit_cor_fem_eq)[[cor_param]])
)

cor_draws %>% group_by(sex_depl) %>% median_qi(cor, .width = 0.95)
# none: -0.039 [-0.821, 0.801]; male_equipped: -0.138 [-0.820, 0.704];
# female_equipped: 0.037 [-0.797, 0.814] -- again all span nearly [-1, 1]

cor_wide <- cor_draws %>%
  group_by(sex_depl) %>% mutate(.draw = row_number()) %>%
  pivot_wider(names_from = sex_depl, values_from = cor)

cor_wide %>% mutate(diff = male_equipped - none)            %>% median_qi(diff, .width = 0.95)
cor_wide %>% mutate(diff = female_equipped - none)          %>% median_qi(diff, .width = 0.95)
cor_wide %>% mutate(diff = male_equipped - female_equipped) %>% median_qi(diff, .width = 0.95)

mean(cor_wide$male_equipped   < 0)
mean(cor_wide$female_equipped < 0)
mean(cor_wide$none            < 0)

p_scatter_3grp <- ggplot(df_wide_eq, aes(x = nfeeds_m, y = nfeeds_f, color = sex_depl)) +
  geom_jitter(alpha = 0.6, height = 0.1, width = 0.1) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(values = sexdepl_colors) +
  labs(x = "Male feeds / 48h", y = "Female feeds / 48h", color = NULL) +
  theme_minimal(base_size = 13)

p_cor_post_3grp <- cor_draws %>%
  mutate(sex_depl = factor(sex_depl, levels = c("none", "male_equipped", "female_equipped"),
                            labels = c("Control", "Male equipped", "Female equipped"))) %>%
  ggplot(aes(x = cor, fill = sex_depl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  stat_halfeye(alpha = 0.7, .width = c(0.66, 0.95)) +
  scale_fill_manual(values = sexdepl_colors_named) +
  labs(x = "Nest-level correlation between partners' feeding rates", y = NULL, fill = NULL) +
  theme_minimal(base_size = 13)

p_scatter_3grp
p_cor_post_3grp

ggsave("Plots/Figure_S_partner_coordination_3grp.png", p_cor_post_3grp,
       width = 8, height = 5, dpi = 300, bg = "white")

# Decision: post-removal partner-coordination correlations are
# uninformative at this sample size in every grouping tested (pooled
# and sex-stratified) -- every 95% interval spans nearly [-1, 1]. This
# does NOT support a claim of coordination persisting, weakening, or
# reversing after logger removal; the honest conclusion is "not
# resolvable with the available N," not "no effect."


# Combine the two periods (during/post-removal) ----
df_combined_raw <- readRDS("C:/Users/kasia/Dropbox/Working files/Projects/Partners_response/Data/nfeeds_chr12_df.rds")

df_combined <- df_combined_raw %>%
  distinct() 

df_combined <- df_combined %>%
  rename(period = session, role = partner_device_stat) %>%
  mutate(
    bird_id = paste0(season, "_", sx, "_", nest),
    season  = factor(season),
    sx      = factor(sx, levels = c("m", "f")),
    nest    = factor(nest),
    role    = factor(role, levels = c("control", "deploy", "partner")),
    period  = factor(period, levels = c("chick rearing1", "chick rearing2")),
    nfeeds  = as.integer(nfeeds)
  )

nrow(df_combined)
df_combined %>% count(period)
df_combined %>% count(period, season, nest, sx) %>% filter(n > 1)   # expect 0 rows

df_during <- df_combined %>% filter(period == "chick rearing1")
df_after  <- df_combined %>% filter(period == "chick rearing2")

# Sanity checks before any paired analysis 
# Role consistency: does each bird carry the same role in both periods?
role_check <- df_during %>% distinct(bird_id, role_during = role) %>%
  inner_join(df_after %>% distinct(bird_id, role_after = role), by = "bird_id") %>%
  filter(role_during != role_after)
role_check   # should be 0 rows

# How many birds actually appear in both periods?
n_distinct(df_during$bird_id)
n_distinct(df_after$bird_id)
n_distinct(intersect(df_during$bird_id, df_after$bird_id))


# Joint temporal model ----
# does the deployment effect's magnitude differ between periods? 
# (formal test, superseding informal comparison of the two separately fitted models above)

priors_carryover <- c(
  prior(normal(0, 2), class = b),
  prior(normal(-2, 2), class = Intercept, dpar = zi)
)

fit_carryover <- brm(
  bf(nfeeds ~ role * sx * period + (1 | nest), zi ~ 1),
  data = df_combined, family = zero_inflated_poisson(),
  prior = priors_carryover,
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = 0.9999, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_carryover)

# PPC battery 
p1 <- pp_check(fit_carryover, type = "dens_overlay", ndraws = 100)
p2 <- pp_check(fit_carryover, type = "stat", stat = "prop_zero", ndraws = 1000)
p3 <- pp_check(fit_carryover, type = "stat_grouped", stat = "prop_zero", group = "role", ndraws = 1000)
p4 <- pp_check(fit_carryover, type = "stat_grouped", stat = "prop_zero", group = "period", ndraws = 1000)
p5 <- pp_check(fit_carryover, type = "bars", ndraws = 100)
p6 <- pp_check(fit_carryover, type = "stat_2d", stat = c("mean", "var"))

combined <- (p1 | p2 | p3) / (p4 | p5 | p6)
combined <- combined +
  plot_annotation(
    title = "Posterior predictive checks: carry-over",
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 13, face = "bold", hjust = 0.5)
  )

ggsave("Plots/Supplementary_pp_carryover.png", combined, 
       width = 10, height = 11, dpi = 600)

yrep_carryover <- posterior_predict(fit_carryover)
disp_rep_carryover <- apply(yrep_carryover, 1, function(y) var(y) / mean(y))
disp_obs_carryover <- var(df_combined$nfeeds) / mean(df_combined$nfeeds)
mean(disp_rep_carryover >= disp_obs_carryover)   # ~0.90

rhat(fit_carryover); neff_ratio(fit_carryover)
rstan::check_hmc_diagnostics(fit_carryover$fit)   # 0 divergences, 0 max-treedepth, E-BFMI OK

# EMM/contrasts
emm_period <- emmeans(fit_carryover, ~ role * period, type = "response")
contrast(emm_period, method = "revpairwise", by = "period")
# during: deploy/control = 0.569 [0.477, 0.664] credible;
#         partner/control = 1.083 [0.946, 1.224] not credible;
#         partner/deploy  = 1.902 [1.595, 2.239] credible
# after:  none of the three ratios credible

contrast(emm_period, interaction = c("revpairwise", "revpairwise"))
# deploy/control ratio-of-ratios (after/during) = 1.594 [1.271, 1.906] credible:
#   deploy suppression is credibly weaker after removal than during
# partner/deploy ratio-of-ratios = 0.552 [0.438, 0.671] credible
# partner/control ratio-of-ratios = 0.879 [0.732, 1.036] not credible

# Posterior % change, averaged over sex, by period 
draws_period <- fit_carryover %>%
  epred_draws(newdata = expand.grid(
    role   = factor(c("control", "deploy", "partner"), levels = c("control", "deploy", "partner")),
    sx     = factor(c("m", "f"), levels = c("m", "f")),
    period = factor(c("chick rearing1", "chick rearing2"), levels = c("chick rearing1", "chick rearing2"))
  ), re_formula = NA) %>%
  mutate(period = factor(period, levels = c("chick rearing1", "chick rearing2"),
                          labels = c("during", "after")))   

role_effect <- draws_period %>%
  ungroup() %>%
  group_by(role, period, .draw) %>%
  summarise(.epred = mean(.epred), .groups = "drop")

deploy_effect_period <- role_effect %>%
  filter(role %in% c("control", "deploy")) %>%
  pivot_wider(id_cols = c(period, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (deploy - control) / control * 100)

partner_effect_period <- role_effect %>%
  filter(role %in% c("control", "partner")) %>%
  pivot_wider(id_cols = c(period, .draw), names_from = role, values_from = .epred) %>%
  mutate(pct_change = (partner - control) / control * 100)

deploy_summary_period  <- deploy_effect_period  %>% group_by(period) %>% median_qi(pct_change, .width = 0.95)
partner_summary_period <- partner_effect_period %>% group_by(period) %>% median_qi(pct_change, .width = 0.95)
deploy_summary_period
# during: -43.0% [-51.7, -32.9]; after: -9.27% [-19.5, 2.33]
partner_summary_period
# during: +8.27% [-5.06, 23.0]; after: -4.92% [-15.6, 6.87]

# Formal shift tests
partner_shift <- partner_effect_period %>%
  select(period, .draw, pct_change) %>%
  pivot_wider(names_from = period, values_from = pct_change) %>%
  mutate(diff = after - during)   # negative = partner pulled back after removal
partner_shift_summary <- partner_shift %>% median_qi(diff, .width = 0.95)
partner_shift_summary   # -13.2 [-31.1, 4.41] -- NOT credible
partner_shift_p <- mean(partner_shift$diff < 0)   # 0.9305: suggestive, not credible at 95%

deploy_shift <- deploy_effect_period %>%
  select(period, .draw, pct_change) %>%
  pivot_wider(names_from = period, values_from = pct_change) %>%
  mutate(diff = after - during)   # positive = recovery toward control
deploy_shift_summary <- deploy_shift %>% median_qi(diff, .width = 0.95)
deploy_shift_summary   # +33.7 [19.6, 47.9] -- credible recovery
deploy_shift_p <- mean(deploy_shift$diff > 0)   # 1.00

# Carry-over dumbbell plot (not executed after all)
# dumbbell_df <- bind_rows(
#   deploy_summary_period  %>% mutate(role = "Deploy"),
#   partner_summary_period %>% mutate(role = "Partner")
# ) %>%
#   mutate(period = factor(period, levels = c("during", "after"),
#                           labels = c("During deployment", "After removal")))
#
# role_y <- tibble(role = c("Deploy", "Partner"), y = c(1, 2))
#
# annotation_df <- tibble(
#   role  = c("Deploy", "Partner"),
#   label = c(
#     sprintf("\u0394 = %+.1f%%\nP(recovery) = %.2f", deploy_shift_summary$diff, deploy_shift_p),
#     sprintf("\u0394 = %+.1f%%\nP(shift) = %.2f",     partner_shift_summary$diff, partner_shift_p)
#   )
# ) %>%
#   left_join(role_y, by = "role") %>%
#   mutate(y = y + 0.32)   # nudge above each role's paired points, matching original layout
#
# p_carryover <- ggplot(dumbbell_df, aes(x = pct_change, y = role)) +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
#   geom_line(aes(group = role), color = "grey70", linewidth = 3) +
#   geom_pointrange(aes(xmin = .lower, xmax = .upper, color = period),
#                   position = position_dodge(width = 0.4), linewidth = 0.8, size = 0.6) +
#   scale_color_manual(values = c("During deployment" = "tomato", "After removal" = "steelblue")) +
#   geom_text(data = annotation_df, aes(x = 33, y = y, label = label),
#             inherit.aes = FALSE, size = 3.3, hjust = 0, color = "grey30") +
#   scale_x_continuous(limits = c(-60, 55)) +
#   labs(x = "% change in feeding rate vs. control", y = NULL, color = NULL,
#        title = "Carry-over in provisioning effort",
#        subtitle = "Deploy effect recovers; partner shift is directionally negative but not credible\nafter logger removal",
#        caption = "Grey bars indicate the magnitude of the shift between periods.") +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
#         plot.caption = element_text(hjust = 0, size = 9, color = "grey40"))
# 
# p_carryover

# ggsave("Plots/Figure_carryover_plot.png", p_carryover, width = 9, height = 6, dpi = 300, bg = "white")
# ggsave("Plots/Figure_carryover_plot.pdf", p_carryover, width = 9, height = 6, bg = "white")


# Individual-level delta model 

df_paired <- df_during %>%
  select(season, bird_id, nest, role, sx, nfeeds_during = nfeeds) %>%
  inner_join(df_after %>% select(season, bird_id, nfeeds_after = nfeeds), by = c("season", "bird_id")) %>%
  mutate(delta = nfeeds_after - nfeeds_during)

df_paired %>% distinct(nest, season) %>% count(nest) %>% filter(n > 1)   # repeated seasons per nest?
n_distinct(df_paired$nest)
nrow(df_paired)

fit_delta <- brm(
  delta ~ role * sx + (1 | nest),
  data = df_paired, family = gaussian(),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_delta)
pp_check(fit_delta, type = "dens_overlay", ndraws = 100)

# Gaussian vs skew-normal comparison
fit_delta_skew <- brm(
  delta ~ role * sx + (1 | nest),
  data = df_paired, family = skew_normal(),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

fit_delta <- add_criterion(fit_delta, "loo")
fit_delta_skew <- add_criterion(fit_delta_skew, "loo")
loo_compare(fit_delta, fit_delta_skew)
pp_check(fit_delta_skew, type = "dens_overlay", ndraws = 100)
summary(fit_delta_skew)

# Decision: retain whichever family LOO/skewness parameter actually
# support on this  re-run 

# Mechanistic tests regression to the mean controlled
# Does the magnitude of individual carry-over scale with the
# magnitude of individual deviation from baseline during
# deployment? Both tests bench-marked against control birds'
# own regression-to-the-mean pattern.

control_baseline_during <- df_during %>%
  filter(role == "control") %>%
  group_by(season, sx) %>%
  summarise(baseline_during = mean(nfeeds), .groups = "drop")

control_compensation_df <- df_during %>%
  filter(role == "control") %>%
  left_join(control_baseline_during, by = c("season", "sx")) %>%
  mutate(compensation_during = nfeeds - baseline_during) %>%
  select(season, bird_id, nest, sx, compensation_during)

control_debt_df <- control_compensation_df %>%
  inner_join(df_paired %>% filter(role == "control") %>% select(season, bird_id, delta),
             by = c("season", "bird_id"))


# Partner "debt repayment" test ---
partner_compensation_df <- df_during %>%
  filter(role == "partner") %>%
  left_join(control_baseline_during, by = c("season", "sx")) %>%
  mutate(compensation_during = nfeeds - baseline_during) %>%
  select(season, bird_id, nest, sx, compensation_during)

partner_debt_df <- partner_compensation_df %>%
  inner_join(df_paired %>% filter(role == "partner") %>% select(season, bird_id, delta),
             by = c("season", "bird_id"))

debt_df_partner_combined <- bind_rows(
  partner_debt_df %>% mutate(role = "partner"),
  control_debt_df %>% mutate(role = "control")
) %>%
  mutate(role = factor(role, levels = c("control", "partner")))

fit_debt_partner <- brm(
  delta ~ compensation_during * role * sx + (1 | nest),
  data = debt_df_partner_combined, family = gaussian(),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_debt_partner)
rhat(fit_debt_partner)
pp_check(fit_debt_partner, type = "dens_overlay", ndraws = 100)

slope_draws_partner <- as_draws_df(fit_debt_partner) %>%
  select(b_compensation_during, `b_compensation_during:rolepartner`)
p_partner_slope <- mean(slope_draws_partner$`b_compensation_during:rolepartner` < 0)   # formal test
p_partner_slope

emtrends(fit_debt_partner, ~ role, var = "compensation_during", by = "sx")

compensation_seq_partner <- expand.grid(
  compensation_during = seq(min(debt_df_partner_combined$compensation_during),
                             max(debt_df_partner_combined$compensation_during), length.out = 100),
  sx = c("m", "f"), role = c("control", "partner")
) %>%
  mutate(sx = factor(sx, levels = c("m", "f")), role = factor(role, levels = c("control", "partner")))

pred_lines_partner <- fit_debt_partner %>%
  epred_draws(newdata = compensation_seq_partner, re_formula = NA) %>%
  group_by(role, sx, compensation_during) %>%
  median_qi(.epred, .width = 0.95)

# Plot (not executed after all)
# p_debt_partner <- ggplot() +
#   geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
#   geom_ribbon(data = pred_lines_partner, aes(x = compensation_during, ymin = .lower, ymax = .upper, fill = role),
#               alpha = 0.15) +
#   geom_line(data = pred_lines_partner, aes(x = compensation_during, y = .epred, color = role), linewidth = 1) +
#   geom_point(data = debt_df_partner_combined, aes(x = compensation_during, y = delta, color = role),
#              alpha = 0.5, size = 2) +
#   facet_wrap(~ sx, labeller = labeller(sx = c(m = "Male", f = "Female"))) +
#   scale_color_manual(values = role_colors, labels = c(control = "Control", partner = "Partner")) +
#   scale_fill_manual(values = role_colors, guide = "none") +
#   labs(x = "Deviation from same-sex control baseline during deployment",
#        y = "Change in feeding rate after removal (\u0394)", color = NULL,
#        title = "Partner: compensation_during \u00d7 role interaction (debt-repayment test)",
#        subtitle = sprintf("P(interaction slope < 0) = %.2f", p_partner_slope)) +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom")
# 
# p_debt_partner
# 
# ggsave("Plots/Figure_S_debt_repayment_partner.png", p_debt_partner, width = 9, height = 5.5, dpi = 600, bg = "white")


# Deploy "suppression-dependent recovery" test ---
deploy_compensation_df <- df_during %>%
  filter(role == "deploy") %>%
  left_join(control_baseline_during, by = c("season", "sx")) %>%
  mutate(compensation_during = nfeeds - baseline_during) %>%
  select(season, bird_id, nest, sx, compensation_during)

deploy_debt_df <- deploy_compensation_df %>%
  inner_join(df_paired %>% filter(role == "deploy") %>% select(season, bird_id, delta),
             by = c("season", "bird_id"))

debt_df_deploy_combined <- bind_rows(
  deploy_debt_df  %>% mutate(role = "deploy"),
  control_debt_df %>% mutate(role = "control")
) %>%
  mutate(role = factor(role, levels = c("control", "deploy")))

fit_debt_deploy <- brm(
  delta ~ compensation_during * role * sx + (1 | nest),
  data = debt_df_deploy_combined, family = gaussian(),
  chains = CHAINS, iter = ITER, warmup = WARMUP,
  control = list(adapt_delta = ADAPT_D, max_treedepth = MAX_TREEDEPTH),
  seed = SEED
)

summary(fit_debt_deploy)
rhat(fit_debt_deploy)
pp_check(fit_debt_deploy, type = "dens_overlay", ndraws = 100)

slope_draws_deploy <- as_draws_df(fit_debt_deploy) %>%
  select(b_compensation_during, `b_compensation_during:roledeploy`)
p_deploy_slope <- mean(slope_draws_deploy$`b_compensation_during:roledeploy` < 0)   # formal test
p_deploy_slope

emtrends(fit_debt_deploy, ~ role, var = "compensation_during", by = "sx")

# Descriptive check: does deploy's compensation_during range give this test power?
debt_df_deploy_combined %>%
  group_by(role, sx) %>%
  summarise(mean_comp = mean(compensation_during), sd_comp = sd(compensation_during), n = n())

compensation_seq_deploy <- expand.grid(
  compensation_during = seq(min(debt_df_deploy_combined$compensation_during),
                             max(debt_df_deploy_combined$compensation_during), length.out = 100),
  sx = c("m", "f"), role = c("control", "deploy")
) %>%
  mutate(sx = factor(sx, levels = c("m", "f")), role = factor(role, levels = c("control", "deploy")))

pred_lines_deploy <- fit_debt_deploy %>%
  epred_draws(newdata = compensation_seq_deploy, re_formula = NA) %>%
  group_by(role, sx, compensation_during) %>%
  median_qi(.epred, .width = 0.95)

# # Plot (not executed after all)
# p_debt_deploy <- ggplot() +
#   geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
#   geom_ribbon(data = pred_lines_deploy, aes(x = compensation_during, ymin = .lower, ymax = .upper, fill = role),
#               alpha = 0.15) +
#   geom_line(data = pred_lines_deploy, aes(x = compensation_during, y = .epred, color = role), linewidth = 1) +
#   geom_point(data = debt_df_deploy_combined, aes(x = compensation_during, y = delta, color = role),
#              alpha = 0.5, size = 2) +
#   facet_wrap(~ sx, labeller = labeller(sx = c(m = "Male", f = "Female"))) +
#   scale_color_manual(values = role_colors, labels = c(control = "Control", deploy = "Deploy")) +
#   scale_fill_manual(values = role_colors, guide = "none") +
#   labs(x = "Deviation from same-sex control baseline during deployment",
#        y = "Change in feeding rate after removal (\u0394)", color = NULL,
#        title = "Deploy: compensation_during \u00d7 role interaction (suppression-dependent recovery test)",
#        subtitle = sprintf("P(interaction slope < 0) = %.2f", p_deploy_slope)) +
#   theme_minimal(base_size = 14) +
#   theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom")
# 
# p_debt_deploy
# 
# ggsave("Plots/Figure_S_debt_repayment_deploy.png", p_debt_deploy, width = 9, height = 5.5, dpi = 600, bg = "white")
