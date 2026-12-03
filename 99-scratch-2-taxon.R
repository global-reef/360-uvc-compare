### 01. DESCRIPTIVE TAXON-SPECIFIC BIASES ####

#### Paired survey data ####

scratch_paired <- fish_long %>%
  filter(!is.na(abundance)) %>%
  group_by(survey_code, site, fish_group, method) %>%
  summarise(abundance = mean(abundance), .groups = "drop") %>%
  pivot_wider(names_from = method, values_from = abundance) %>%
  pivot_longer(all_of(video_methods), names_to = "method",
               values_to = "video") %>%
  rename(uvc = UVC) %>%
  mutate(
    method = factor(method, levels = video_methods),
    signed_error = video - uvc,
    relative_error = if_else(uvc > 0, signed_error / uvc * 100, NA_real_)
  )

#### Detection and abundance bias ####

scratch_descriptive <- scratch_paired %>%
  group_by(fish_group, method) %>%
  summarise(
    n_surveys = n(),
    n_uvc_positive = sum(uvc > 0),
    n_video_positive = sum(video > 0),
    n_both_positive = sum(uvc > 0 & video > 0),
    n_video_only = sum(uvc == 0 & video > 0),
    detection = n_both_positive / n_uvc_positive,
    abundance_ratio = sum(video) / sum(uvc),
    mean_signed_error = mean(signed_error),
    median_relative_error = median(relative_error, na.rm = TRUE),
    positive_ratio = sum(video[uvc > 0 & video > 0]) /
      sum(uvc[uvc > 0 & video > 0]),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~replace(.x, !is.finite(.x), NA_real_)))

cat("\n--- Paired detection and abundance bias: all fish groups ---\n")
print(scratch_descriptive, n = Inf, width = Inf)

### 02. COMBINED GLMM ####

#### Existing model ####

scratch_big_original <- m_taxon_disp_fusilier

#### Simplified model without environmental covariates ####

scratch_big <- update(
  scratch_big_original, . ~ . - depth_m - visibility_m
)

cat("\n--- Combined model comparison ---\n")
print(AIC(scratch_big_original, scratch_big))
summary(scratch_big)

#### Diagnostics ####

scratch_big_res <- simulateResiduals(scratch_big, n = 1000)

plot(scratch_big_res)
testZeroInflation(scratch_big_res)

#### Abundance contrasts ####

scratch_big_contrasts <- emmeans(scratch_big, ~ method | fish_group) %>%
  contrast(method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
  summary(type = "response", infer = c(TRUE, TRUE)) %>%
  as_tibble()

cat("\n--- Combined model abundance ratios ---\n")
print(scratch_big_contrasts, n = Inf)


### 03. SEPARATE NB2 GLMMS ####

#### Split estimable fish groups ####

scratch_taxa <- split(taxon_data_estimable,
                      taxon_data_estimable$fish_group, drop = TRUE)

#### Individual models ####

scratch_nb2 <- map(scratch_taxa, safely(function(dat) {
  glmmTMB(
    abundance ~ method + (1 | site) + (1 | survey_code),
    family = nbinom2(), data = dat
  )
}))

scratch_nb2_errors <- map(scratch_nb2, "error") %>% compact()
scratch_nb2 <- map(scratch_nb2, "result") %>% compact()

cat("\n--- Failed NB2 fits ---\n")
print(scratch_nb2_errors)

#### Convergence ####

scratch_nb2_checks <- map_dfr(scratch_nb2, function(x) {
  tibble(
    convergence = x$fit$convergence,
    positive_hessian = x$sdr$pdHess,
    singular = check_singularity(x),
    dispersion = sigma(x),
    AIC = AIC(x)
  )
}, .id = "fish_group")

cat("\n--- Individual NB2 model convergence ---\n")
print(scratch_nb2_checks, n = Inf)

#### Abundance contrasts ####

scratch_nb2_contrasts <- map_dfr(
  scratch_nb2[scratch_nb2_checks %>%
                filter(convergence == 0, positive_hessian) %>% pull(fish_group)],
  function(x) {
    emmeans(x, ~ method) %>%
      contrast(method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
      summary(type = "response", infer = c(TRUE, TRUE)) %>%
      as_tibble()
  }, .id = "fish_group"
)

cat("\n--- Individual NB2 abundance ratios ---\n")
print(scratch_nb2_contrasts, n = Inf)

### 04. SEPARATE HURDLE GLMMS ####

#### Individual models ####

scratch_hurdle <- map(scratch_taxa, safely(function(dat) {
  glmmTMB(
    abundance ~ method + (1 | site) + (1 | survey_code),
    ziformula = ~method + (1 | survey_code),
    family = truncated_nbinom2(), data = dat
  )
}))

scratch_hurdle_errors <- map(scratch_hurdle, "error") %>% compact()
scratch_hurdle <- map(scratch_hurdle, "result") %>% compact()

cat("\n--- Failed hurdle fits ---\n")
print(scratch_hurdle_errors)

#### Convergence ####

scratch_hurdle_checks <- map_dfr(scratch_hurdle, function(x) {
  tibble(
    convergence = x$fit$convergence,
    positive_hessian = x$sdr$pdHess,
    singular = check_singularity(x),
    AIC = AIC(x)
  )
}, .id = "fish_group")

cat("\n--- Individual hurdle model convergence ---\n")
print(scratch_hurdle_checks, n = Inf)

#### Retain numerically valid models ####

scratch_hurdle_valid <- scratch_hurdle[
  scratch_hurdle_checks %>%
    filter(convergence == 0, positive_hessian) %>% pull(fish_group)
]

#### Occurrence probability ####
scratch_hurdle_occurrence <- map_dfr(scratch_hurdle_valid, function(x) {
  emm <- emmeans(x, ~ method, component = "zi")
  
  summary(emm, type = "link", infer = c(TRUE, TRUE)) %>%
    as_tibble() %>%
    mutate(occurrence_probability = plogis(-emmean))
}, .id = "fish_group")

cat("\n--- Hurdle occurrence probabilities ---\n")
print(scratch_hurdle_occurrence, n = Inf, width = Inf)


#### Expected abundance when positive ####

scratch_hurdle_positive <- map_dfr(scratch_hurdle_valid, function(x) {
  emmeans(x, ~ method, component = "cmean") %>%
    summary(infer = c(TRUE, TRUE)) %>%
    as_tibble()
}, .id = "fish_group")

cat("\n--- Hurdle positive-count abundance ---\n")
print(scratch_hurdle_positive, n = Inf)

#### Overall expected abundance ratios ####

scratch_hurdle_contrasts <- map_dfr(scratch_hurdle_valid, function(x) {
  emmeans(x, ~ method, component = "response") %>%
    regrid(transform = "log") %>%
    contrast(method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
    summary(type = "response", infer = c(TRUE, TRUE)) %>%
    as_tibble()
}, .id = "fish_group")

cat("\n--- Hurdle overall abundance ratios ---\n")
print(scratch_hurdle_contrasts, n = Inf)

### 05. PAIRED NON-PARAMETRIC TESTS ####

scratch_wilcox <- scratch_paired %>%
  semi_join(filter(taxon_eligibility, eligible, all_methods_positive),
            by = "fish_group") %>%
  group_by(fish_group, method) %>%
  group_modify(~{
    test <- wilcox.test(.x$video, .x$uvc, paired = TRUE,
                        exact = FALSE, conf.int = TRUE)
    
    tibble(
      n_pairs = nrow(.x),
      n_nonzero_differences = sum(.x$video != .x$uvc),
      median_difference = median(.x$video - .x$uvc),
      location_shift = unname(test$estimate),
      lower = test$conf.int[1],
      upper = test$conf.int[2],
      p.value = test$p.value
    )
  }) %>%
  ungroup()

cat("\n--- Paired Wilcoxon signed-rank tests ---\n")
print(scratch_wilcox, n = Inf, width = Inf)

### 06. MODEL ADEQUACY ####

#### NB2 versus hurdle AIC ####

scratch_aic <- scratch_nb2_checks %>%
  select(fish_group, nb2_AIC = AIC,
         nb2_hessian = positive_hessian, nb2_singular = singular) %>%
  left_join(
    scratch_hurdle_checks %>%
      select(fish_group, hurdle_AIC = AIC,
             hurdle_hessian = positive_hessian, hurdle_singular = singular),
    by = "fish_group"
  ) %>%
  mutate(delta_AIC = nb2_AIC - hurdle_AIC)

cat("\n--- NB2 versus hurdle model comparisons ---\n")
print(scratch_aic, n = Inf, width = Inf)

#### Residual diagnostics ####

scratch_residuals <- map(
  list(
    NB2 = scratch_nb2[scratch_nb2_checks %>%
                        filter(convergence == 0, positive_hessian) %>% pull(fish_group)],
    Hurdle = scratch_hurdle_valid
  ),
  ~map(.x, simulateResiduals, n = 1000)
)

scratch_diagnostics <- map_dfr(scratch_residuals, function(models) {
  map_dfr(models, function(res) {
    tibble(
      uniformity_p = testUniformity(res, plot = FALSE)$p.value,
      dispersion_p = testDispersion(res, plot = FALSE)$p.value,
      zero_inflation_p = testZeroInflation(res, plot = FALSE)$p.value
    )
  }, .id = "fish_group")
}, .id = "model")

cat("\n--- Taxon-specific residual diagnostics ---\n")
print(scratch_diagnostics, n = Inf, width = Inf)

### 07. COMPARISON OF TAXON-SPECIFIC BIASES ####

#### Compile comparable abundance ratios ####

scratch_comparison <- bind_rows(
  scratch_big_contrasts %>%
    mutate(model = "Combined NB2"),
  scratch_nb2_contrasts %>%
    mutate(model = "Separate NB2"),
  scratch_hurdle_contrasts %>%
    mutate(model = "Separate hurdle")
) %>%
  group_by(model) %>%
  mutate(p_fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    method = str_remove(as.character(contrast), " / UVC$"),
    fish_group = factor(fish_group, levels = fish_groups)
  )

#### Numerical comparison ####

cat("\n--- Model-adjusted abundance ratios ---\n")

scratch_comparison %>%
  select(fish_group, method, model, ratio) %>%
  pivot_wider(names_from = model, values_from = ratio) %>%
  print(n = Inf, width = Inf)

#### Compare estimates visually ####

ggplot(scratch_comparison, aes(model, ratio, colour = method)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  facet_wrap(~ fish_group) +
  scale_colour_manual(values = method_cols) +
  labs(x = NULL, y = "Estimated abundance ratio (video / UVC)",
       colour = "Method") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#### Compare statistical conclusions ####

scratch_comparison %>%
  select(fish_group, method, model, p.value, p_fdr) %>%
  print(n = Inf, width = Inf)

### 08. SIMPLIFIED TAXON-SPECIFIC GLMMS ####

#### A. Survey-only random effects ####

scratch_nb2_simple <- map(scratch_taxa, function(dat) {
  glmmTMB(
    abundance ~ method + (1 | survey_code),
    family = nbinom2(), data = dat
  )
})

#### B. Convergence and AIC ####

scratch_simple_checks <- map_dfr(scratch_nb2_simple, function(x) {
  tibble(
    convergence = x$fit$convergence,
    positive_hessian = x$sdr$pdHess,
    singular = check_singularity(x),
    dispersion = sigma(x),
    AIC = AIC(x)
  )
}, .id = "fish_group")

cat("\n--- Simplified NB2 model convergence ---\n")
print(scratch_simple_checks, n = Inf, width = Inf)

cat("\n--- Site-inclusive versus survey-only NB2 ---\n")

scratch_nb2_checks %>%
  select(fish_group, AIC_site = AIC, singular_site = singular) %>%
  left_join(scratch_simple_checks, by = "fish_group") %>%
  mutate(delta_AIC = AIC_site - AIC) %>%
  print(n = Inf, width = Inf)

#### C. Residual diagnostics ####

scratch_simple_valid <- scratch_nb2_simple[
  scratch_simple_checks %>%
    filter(convergence == 0, positive_hessian) %>% pull(fish_group)
]

scratch_simple_res <- map(scratch_simple_valid, simulateResiduals, n = 1000)

scratch_simple_diagnostics <- map_dfr(scratch_simple_res, function(res) {
  tibble(
    uniformity_p = testUniformity(res, plot = FALSE)$p.value,
    dispersion_p = testDispersion(res, plot = FALSE)$p.value,
    zero_inflation_p = testZeroInflation(res, plot = FALSE)$p.value
  )
}, .id = "fish_group")

cat("\n--- Simplified NB2 residual diagnostics ---\n")
print(scratch_simple_diagnostics, n = Inf, width = Inf)

#### D. Abundance contrasts ####

scratch_simple_contrasts <- map_dfr(scratch_simple_valid, function(x) {
  emmeans(x, ~ method) %>%
    contrast(method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
    summary(type = "response", infer = c(TRUE, TRUE)) %>%
    as_tibble()
}, .id = "fish_group")

cat("\n--- Simplified NB2 abundance ratios ---\n")
print(scratch_simple_contrasts, n = Inf, width = Inf)

#### E. Compare all model estimates ####

scratch_comparison <- scratch_comparison %>%
  filter(model != "Survey-only NB2") %>%
  bind_rows(
    scratch_simple_contrasts %>%
      mutate(
        model = "Survey-only NB2",
        p_fdr = p.adjust(p.value, method = "BH"),
        method = str_remove(as.character(contrast), " / UVC$")
      )
  ) %>%
  mutate(fish_group = factor(fish_group, levels = fish_groups))

cat("\n--- Abundance ratios across all model structures ---\n")

scratch_comparison %>%
  select(fish_group, method, model, ratio) %>%
  pivot_wider(names_from = model, values_from = ratio) %>%
  print(n = Inf, width = Inf)

#### F. Visual comparison ####

ggplot(scratch_comparison, aes(model, ratio, colour = method)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.6)) +
  facet_wrap(~ fish_group) +
  scale_colour_manual(values = method_cols) +
  scale_y_log10() +
  labs(x = NULL, y = "Estimated abundance ratio (video / UVC)",
       colour = "Method") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


### 09. POISSON ALTERNATIVES ####

#### A. Candidate models ####

scratch_pois <- map(scratch_taxa, function(dat) {
  glmmTMB(
    abundance ~ method + (1 | site) + (1 | survey_code),
    family = poisson(), data = dat
  )
})

scratch_pois_simple <- map(scratch_taxa, function(dat) {
  glmmTMB(
    abundance ~ method + (1 | survey_code),
    family = poisson(), data = dat
  )
})

#### B. Model convergence and AIC ####

scratch_candidates <- list(
  NB2_site = scratch_nb2,
  NB2_survey = scratch_nb2_simple,
  Poisson_site = scratch_pois,
  Poisson_survey = scratch_pois_simple
)

scratch_candidate_checks <- map_dfr(scratch_candidates, function(models) {
  map_dfr(models, function(x) {
    tibble(
      convergence = x$fit$convergence,
      positive_hessian = x$sdr$pdHess,
      singular = check_singularity(x),
      AIC = AIC(x)
    )
  }, .id = "fish_group")
}, .id = "model")

cat("\n--- Candidate model convergence ---\n")
print(scratch_candidate_checks, n = Inf, width = Inf)

#### C. AIC comparison ####

# Compare AIC only among numerically valid fits for the same fish group.

scratch_candidate_aic <- scratch_candidate_checks %>%
  filter(convergence == 0, positive_hessian, is.finite(AIC)) %>%
  group_by(fish_group) %>%
  mutate(delta_AIC = AIC - min(AIC)) %>%
  arrange(fish_group, delta_AIC) %>%
  ungroup()

cat("\n--- Candidate model AIC rankings ---\n")
print(scratch_candidate_aic, n = Inf, width = Inf)

scratch_candidate_aic %>%
  select(fish_group, model, delta_AIC) %>%
  pivot_wider(names_from = model, values_from = delta_AIC) %>%
  print(n = Inf, width = Inf)

#### D. Poisson residual diagnostics ####

scratch_pois_valid <- map(
  scratch_candidates[c("Poisson_site", "Poisson_survey")],
  identity
)

scratch_pois_valid <- imap(scratch_pois_valid, function(models, model_name) {
  models[scratch_candidate_checks %>%
           filter(model == model_name, convergence == 0, positive_hessian) %>%
           pull(fish_group)]
})

scratch_pois_res <- map(scratch_pois_valid,
                        ~map(.x, simulateResiduals, n = 1000))

scratch_pois_diagnostics <- map_dfr(scratch_pois_res, function(models) {
  map_dfr(models, function(res) {
    dispersion <- testDispersion(res, plot = FALSE)
    zeros <- testZeroInflation(res, plot = FALSE)
    
    tibble(
      uniformity_p = testUniformity(res, plot = FALSE)$p.value,
      dispersion_ratio = unname(dispersion$statistic),
      dispersion_p = dispersion$p.value,
      zero_ratio = unname(zeros$statistic),
      zero_inflation_p = zeros$p.value
    )
  }, .id = "fish_group")
}, .id = "model")

cat("\n--- Poisson residual diagnostics ---\n")
print(scratch_pois_diagnostics, n = Inf, width = Inf)

#### E. Poisson abundance contrasts ####

scratch_pois_contrasts <- map_dfr(scratch_pois_valid, function(models) {
  map_dfr(models, function(x) {
    emmeans(x, ~ method) %>%
      contrast(method = "trt.vs.ctrl", ref = 1, adjust = "none") %>%
      summary(type = "response", infer = c(TRUE, TRUE)) %>%
      as_tibble()
  }, .id = "fish_group")
}, .id = "model")

#### F. Compare all abundance estimates ####

scratch_comparison <- scratch_comparison %>%
  filter(!model %in% c("Poisson_site", "Poisson_survey")) %>%
  bind_rows(
    scratch_pois_contrasts %>%
      group_by(model) %>%
      mutate(p_fdr = p.adjust(p.value, method = "BH")) %>%
      ungroup() %>%
      mutate(method = str_remove(as.character(contrast), " / UVC$"))
  ) %>%
  mutate(fish_group = factor(fish_group, levels = fish_groups))

cat("\n--- Abundance ratios across all candidate models ---\n")

scratch_comparison %>%
  select(fish_group, method, model, ratio) %>%
  pivot_wider(names_from = model, values_from = ratio) %>%
  print(n = Inf, width = Inf)

#### G. Model selection summary ####

scratch_selection <- scratch_candidate_aic %>%
  left_join(
    bind_rows(
      scratch_diagnostics %>%
        filter(model == "NB2") %>%
        mutate(model = "NB2_site"),
      scratch_simple_diagnostics %>%
        mutate(model = "NB2_survey"),
      scratch_pois_diagnostics
    ),
    by = c("model", "fish_group")
  ) %>%
  select(fish_group, model, delta_AIC, singular,
         uniformity_p, dispersion_p, zero_inflation_p) %>%
  arrange(fish_group, delta_AIC)

cat("\n--- Final candidate model selection summary ---\n")
print(scratch_selection, n = Inf, width = Inf)

#### H. Visual comparison ####

scratch_comparison %>%
  mutate(
    model = factor(model, levels = c(
      "Combined NB2", "Separate hurdle",
      "Separate NB2", "Survey-only NB2",
      "Poisson_site", "Poisson_survey"
    )),
    method = factor(method, levels = video_methods)
  ) %>%
  ggplot(aes(model, ratio, colour = method)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.6)) +
  facet_wrap(~ fish_group, ncol = 4,
             labeller = labeller(fish_group = ~str_to_sentence(str_replace_all(.x, "_", " ")))) +
  scale_colour_manual(values = method_cols) +
  scale_y_log10() +
  scale_x_discrete(labels = c(
    "Combined NB2" = "Combined",
    "Separate hurdle" = "Hurdle",
    "Separate NB2" = "NB2 + site",
    "Survey-only NB2" = "NB2",
    "Poisson_site" = "Pois + site",
    "Poisson_survey" = "Pois"
  )) +
  labs(x = NULL, y = "Estimated abundance ratio (video / UVC)",
       colour = "Method") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#### Review remaining diagnostic flags ####

plot(scratch_residuals$NB2$butterflyfish)
plot(scratch_simple_res$cleaner_wrasse)
plot(scratch_residuals$NB2$fusilier)
plot(scratch_residuals$NB2$trevally)
