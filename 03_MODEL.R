### 01. MODEL DATA PREPARATION ####

#### A. Community matrix ####

# Average diver assemblages to provide one UVC reference per survey.
# Exclude surveys with incomplete taxonomic coverage.

community_data <- fish_matched %>%
  filter(n_missing_groups == 0) %>%
  group_by(survey_code, site, method) %>%
  summarise(across(all_of(fish_groups), mean), .groups = "drop") %>%
  mutate(survey_code = factor(survey_code)) %>%
  arrange(survey_code, method)

community_matrix <- community_data %>%
  select(all_of(fish_groups)) %>%
  as.matrix()

# Zero-adjusted Bray-Curtis retains complete non-detections.
community_dist <- vegdist(cbind(sqrt(community_matrix), dummy = 1), method = "bray")
community_perm <- how(nperm = 9999, blocks = community_data$survey_code)

#### B. Taxon model data ####

# Eligibility and estimability criteria established in EXPLORE.
taxon_data <- fish_long %>%
  filter(!is.na(abundance)) %>%
  semi_join(filter(taxon_eligibility, eligible), by = "fish_group") %>%
  droplevels()

taxon_data_estimable <- taxon_data %>%
  semi_join(filter(taxon_eligibility, all_methods_positive), by = "fish_group") %>%
  droplevels()


### 02. GENERAL FISH ABUNDANCE ####

#### A. Candidate models ####

m_abundance_pois <- glmmTMB(
  total_abundance ~ method + depth_m + visibility_m +
    (1 | site) + (1 | survey_code),
  family = poisson, data = fish_matched
)

m_abundance_nb1 <- update(m_abundance_pois, family = nbinom1())
m_abundance_nb2 <- update(m_abundance_pois, family = nbinom2())

#### B. Primary model ####

# NB2 supported by distribution comparisons and residual diagnostics.
m_abundance <- m_abundance_nb2

#### C. Within-method replication sensitivity ####

# Assess additional covariance between observations of the same method.
m_abundance_rep <- update(m_abundance, . ~ . + (1 | survey_code:method))

#### D. Fusilier exclusion sensitivity ####

m_abundance_no_fusilier <- update(
  m_abundance, abundance_no_fusilier ~ .,
  data = fish_matched %>%
    mutate(abundance_no_fusilier = rowSums(
      pick(all_of(setdiff(fish_groups, "fusilier"))), na.rm = TRUE))
)

#### E. Complete taxonomic coverage sensitivity ####

m_abundance_complete <- update(
  m_abundance, data = filter(fish_matched, n_missing_groups == 0)
)


### 03. DAMSELFISH ABUNDANCE ####

#### A. Candidate models ####

m_damsel_pois <- glmmTMB(
  damselcount ~ method + depth_m + visibility_m +
    (1 | site) + (1 | survey_code),
  family = poisson, data = fish_matched
)

m_damsel_nb1 <- update(m_damsel_pois, family = nbinom1())
m_damsel_nb2 <- update(m_damsel_pois, family = nbinom2())

##### Alternative variance structures #####

m_damsel_nosite <- update(m_damsel_nb2, . ~ . - (1 | site))
m_damsel_zi <- update(m_damsel_nosite, ziformula = ~1)
m_damsel_disp <- update(m_damsel_nosite, dispformula = ~method)
m_damsel_zidisp <- update(m_damsel_zi, dispformula = ~method)
m_damsel_zidisp_site <- update(m_damsel_zidisp, . ~ . + (1 | site))

#### B. Primary model ####

# Account for excess zeros and method-specific dispersion.
# Retain site-level variation and hierarchical sampling structure.
m_damsel <- m_damsel_zidisp_site

#### C. Within-method replication sensitivity ####

m_damsel_rep <- update(m_damsel, . ~ . + (1 | survey_code:method))


### 04. ASSEMBLAGE COMPOSITION ####

#### A. Multivariate dispersion ####

community_disp <- betadisper(
  community_dist, community_data$method,
  bias.adjust = TRUE, add = "lingoes"
)

community_disp_test <- permutest(community_disp, permutations = community_perm)

#### B. Primary model ####

# Survey identity removes between-survey variation.
# Restricted permutations preserve the paired sampling design.
# Inference is restricted to the method term.

m_community <- adonis2(
  community_dist ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

#### C. Sensitivity analyses ####

##### Untransformed abundance #####

community_dist_raw <- vegdist(cbind(community_matrix, dummy = 1), method = "bray")

m_community_raw <- adonis2(
  community_dist_raw ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

##### Magnitude of zero adjustment #####

community_dist_dummy <- vegdist(
  cbind(sqrt(community_matrix), dummy = 0.1), method = "bray"
)

m_community_dummy <- adonis2(
  community_dist_dummy ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

##### Relative abundance #####

# Standardise non-empty assemblages independently of total abundance.
# Represent empty assemblages as a distinct dummy category.

community_relative <- community_matrix /
  ifelse(rowSums(community_matrix) > 0, rowSums(community_matrix), 1)

community_relative <- cbind(
  community_relative, empty = as.numeric(rowSums(community_matrix) == 0)
)

m_community_relative <- adonis2(
  community_relative ~ survey_code + method,
  data = community_data, permutations = community_perm,
  method = "bray", by = "margin"
)

#### D. Ordination ####

community_nmds <- metaMDS(
  community_dist, k = 2, trymax = 1000, trace = FALSE
)


### 05. TAXON-SPECIFIC ABUNDANCE ####

#### A. Candidate models ####

# Compare Poisson and NB2 distributions with alternative random effects.
# Environmental covariates omitted given the matched survey design.

taxon_groups <- split(taxon_data_estimable,
                      taxon_data_estimable$fish_group, drop = TRUE)

fit_taxon <- function(dat, distribution, include_site) {
  model_formula <- if (include_site) {
    abundance ~ method + (1 | site) + (1 | survey_code)
  } else {
    abundance ~ method + (1 | survey_code)
  }
  
  glmmTMB(model_formula, data = dat,
          family = switch(distribution, poisson = poisson(), nbinom2 = nbinom2()))
}

m_taxon_candidates <- list(
  NB2_site = map(taxon_groups, fit_taxon, distribution = "nbinom2", include_site = TRUE),
  NB2_survey = map(taxon_groups, fit_taxon, distribution = "nbinom2", include_site = FALSE),
  Poisson_site = map(taxon_groups, fit_taxon, distribution = "poisson", include_site = TRUE),
  Poisson_survey = map(taxon_groups, fit_taxon, distribution = "poisson", include_site = FALSE)
)

#### B. Primary models ####

# Selected based on convergence, residual adequacy, AIC and parsimony,
# independently of method contrast significance (decision log, 2026-12-03).

taxon_specs <- tribble(
  ~fish_group,         ~model,
  "angelfish",         "Poisson_site",
  "breams",            "NB2_survey",
  "butterflyfish",     "NB2_site",
  "cleaner_wrasse",    "NB2_survey",
  "emperorfish",       "Poisson_survey",
  "fusilier",          "NB2_site",
  "grouper",           "NB2_survey",
  "parrotfish",        "NB2_site",
  "rabbitfish",        "NB2_site",
  "red_breast_wrasse", "Poisson_site",
  "slingjaw",          "Poisson_survey",
  "snapper",           "NB2_site",
  "thicklip_wrasse",   "Poisson_survey",
  "trevally",          "NB2_site"
)

# Reassess specifications if taxonomic eligibility changes.
if (!setequal(taxon_specs$fish_group, names(taxon_groups))) {
  stop("Taxon eligibility has changed. Review taxon model specifications.")
}

m_taxon <- map2(
  taxon_specs$fish_group, taxon_specs$model,
  ~m_taxon_candidates[[.y]][[.x]]
) %>%
  set_names(taxon_specs$fish_group)

#### C. Combined model sensitivity ####

# Assess robustness to shared estimation across fish groups.
# Separate dispersion accommodates highly variable fusilier abundance.

m_taxon_combined <- glmmTMB(
  abundance ~ method * fish_group +
    (1 | site) + (1 | survey_code) +
    (1 | survey_code:fish_group) + (1 | observation_id),
  dispformula = ~I(fish_group == "fusilier"),
  family = nbinom2(), data = taxon_data_estimable
)


### 06. MODEL DIAGNOSTICS ####

#### A. Model collections ####

primary_glms <- c(
  list(abundance = m_abundance, damsel = m_damsel),
  set_names(m_taxon, paste0("taxon_", names(m_taxon)))
)

# Flatten taxon candidates for shared diagnostics.
# Selected fits are excluded from the candidate collection to avoid duplication.

taxon_candidate_glms <- imap(m_taxon_candidates, function(models, model_name) {
  set_names(models, paste("taxon", names(models), model_name, sep = "_"))
}) %>%
  flatten()

taxon_candidate_glms <- taxon_candidate_glms[
  !names(taxon_candidate_glms) %in%
    paste("taxon", taxon_specs$fish_group, taxon_specs$model, sep = "_")
]

candidate_glms <- c(
  list(
    abundance_pois = m_abundance_pois,
    abundance_nb1 = m_abundance_nb1,
    damsel_pois = m_damsel_pois,
    damsel_nb1 = m_damsel_nb1,
    damsel_nb2 = m_damsel_nb2,
    damsel_nosite = m_damsel_nosite,
    damsel_zi = m_damsel_zi,
    damsel_disp = m_damsel_disp,
    damsel_zidisp = m_damsel_zidisp
  ),
  taxon_candidate_glms
)

sensitivity_glms <- list(
  abundance_rep = m_abundance_rep,
  abundance_no_fusilier = m_abundance_no_fusilier,
  abundance_complete = m_abundance_complete,
  damsel_rep = m_damsel_rep,
  taxon_combined = m_taxon_combined
)

#### B. Convergence and singularity ####

check_model <- function(x) {
  tibble(
    AIC = AIC(x),
    convergence = x$fit$convergence,
    positive_hessian = x$sdr$pdHess,
    singular = performance::check_singularity(x)
  )
}

model_checks <- map_dfr(
  list(primary = primary_glms,
       candidate = candidate_glms,
       sensitivity = sensitivity_glms),
  ~map_dfr(.x, check_model, .id = "model"),
  .id = "role"
)

# Exclude numerically invalid fits from residual simulation and inference.
valid_models <- model_checks %>%
  filter(convergence == 0, positive_hessian) %>%
  pull(model)

#### C. Simulated residuals ####

residuals_primary <- map(
  primary_glms[intersect(names(primary_glms), valid_models)],
  simulateResiduals, n = 1000
)

residuals_candidates <- map(
  candidate_glms[intersect(names(candidate_glms), valid_models)],
  simulateResiduals, n = 1000
)

residuals_sensitivity <- map(
  sensitivity_glms[intersect(names(sensitivity_glms), valid_models)],
  simulateResiduals, n = 1000
)

#### D. Numerical residual diagnostics ####

check_residuals <- function(res) {
  dispersion <- testDispersion(res, plot = FALSE)
  zeros <- testZeroInflation(res, plot = FALSE)
  
  tibble(
    uniformity_p = testUniformity(res, plot = FALSE)$p.value,
    dispersion_ratio = unname(dispersion$statistic),
    dispersion_p = dispersion$p.value,
    zero_ratio = unname(zeros$statistic),
    zero_inflation_p = zeros$p.value
  )
}

residual_checks <- map_dfr(
  c(residuals_primary, residuals_candidates, residuals_sensitivity),
  check_residuals, .id = "model"
)

model_diagnostics <- model_checks %>%
  left_join(residual_checks, by = "model")

#### E. Taxon model selection summary ####

taxon_selection <- imap_dfr(m_taxon_candidates, function(models, model_name) {
  map_dfr(models, check_model, .id = "fish_group") %>%
    mutate(candidate = model_name)
}) %>%
  left_join(rename(taxon_specs, selected_model = model), by = "fish_group") %>%
  mutate(
    selected = candidate == selected_model,
    model = if_else(selected, paste0("taxon_", fish_group),
                    paste("taxon", fish_group, candidate, sep = "_")),
    valid = convergence == 0 & positive_hessian & is.finite(AIC)
  ) %>%
  group_by(fish_group) %>%
  mutate(delta_AIC = if (any(valid)) {
    if_else(valid, AIC - min(AIC[valid]), NA_real_)
  } else NA_real_) %>%
  ungroup() %>%
  left_join(residual_checks, by = "model") %>%
  select(fish_group, candidate, selected, AIC, delta_AIC,
         convergence, positive_hessian, singular,
         uniformity_p, dispersion_ratio, dispersion_p,
         zero_ratio, zero_inflation_p) %>%
  arrange(fish_group, delta_AIC)

#### F. Numerical diagnostic summaries ####

diagnostic_summaries <- capture.output({
  
  cat("\n### CONVERGENCE AND RESIDUAL DIAGNOSTICS ###\n")
  print(model_diagnostics, n = Inf, width = Inf)
  
  cat("\n### TAXON MODEL SELECTION ###\n")
  print(taxon_selection, n = Inf, width = Inf)
  
  cat("\n### PRIMARY MODEL COLLINEARITY ###\n")
  
  for (model_name in intersect(c("abundance", "damsel"), valid_models)) {
    cat("\n---", model_name, "---\n")
    print(performance::check_collinearity(primary_glms[[model_name]]))
  }
  
  cat("\n### PRIMARY MODEL OUTLIER TESTS ###\n")
  
  for (model_name in names(residuals_primary)) {
    cat("\n---", model_name, "---\n")
    print(testOutliers(residuals_primary[[model_name]],
                       type = "bootstrap", plot = FALSE))
  }
  
})

cat(diagnostic_summaries, sep = "\n")


### 07. MODEL SUMMARIES ####

model_summaries <- capture.output({
  
  cat("\n### 01. GENERAL FISH ABUNDANCE ###\n")
  
  cat("\n--- Candidate distributions ---\n")
  print(AIC(m_abundance_pois, m_abundance_nb1, m_abundance_nb2))
  
  cat("\n--- Primary model ---\n")
  print(summary(m_abundance))
  
  cat("\n--- Hypothesis tests ---\n")
  if ("abundance" %in% valid_models) print(drop1(m_abundance, test = "Chisq"))
  
  cat("\n--- Within-method replication sensitivity ---\n")
  print(AIC(m_abundance, m_abundance_rep))
  print(summary(m_abundance_rep))
  
  cat("\n--- Fusilier exclusion sensitivity ---\n")
  print(summary(m_abundance_no_fusilier))
  
  cat("\n--- Complete taxonomic coverage sensitivity ---\n")
  print(summary(m_abundance_complete))
  
  
  cat("\n### 02. DAMSELFISH ABUNDANCE ###\n")
  
  cat("\n--- Candidate distributions ---\n")
  print(AIC(m_damsel_pois, m_damsel_nb1, m_damsel_nb2))
  
  cat("\n--- Alternative variance structures ---\n")
  print(AIC(m_damsel_nb2, m_damsel_nosite, m_damsel_zi,
            m_damsel_disp, m_damsel_zidisp, m_damsel_zidisp_site))
  
  cat("\n--- Primary model ---\n")
  print(summary(m_damsel))
  
  cat("\n--- Hypothesis tests ---\n")
  if ("damsel" %in% valid_models) print(drop1(m_damsel, test = "Chisq"))
  
  cat("\n--- Within-method replication sensitivity ---\n")
  print(AIC(m_damsel, m_damsel_rep))
  print(summary(m_damsel_rep))
  
  
  cat("\n### 03. ASSEMBLAGE COMPOSITION ###\n")
  
  cat("\n--- Multivariate dispersion ---\n")
  print(community_disp_test)
  
  cat("\n--- Mean distance to group spatial median ---\n")
  community_data %>%
    mutate(distance_to_median = community_disp$distances) %>%
    group_by(method) %>%
    summarise(mean_distance = mean(distance_to_median), .groups = "drop") %>%
    print()
  
  cat("\n--- Primary PERMANOVA ---\n")
  print(m_community)
  
  cat("\n--- Untransformed abundance sensitivity ---\n")
  print(m_community_raw)
  
  cat("\n--- Zero adjustment sensitivity ---\n")
  print(m_community_dummy)
  
  cat("\n--- Relative abundance sensitivity ---\n")
  print(m_community_relative)
  
  cat("\n--- NMDS ordination ---\n")
  print(community_nmds)
  
  
  cat("\n### 04. TAXON-SPECIFIC ABUNDANCE ###\n")
  
  cat("\n--- Taxon eligibility and estimability ---\n")
  print(taxon_eligibility, n = Inf, width = Inf)
  
  cat("\n--- Candidate model comparisons ---\n")
  print(taxon_selection, n = Inf, width = Inf)
  
  cat("\n--- Selected model specifications ---\n")
  print(taxon_specs, n = Inf)
  
  cat("\n--- Primary models ---\n")
  
  for (group in names(m_taxon)) {
    cat("\n---", group, "---\n")
    print(summary(m_taxon[[group]]))
  }
  
  cat("\n--- Combined model sensitivity ---\n")
  print(summary(m_taxon_combined))
  
})

cat(model_summaries, sep = "\n")


### 08. SAVE MODEL OUTPUTS ####

#### A. Model fits ####

saveRDS(
  list(
    abundance = m_abundance,
    damsel = m_damsel,
    taxon = m_taxon,
    community = m_community,
    community_disp = community_disp,
    community_disp_test = community_disp_test,
    community_nmds = community_nmds
  ),
  file.path(fits_dir, "primary_models.rds")
)

saveRDS(
  c(sensitivity_glms, list(
    community_raw = m_community_raw,
    community_dummy = m_community_dummy,
    community_relative = m_community_relative
  )),
  file.path(fits_dir, "sensitivity_models.rds")
)

#### B. Numerical outputs ####

writeLines(model_summaries, file.path(stats_dir, "model_summaries.txt"))
writeLines(diagnostic_summaries, file.path(stats_dir, "model_diagnostics.txt"))

write_csv(model_diagnostics, file.path(stats_dir, "model_diagnostics.csv"))
write_csv(taxon_selection, file.path(stats_dir, "taxon_model_selection.csv"))

#### C. Diagnostic plots ####

save_diagnostics <- function(residuals, filename, community = FALSE) {
  pdf(file.path(plots_dir, "diagnostics", filename), width = 10, height = 6)
  
  tryCatch({
    for (model_name in names(residuals)) {
      plot(residuals[[model_name]], title = model_name)
    }
    
    if (community) {
      plot(community_disp)
      stressplot(community_nmds)
    }
  }, finally = dev.off())
}

save_diagnostics(residuals_primary, "primary_model_diagnostics.pdf", community = TRUE)
save_diagnostics(residuals_candidates, "candidate_model_diagnostics.pdf")
save_diagnostics(residuals_sensitivity, "sensitivity_model_diagnostics.pdf")


#### D. Environment cleanup ####

rm(taxon_groups, taxon_candidate_glms,
   primary_glms, candidate_glms, sensitivity_glms,
   residuals_primary, residuals_candidates, residuals_sensitivity,
   residual_checks, model_summaries, diagnostic_summaries)

cat("\nModel fitting and diagnostics complete. Outputs saved to:",
    analysis_dir, "\n")