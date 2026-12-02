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

# Eligibility and occurrence criteria established in EXPLORE.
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

#### A. Candidate distributions ####

m_taxon_pois <- glmmTMB(
  abundance ~ method * fish_group + depth_m + visibility_m +
    (1 | site) + (1 | survey_code) +
    (1 | survey_code:fish_group) + (1 | observation_id),
  family = poisson, data = taxon_data
)

m_taxon_nb1 <- update(m_taxon_pois, family = nbinom1())
m_taxon_nb2 <- update(m_taxon_pois, family = nbinom2())

#### B. Statistical estimability ####

# Entirely zero method-group combinations produce unreliable estimates.
# Retain excluded groups in descriptive occurrence and detection analyses.

m_taxon_estimable <- update(m_taxon_nb2, data = taxon_data_estimable)

#### C. Alternative dispersion structures ####

m_taxon_disp_group <- update(m_taxon_estimable, dispformula = ~fish_group)
m_taxon_disp_method <- update(m_taxon_estimable, dispformula = ~method)
m_taxon_disp_both <- update(m_taxon_estimable, dispformula = ~fish_group + method)

# Assess whether schooling fusiliers require a distinct dispersion parameter.
m_taxon_disp_fusilier <- update(
  m_taxon_estimable, dispformula = ~I(fish_group == "fusilier")
)

#### D. Primary model ####

# Provisional selection based on estimability and candidate comparisons.
# Retain fusiliers while accommodating their greater abundance variability.

m_taxon <- m_taxon_disp_fusilier


### 06. MODEL DIAGNOSTICS ####

#### A. Model collections ####

primary_glms <- list(
  abundance = m_abundance,
  damsel = m_damsel,
  taxon = m_taxon
)

candidate_glms <- list(
  abundance_pois = m_abundance_pois,
  abundance_nb1 = m_abundance_nb1,
  damsel_pois = m_damsel_pois,
  damsel_nb1 = m_damsel_nb1,
  damsel_nb2 = m_damsel_nb2,
  damsel_nosite = m_damsel_nosite,
  damsel_zi = m_damsel_zi,
  damsel_disp = m_damsel_disp,
  damsel_zidisp = m_damsel_zidisp,
  taxon_pois = m_taxon_pois,
  taxon_nb1 = m_taxon_nb1,
  taxon_nb2 = m_taxon_nb2,
  taxon_estimable = m_taxon_estimable,
  taxon_disp_group = m_taxon_disp_group,
  taxon_disp_method = m_taxon_disp_method,
  taxon_disp_both = m_taxon_disp_both
)

sensitivity_glms <- list(
  abundance_rep = m_abundance_rep,
  abundance_no_fusilier = m_abundance_no_fusilier,
  abundance_complete = m_abundance_complete,
  damsel_rep = m_damsel_rep
)

#### B. Convergence and singularity ####

model_checks <- map_dfr(
  c(primary_glms, candidate_glms, sensitivity_glms),
  function(x) {
    tibble(
      AIC = AIC(x),
      convergence = x$fit$convergence,
      positive_hessian = x$sdr$pdHess,
      singular = performance::check_singularity(x)
    )
  }, .id = "model"
)

# Exclude invalid fits from residual simulation and formal inference.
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

#### D. Numerical diagnostics ####

model_diagnostics <- capture.output({
  
  cat("\n### CONVERGENCE AND SINGULARITY ###\n")
  print(model_checks, n = Inf, width = Inf)
  
  cat("\n### PRIMARY MODEL COLLINEARITY ###\n")
  
  for (model_name in intersect(names(primary_glms), valid_models)) {
    cat("\n---", model_name, "---\n")
    print(performance::check_collinearity(primary_glms[[model_name]]))
  }
  
  cat("\n### SIMULATED RESIDUAL DIAGNOSTICS ###\n")
  
  for (model_name in names(c(residuals_primary, residuals_candidates,
                             residuals_sensitivity))) {
    cat("\n---", model_name, "---\n")
    
    res <- c(residuals_primary, residuals_candidates,
             residuals_sensitivity)[[model_name]]
    
    print(testUniformity(res, plot = FALSE))
    print(testDispersion(res, plot = FALSE))
    print(testZeroInflation(res, plot = FALSE))
  }
  
  cat("\n### PRIMARY MODEL OUTLIER TESTS ###\n")
  
  for (model_name in names(residuals_primary)) {
    cat("\n---", model_name, "---\n")
    print(testOutliers(residuals_primary[[model_name]],
                       type = "bootstrap", plot = FALSE))
  }
  
})

cat(model_diagnostics, sep = "\n")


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
  
  cat("\n--- Candidate distributions: all eligible groups ---\n")
  print(AIC(m_taxon_pois, m_taxon_nb1, m_taxon_nb2))
  
  cat("\n--- Full eligible NB2 model ---\n")
  print(summary(m_taxon_nb2))
  
  cat("\n--- Dispersion candidates: estimable groups only ---\n")
  print(AIC(m_taxon_estimable, m_taxon_disp_group,
            m_taxon_disp_method, m_taxon_disp_both, m_taxon_disp_fusilier))
  
  cat("\n--- Common-dispersion model ---\n")
  print(summary(m_taxon_estimable))
  
  cat("\n--- Primary model ---\n")
  print(summary(m_taxon))
  
  cat("\n--- Hypothesis tests ---\n")
  if ("taxon" %in% valid_models) print(drop1(m_taxon, test = "Chisq"))
  
})

cat(model_summaries, sep = "\n")


### 08. SAVE MODEL OUTPUTS ####

#### A. Model fits ####

saveRDS(
  c(primary_glms, list(
    community = m_community,
    community_disp = community_disp,
    community_disp_test = community_disp_test,
    community_nmds = community_nmds
  )),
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
writeLines(model_diagnostics, file.path(stats_dir, "model_diagnostics.txt"))
write_csv(model_checks, file.path(stats_dir, "model_convergence.csv"))

#### C. Primary model diagnostic plots ####

pdf(file.path(plots_dir, "diagnostics", "primary_model_diagnostics.pdf"),
    width = 10, height = 6)

tryCatch({
  
  for (model_name in names(residuals_primary)) {
    plot(residuals_primary[[model_name]], title = model_name)
  }
  
  if ("taxon" %in% names(residuals_primary)) {
    plotResiduals(residuals_primary$taxon,
                  model.frame(m_taxon)$fish_group)
    plotResiduals(residuals_primary$taxon,
                  model.frame(m_taxon)$method)
  }
  
  plot(community_disp)
  stressplot(community_nmds)
  
}, finally = dev.off())

#### D. Candidate model diagnostic plots ####

pdf(file.path(plots_dir, "diagnostics", "candidate_model_diagnostics.pdf"),
    width = 10, height = 6)

tryCatch({
  
  for (model_name in names(residuals_candidates)) {
    plot(residuals_candidates[[model_name]], title = model_name)
  }
  
}, finally = dev.off())

#### E. Sensitivity model diagnostic plots ####

pdf(file.path(plots_dir, "diagnostics", "sensitivity_model_diagnostics.pdf"),
    width = 10, height = 6)

tryCatch({
  
  for (model_name in names(residuals_sensitivity)) {
    plot(residuals_sensitivity[[model_name]], title = model_name)
  }
  
}, finally = dev.off())

#### F. Session information ####

writeLines(capture.output(sessionInfo()),
           file.path(stats_dir, "session_info.txt"))

#### G. Environment cleanup ####

rm(primary_glms, candidate_glms, sensitivity_glms,
   residuals_primary, residuals_candidates, residuals_sensitivity,
   model_summaries, model_diagnostics, valid_models, res, model_name)

cat("\nModel fitting and diagnostics complete. Outputs saved to:",
    analysis_dir, "\n")