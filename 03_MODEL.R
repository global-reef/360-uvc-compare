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

#### B. Taxon eligibility ####

# Eligibility depends on UVC occurrence, not video performance.
taxon_eligibility <- fish_long %>%
  filter(method == "UVC", !is.na(abundance)) %>%
  group_by(survey_code, fish_group) %>%
  summarise(present = any(abundance > 0), .groups = "drop") %>%
  group_by(fish_group) %>%
  summarise(
    n_surveys = n(),
    n_present = sum(present),
    occurrence = mean(present),
    eligible = occurrence >= 0.10,
    .groups = "drop"
  ) %>%
  left_join(
    taxon_audit %>%
      group_by(fish_group) %>%
      summarise(all_methods_positive = all(n_positive > 0), .groups = "drop"),
    by = "fish_group"
  )

taxon_eligibility %>% print(n = Inf)
taxon_eligibility %>% filter(eligible, !all_methods_positive)

taxon_data <- fish_long %>%
  filter(!is.na(abundance)) %>%
  semi_join(filter(taxon_eligibility, eligible), by = "fish_group") %>%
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

AIC(m_abundance_pois, m_abundance_nb1, m_abundance_nb2)

#### B. Primary model ####

# NB2 provisionally accommodates increasing variance with abundance.
m_abundance <- m_abundance_nb2

summary(m_abundance)
drop1(m_abundance, test = "Chisq")
VarCorr(m_abundance)

#### C. Within-method replication sensitivity ####

# Account for additional covariance between diver counts within surveys.
m_abundance_rep <- update(m_abundance, . ~ . + (1 | survey_code:method))

AIC(m_abundance, m_abundance_rep)
summary(m_abundance_rep)
VarCorr(m_abundance_rep)

#### D. Fusilier exclusion sensitivity ####

m_abundance_no_fusilier <- update(
  m_abundance, abundance_no_fusilier ~ .,
  data = fish_matched %>%
    mutate(abundance_no_fusilier = rowSums(
      pick(all_of(setdiff(fish_groups, "fusilier"))), na.rm = TRUE))
)

summary(m_abundance_no_fusilier)
drop1(m_abundance_no_fusilier, test = "Chisq")

#### E. Complete taxonomic coverage sensitivity ####

m_abundance_complete <- update(
  m_abundance, data = filter(fish_matched, n_missing_groups == 0)
)

summary(m_abundance_complete)
drop1(m_abundance_complete, test = "Chisq")

### 03. DAMSELFISH ABUNDANCE ####

#### A. Candidate models ####

m_damsel_pois <- glmmTMB(
  damselcount ~ method + depth_m + visibility_m +
    (1 | site) + (1 | survey_code),
  family = poisson, data = fish_matched
)

m_damsel_nb1 <- update(m_damsel_pois, family = nbinom1())
m_damsel_nb2 <- update(m_damsel_pois, family = nbinom2())

AIC(m_damsel_pois, m_damsel_nb1, m_damsel_nb2)
##### Additional candidate models ####

# Verify recorded zeros before modelling excess zero counts.
fish_matched %>%
  filter(damselcount == 0) %>%
  select(survey_code, site, method, researcher, damselcount)

# Site-level variance is negligible in the initial NB2 model.
m_damsel_nosite <- update(m_damsel_nb2, . ~ . - (1 | site))

m_damsel_zi <- update(m_damsel_nosite, ziformula = ~1)
m_damsel_disp <- update(m_damsel_nosite, dispformula = ~method)
m_damsel_zidisp <- update(m_damsel_zi, dispformula = ~method)

AIC(m_damsel_nb2, m_damsel_nosite, m_damsel_zi,
    m_damsel_disp, m_damsel_zidisp)

#### B. Primary model ####

m_damsel <- m_damsel_nb2

summary(m_damsel)
drop1(m_damsel, test = "Chisq")
VarCorr(m_damsel)

#### C. Within-method replication sensitivity ####

m_damsel_rep <- update(m_damsel, . ~ . + (1 | survey_code:method))

AIC(m_damsel, m_damsel_rep)
summary(m_damsel_rep)
VarCorr(m_damsel_rep)

### 04. ASSEMBLAGE COMPOSITION ####

#### A. Multivariate dispersion ####

community_disp <- betadisper(
  community_dist, community_data$method,
  bias.adjust = TRUE, add = "lingoes"
)

permutest(community_disp, permutations = community_perm)

#### B. Primary model ####

# Survey identity removes between-survey variation.
# Restricted permutations preserve the paired sampling design.

m_community <- adonis2(
  community_dist ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

m_community

#### C. Sensitivity analyses ####

# Assess the influence of dominant fish groups and zero adjustment.

community_dist_raw <- vegdist(cbind(community_matrix, dummy = 1), method = "bray")

m_community_raw <- adonis2(
  community_dist_raw ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

community_dist_dummy <- vegdist(
  cbind(sqrt(community_matrix), dummy = 0.1), method = "bray"
)

m_community_dummy <- adonis2(
  community_dist_dummy ~ survey_code + method,
  data = community_data, permutations = community_perm,
  by = "margin"
)

# Standardise non-empty assemblages independently of total abundance.
# Represent empty assemblages as a distinct dummy category.

community_relative <- community_matrix / pmax(rowSums(community_matrix), 1)
community_relative <- cbind(community_relative, empty = as.numeric(rowSums(community_matrix) == 0))

m_community_relative <- adonis2(
  community_relative ~ survey_code + method,
  data = community_data, permutations = community_perm,
  method = "bray", by = "margin"
)

m_community_raw
m_community_dummy
m_community_relative

#### D. Ordination ####

community_nmds <- metaMDS(community_dist, k = 2, trymax = 200, trace = FALSE)

community_nmds

permutest(community_disp, permutations = community_perm)

community_data %>%
  mutate(distance_to_centroid = community_disp$distances) %>%
  group_by(method) %>%
  summarise(mean_distance = mean(distance_to_centroid))

### 05. TAXON-SPECIFIC ABUNDANCE ####

#### A. Candidate models ####

m_taxon_pois <- glmmTMB(
  abundance ~ method * fish_group + depth_m + visibility_m +
    (1 | site) + (1 | survey_code) +
    (1 | survey_code:fish_group) + (1 | observation_id),
  family = poisson, data = taxon_data
)

m_taxon_nb1 <- update(m_taxon_pois, family = nbinom1())
m_taxon_nb2 <- update(m_taxon_pois, family = nbinom2())

AIC(m_taxon_pois, m_taxon_nb1, m_taxon_nb2)

#### B. Primary model ####

# Initially retain all ecologically eligible fish groups.
# Assess estimability before conducting taxon-specific contrasts.

m_taxon <- m_taxon_nb2

summary(m_taxon)
VarCorr(m_taxon)

#### C. Interaction test ####

if (isTRUE(m_taxon$sdr$pdHess) && m_taxon$fit$convergence == 0) {
  drop1(m_taxon, test = "Chisq")
}

#### D. Statistical estimability ####

# Assess a reduced model if entirely zero method combinations
# prevent reliable estimation of the full interaction.

taxon_eligibility %>% filter(eligible, !all_methods_positive)

taxon_data_estimable <- taxon_data %>%
  semi_join(filter(taxon_eligibility, all_methods_positive), by = "fish_group") %>%
  droplevels()

m_taxon_estimable <- update(m_taxon, data = taxon_data_estimable)

summary(m_taxon_estimable)
VarCorr(m_taxon_estimable)

##### Alternative dispersion structures #####

m_taxon_disp_group <- update(m_taxon_estimable, dispformula = ~fish_group)
m_taxon_disp_method <- update(m_taxon_estimable, dispformula = ~method)
m_taxon_disp_both <- update(m_taxon_estimable, dispformula = ~fish_group + method)

AIC(m_taxon_estimable, m_taxon_disp_group,
    m_taxon_disp_method, m_taxon_disp_both)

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
  damsel_nosite = m_damsel_nosite,
  damsel_zi = m_damsel_zi,
  damsel_disp = m_damsel_disp,
  damsel_zidisp = m_damsel_zidisp,
  taxon_pois = m_taxon_pois,
  taxon_nb1 = m_taxon_nb1,
  taxon_disp_group = m_taxon_disp_group,
  taxon_disp_method = m_taxon_disp_method,
  taxon_disp_both = m_taxon_disp_both
)

sensitivity_glms <- list(
  abundance_rep = m_abundance_rep,
  abundance_no_fusilier = m_abundance_no_fusilier,
  abundance_complete = m_abundance_complete,
  damsel_rep = m_damsel_rep,
  taxon_estimable = m_taxon_estimable
)

#### B. Convergence and singularity ####

model_checks <- map_dfr(
  c(primary_glms, candidate_glms, sensitivity_glms),
  function(x) {
    tibble(
      convergence = x$fit$convergence,
      positive_hessian = x$sdr$pdHess,
      singular = performance::check_singularity(x)
    )
  }, .id = "model"
)

print(model_checks, n = Inf)

# Non-converged models are retained for audit but not used for inference.

valid_models <- model_checks %>%
  filter(convergence == 0, positive_hessian) %>%
  pull(model)

#### C. Collinearity ####

map(primary_glms[intersect(names(primary_glms), valid_models)],
    performance::check_collinearity)

#### D. Simulated residual diagnostics ####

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

for (model_name in names(c(residuals_primary, residuals_candidates, residuals_sensitivity))) {
  cat("\n", model_name, "\n")
  res <- c(residuals_primary, residuals_candidates, residuals_sensitivity)[[model_name]]
  print(testDispersion(res, plot = FALSE))
  print(testUniformity(res, plot = FALSE))
  print(testZeroInflation(res, plot = FALSE))
}

#### E. Primary model outliers ####

map(residuals_primary, testOutliers, type = "bootstrap", plot = FALSE)

### 07. SAVE MODEL OUTPUTS ####

#### A. Model fits ####

saveRDS(
  c(primary_glms, list(
    community = m_community,
    community_disp = community_disp,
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

write_csv(taxon_eligibility, file.path(eda_dir, "taxon_eligibility.csv"))
write_csv(model_checks, file.path(stats_dir, "model_convergence.csv"))

#### B. Primary model diagnostics ####

pdf(file.path(plots_dir, "diagnostics", "primary_model_diagnostics.pdf"),
    width = 10, height = 6)

for (model_name in names(residuals_primary)) {
  plot(residuals_primary[[model_name]], title = model_name)
}

plot(community_disp)
stressplot(community_nmds)

dev.off()

#### C. Sensitivity model diagnostics ####

pdf(file.path(plots_dir, "diagnostics", "sensitivity_model_diagnostics.pdf"),
    width = 10, height = 6)

for (model_name in names(residuals_sensitivity)) {
  plot(residuals_sensitivity[[model_name]], title = model_name)
}


#### D. Candidate model diagnostics ####

pdf(file.path(plots_dir, "diagnostics", "candidate_model_diagnostics.pdf"),
    width = 10, height = 6)

for (model_name in names(residuals_candidates)) {
  plot(residuals_candidates[[model_name]], title = model_name)
}

dev.off()

#### E. Numerical model outputs ####

capture.output({
  cat("\n### CANDIDATE MODEL COMPARISONS ###\n")
  print(AIC(m_abundance_pois, m_abundance_nb1, m_abundance_nb2))
  print(AIC(m_damsel_pois, m_damsel_nb1, m_damsel_nb2))
  print(AIC(m_taxon_pois, m_taxon_nb1, m_taxon_nb2))
  print(AIC(m_damsel_nb2, m_damsel_nosite, m_damsel_zi,
            m_damsel_disp, m_damsel_zidisp))
  print(AIC(m_taxon_estimable, m_taxon_disp_group,
            m_taxon_disp_method, m_taxon_disp_both))
  
  cat("\n### PRIMARY MODEL SUMMARIES ###\n")
  for (model_name in names(primary_glms)) {
    cat("\n", model_name, "\n")
    print(summary(primary_glms[[model_name]]))
  }
  
  cat("\n### MULTIVARIATE ANALYSIS ###\n")
  print(m_community)
  print(community_nmds)
  print(permutest(community_disp, permutations = community_perm))
  
  cat("\n### SENSITIVITY MODELS ###\n")
  for (model_name in names(sensitivity_glms)) {
    cat("\n", model_name, "\n")
    print(summary(sensitivity_glms[[model_name]]))
  }
  print(m_community_raw)
  print(m_community_dummy)
  print(m_community_relative)
  
}, file = file.path(stats_dir, "model_summaries.txt"))


#### F. Numerical diagnostics ####

capture.output({
  print(model_checks, n = Inf)
  
  for (model_name in names(c(residuals_primary, residuals_candidates, residuals_sensitivity))) {
    cat("\n", model_name, "\n")
    res <- c(residuals_primary, residuals_candidates, residuals_sensitivity)[[model_name]]
    print(testDispersion(res, plot = FALSE))
    print(testUniformity(res, plot = FALSE))
    print(testZeroInflation(res, plot = FALSE))
  }
  
}, file = file.path(stats_dir, "model_diagnostics.txt"))

# rm(primary_glms, candidate_glms, sensitivity_glms,
#    residuals_primary, residuals_candidates, residuals_sensitivity,
#    valid_models, res, model_name)