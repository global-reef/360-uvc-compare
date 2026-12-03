### 01. SURVEY CHARACTERISTICS ####

#### A. Sampling effort ####

survey_summary <- fish_matched %>%
  distinct(survey_code, site, date, depth_m, visibility_m) %>%
  summarise(
    n_surveys = n(),
    n_sites = n_distinct(site),
    first_date = min(date),
    last_date = max(date),
    depth_mean = mean(depth_m),
    depth_sd = sd(depth_m),
    depth_min = min(depth_m),
    depth_max = max(depth_m),
    visibility_mean = mean(visibility_m),
    visibility_sd = sd(visibility_m),
    visibility_min = min(visibility_m),
    visibility_max = max(visibility_m)
  )

survey_observations <- fish_matched %>%
  group_by(method) %>%
  summarise(
    n_observations = n(),
    n_surveys = n_distinct(survey_code),
    n_abundance = sum(!is.na(total_abundance)),
    n_complete_taxa = sum(n_missing_groups == 0),
    n_damsels = sum(!is.na(damselcount)),
    .groups = "drop"
  )

print(survey_summary, width = Inf)
print(survey_observations)

write_csv(survey_summary, file.path(summaries_dir, "survey_summary.csv"))
write_csv(survey_observations, file.path(summaries_dir, "survey_observations.csv"))

#### B. Helpers ####

# EMMs evaluated at mean covariate values and zero-valued random effects.

get_emmeans <- function(model, component = "cond") {
  emmeans(model, ~method, component = component) %>%
    summary(type = "response", infer = c(TRUE, FALSE), adjust = "none") %>%
    as_tibble() %>%
    rename_with(~"estimate", any_of(c("response", "rate", "emmean"))) %>%
    rename(lower = asymp.LCL, upper = asymp.UCL) %>%
    select(method, estimate, SE, lower, upper)
}

# Pointwise confidence intervals; multiplicity adjustment applied to p-values.

summarise_contrasts <- function(contrasts, adjustment) {
  summary(contrasts, type = "response",
          infer = c(TRUE, TRUE), adjust = "none") %>%
    as_tibble() %>%
    mutate(
      p_adjusted = summary(contrasts, adjust = adjustment)$p.value,
      adjustment = adjustment
    ) %>%
    rename(lower = asymp.LCL, upper = asymp.UCL) %>%
    mutate(
      percent_change = (ratio - 1) * 100,
      percent_lower = (lower - 1) * 100,
      percent_upper = (upper - 1) * 100
    )
}

get_contrasts <- function(model, video_pairs = FALSE) {
  emm <- emmeans(model, ~method, component = "cond")
  
  primary <- contrast(emm, method = "trt.vs.ctrl", ref = 1) %>%
    summarise_contrasts("dunnettx") %>%
    mutate(comparison = "Video vs UVC")
  
  if (!video_pairs) return(primary)
  
  secondary <- pairs(emm[as.data.frame(emm)$method %in% video_methods, ]) %>%
    summarise_contrasts("tukey") %>%
    mutate(comparison = "Between video methods")
  
  bind_rows(primary, secondary)
}

# Likelihood ratio tests of conditional fixed effects.

get_model_tests <- function(model) {
  drop1(model, test = "Chisq") %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    as_tibble() %>%
    filter(term != "<none>") %>%
    transmute(term, df = Df, AIC, chi_square = LRT, p.value = `Pr(>Chi)`)
}

# Mean diver count provides the descriptive UVC reference.
# Retain individual diver observations for GLMM inference.

get_paired_counts <- function(data, response) {
  data %>%
    transmute(survey_code, site, method_original,
              abundance = .data[[response]]) %>%
    pivot_wider(names_from = method_original, values_from = abundance) %>%
    mutate(UVC = (BuddyA + BuddyB) / 2) %>%
    pivot_longer(all_of(video_methods), names_to = "method", values_to = "video") %>%
    rename(uvc = UVC) %>%
    filter(!is.na(uvc), !is.na(video)) %>%
    mutate(
      method = factor(method, levels = video_methods),
      signed_error = video - uvc,
      absolute_error = abs(signed_error),
      relative_error = if_else(uvc > 0, signed_error / uvc * 100, NA_real_)
    )
}

summarise_agreement <- function(data) {
  data %>%
    summarise(
      n_pairs = n(),
      n_reference_positive = sum(uvc > 0),
      reference_mean = mean(uvc),
      video_mean = mean(video),
      pooled_ratio = sum(video) / sum(uvc),
      mean_signed_error = mean(signed_error),
      sd_signed_error = sd(signed_error),
      median_signed_error = median(signed_error),
      mean_absolute_error = mean(absolute_error),
      median_absolute_error = median(absolute_error),
      mean_relative_error = mean(relative_error, na.rm = TRUE),
      median_relative_error = median(relative_error, na.rm = TRUE),
      relative_error_q25 = quantile(relative_error, 0.25, na.rm = TRUE),
      relative_error_q75 = quantile(relative_error, 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(across(where(is.numeric), ~replace(.x, !is.finite(.x), NA_real_)))
}

# Descriptive inter-diver variability

get_diver_agreement <- function(paired_data) {
  paired_data %>%
    distinct(survey_code, BuddyA, BuddyB) %>%
    filter(!is.na(BuddyA), !is.na(BuddyB)) %>%
    summarise(
      n_pairs = n(),
      mean_signed_difference = mean(BuddyB - BuddyA),
      mean_absolute_difference = mean(abs(BuddyB - BuddyA)),
      median_absolute_difference = median(abs(BuddyB - BuddyA)),
      max_absolute_difference = max(abs(BuddyB - BuddyA)),
      median_signed_difference = median(BuddyB - BuddyA),
      absolute_difference_q25 = quantile(abs(BuddyB - BuddyA), 0.25),
      absolute_difference_q75 = quantile(abs(BuddyB - BuddyA), 0.75)
    )
}


### 02. GENERAL FISH ABUNDANCE ####

#### A. Observed abundance ####

abundance_observed <- fish_matched %>%
  group_by(method) %>%
  summarise(
    n = sum(!is.na(total_abundance)),
    mean = mean(total_abundance, na.rm = TRUE),
    sd = sd(total_abundance, na.rm = TRUE),
    median = median(total_abundance, na.rm = TRUE),
    q25 = quantile(total_abundance, 0.25, na.rm = TRUE),
    q75 = quantile(total_abundance, 0.75, na.rm = TRUE),
    minimum = min(total_abundance, na.rm = TRUE),
    maximum = max(total_abundance, na.rm = TRUE),
    n_zero = sum(total_abundance == 0, na.rm = TRUE),
    total = sum(total_abundance, na.rm = TRUE),
    .groups = "drop"
  )

#### B. Model estimates and hypothesis tests ####

abundance_emmeans <- get_emmeans(m_abundance)
abundance_tests <- get_model_tests(m_abundance)

#### C. Method contrasts ####

abundance_contrasts <- get_contrasts(m_abundance, video_pairs = TRUE)

#### D. Paired abundance agreement ####

abundance_paired <- get_paired_counts(fish_matched, "total_abundance")

abundance_agreement <- abundance_paired %>%
  group_by(method) %>%
  summarise_agreement()

abundance_diver_agreement <- get_diver_agreement(abundance_paired)

#### E. Sensitivity analyses ####

abundance_sensitivity <- list(
  Primary = m_abundance,
  Replication = m_abundance_rep,
  Exclude_fusilier = m_abundance_no_fusilier,
  Complete_taxa = m_abundance_complete
) %>%
  map_dfr(get_contrasts, .id = "model")

#### F. Save results ####

print(abundance_observed)
print(abundance_emmeans)
print(abundance_tests)
print(abundance_contrasts, width = Inf)
print(abundance_agreement, width = Inf)
print(abundance_diver_agreement)
print(abundance_sensitivity, n = Inf, width = Inf)

write_csv(abundance_observed, file.path(abundance_summary_dir, "abundance_observed.csv"))
write_csv(abundance_emmeans, file.path(abundance_summary_dir, "abundance_emmeans.csv"))
write_csv(abundance_tests, file.path(abundance_summary_dir, "abundance_tests.csv"))
write_csv(abundance_contrasts, file.path(abundance_summary_dir, "abundance_contrasts.csv"))
write_csv(abundance_agreement, file.path(abundance_summary_dir, "abundance_agreement.csv"))
write_csv(abundance_diver_agreement, file.path(abundance_summary_dir, "abundance_diver_agreement.csv"))
write_csv(abundance_sensitivity, file.path(abundance_summary_dir, "abundance_sensitivity.csv"))

### 03. ASSEMBLAGE COMPOSITION ####

#### A. Overall assemblage tests ####

assemblage_tests <- list(
  Primary = m_community,
  Raw_abundance = m_community_raw,
  Smaller_dummy = m_community_dummy,
  Relative_abundance = m_community_relative
) %>%
  map_dfr(function(x) {
    as.data.frame(x) %>%
      rownames_to_column("term") %>%
      filter(term == "method") %>%
      transmute(df = Df, R2, pseudo_F = F, p.value = `Pr(>F)`)
  }, .id = "analysis")

#### B. Pairwise PERMANOVA ####

# Preserve pairing and the primary transformation for every comparison.

assemblage_pairwise <- combn(methods, 2, simplify = FALSE) %>%
  map_dfr(function(pair) {
    dat <- community_data %>% filter(method %in% pair) %>% droplevels()
    dist <- vegdist(cbind(sqrt(as.matrix(dat[fish_groups])), dummy = 1),
                    method = "bray")
    perm <- how(nperm = 9999, blocks = dat$survey_code)
    
    adonis2(dist ~ survey_code + method, data = dat,
            permutations = perm, by = "margin") %>%
      as.data.frame() %>%
      rownames_to_column("term") %>%
      filter(term == "method") %>%
      transmute(
        method_1 = pair[1], method_2 = pair[2],
        df = Df, R2, pseudo_F = F, p.value = `Pr(>F)`
      )
  }) %>%
  mutate(p_adjusted = p.adjust(p.value, method = "holm"))

#### C. Multivariate dispersion ####

assemblage_dispersion_test <- community_disp_test$tab %>%
  as.data.frame() %>%
  rownames_to_column("term") %>%
  as_tibble() %>%
  filter(term == "Groups") %>%
  transmute(df = Df, F = F, p.value = `Pr(>F)`)

assemblage_dispersion <- community_data %>%
  mutate(distance = community_disp$distances) %>%
  group_by(method) %>%
  summarise(
    n = n(),
    mean_distance = mean(distance),
    sd_distance = sd(distance),
    median_distance = median(distance),
    .groups = "drop"
  )

#### D. Paired assemblage agreement ####

# Compare each video assemblage with the mean UVC assemblage.
# Use identical transformation and zero adjustment to the primary PERMANOVA.

assemblage_paired <- community_data %>%
  group_by(survey_code) %>%
  group_modify(~{
    mat <- sqrt(as.matrix(.x[fish_groups]))
    rownames(mat) <- as.character(.x$method)
    dist <- as.matrix(vegdist(cbind(mat, dummy = 1), method = "bray"))
    
    tibble(method = video_methods, dissimilarity = dist[video_methods, "UVC"])
  }) %>%
  ungroup()

# Inter-diver dissimilarity provides a descriptive reference for natural
# disagreement between simultaneous visual censuses.

assemblage_diver <- fish_matched %>%
  filter(method == "UVC", n_missing_groups == 0) %>%
  group_by(survey_code) %>%
  group_modify(~{
    mat <- sqrt(as.matrix(.x[fish_groups]))
    tibble(
      method = "UVC inter-diver",
      dissimilarity = as.numeric(vegdist(cbind(mat, dummy = 1), method = "bray"))
    )
  }) %>%
  ungroup()

assemblage_agreement <- bind_rows(assemblage_paired, assemblage_diver) %>%
  group_by(method) %>%
  summarise(
    n = n(),
    mean = mean(dissimilarity),
    sd = sd(dissimilarity),
    median = median(dissimilarity),
    q25 = quantile(dissimilarity, 0.25),
    q75 = quantile(dissimilarity, 0.75),
    .groups = "drop"
  )

#### E. Observed fish-group richness ####

assemblage_richness <- community_data %>%
  mutate(richness = rowSums(pick(all_of(fish_groups)) > 0)) %>%
  group_by(method) %>%
  summarise(
    n = n(),
    mean = mean(richness),
    sd = sd(richness),
    median = median(richness),
    minimum = min(richness),
    maximum = max(richness),
    .groups = "drop"
  )

# Averaged UVC assemblage richness represents groups detected by either diver.

#### F. NMDS scores ####

assemblage_scores <- scores(community_nmds, display = "sites") %>%
  as.data.frame() %>%
  as_tibble() %>%
  bind_cols(select(community_data, survey_code, site, method))

assemblage_ordination <- tibble(
  n_assemblages = nrow(community_data),
  n_surveys = n_distinct(community_data$survey_code),
  dimensions = 2,
  stress = community_nmds$stress
)

#### G. Save results ####

print(assemblage_tests)
print(assemblage_pairwise)
print(assemblage_dispersion_test)
print(assemblage_dispersion)
print(assemblage_agreement)
print(assemblage_richness)
print(assemblage_ordination)

write_csv(assemblage_tests, file.path(assemblage_summary_dir, "assemblage_tests.csv"))
write_csv(assemblage_pairwise, file.path(assemblage_summary_dir, "assemblage_pairwise.csv"))
write_csv(assemblage_dispersion_test, file.path(assemblage_summary_dir, "assemblage_dispersion_test.csv"))
write_csv(assemblage_dispersion, file.path(assemblage_summary_dir, "assemblage_dispersion.csv"))
write_csv(assemblage_agreement, file.path(assemblage_summary_dir, "assemblage_agreement.csv"))
write_csv(assemblage_richness, file.path(assemblage_summary_dir, "assemblage_richness.csv"))
write_csv(assemblage_scores, file.path(assemblage_summary_dir, "assemblage_scores.csv"))
write_csv(assemblage_ordination, file.path(assemblage_summary_dir, "assemblage_ordination.csv"))
### 04. TAXON-SPECIFIC BIASES ####

#### A. Paired taxon data ####

taxon_paired <- fish_long %>%
  filter(!is.na(abundance)) %>%
  group_by(fish_group) %>%
  group_modify(~get_paired_counts(.x, "abundance")) %>%
  ungroup()

#### B. Taxon-specific detection ####

# UVC-positive surveys are those in which either diver recorded the group.
# Video-only observations are disagreements, not necessarily false positives.

taxon_detection <- taxon_paired %>%
  group_by(fish_group, method) %>%
  summarise(
    n_surveys = n(),
    n_uvc_positive = sum(uvc > 0),
    n_video_positive = sum(video > 0),
    n_both_positive = sum(uvc > 0 & video > 0),
    n_missed = sum(uvc > 0 & video == 0),
    n_video_only = sum(uvc == 0 & video > 0),
    n_both_zero = sum(uvc == 0 & video == 0),
    uvc_occurrence = n_uvc_positive / n_surveys,
    video_occurrence = n_video_positive / n_surveys,
    detection = if_else(n_uvc_positive > 0,
                        n_both_positive / n_uvc_positive, NA_real_),
    missed_fraction = if_else(n_uvc_positive > 0,
                              n_missed / n_uvc_positive, NA_real_),
    .groups = "drop"
  )

#### C. Taxon-specific abundance agreement ####

taxon_agreement <- taxon_paired %>%
  group_by(fish_group, method) %>%
  summarise_agreement() %>%
  left_join(
    taxon_paired %>%
      group_by(fish_group, method) %>%
      summarise(
        n_both_positive = sum(uvc > 0 & video > 0),
        positive_ratio = sum(video[uvc > 0 & video > 0]) /
          sum(uvc[uvc > 0 & video > 0]),
        positive_signed_error = mean(signed_error[uvc > 0 & video > 0]),
        .groups = "drop"
      ),
    by = c("fish_group", "method")
  ) %>%
  mutate(across(where(is.numeric), ~replace(.x, !is.finite(.x), NA_real_)))

#### D. Taxon-specific estimated means ####

taxon_valid <- m_taxon[paste0("taxon_", names(m_taxon)) %in% valid_models]

taxon_emmeans <- map_dfr(taxon_valid, get_emmeans, .id = "fish_group") %>%
  mutate(fish_group = factor(fish_group, levels = fish_groups))

#### E. Taxon-specific abundance contrasts ####

# Retain within-taxon Dunnett and across-taxon BH adjustments.
# Global FDR is applied to the three primary contrasts per fish group.

taxon_contrasts <- map_dfr(taxon_valid, get_contrasts, .id = "fish_group") %>%
  mutate(
    fish_group = factor(fish_group, levels = fish_groups),
    method = factor(str_remove(as.character(contrast), " / UVC$"),
                    levels = video_methods),
    p_fdr = p.adjust(p.value, method = "BH")
  )

#### F. Taxon model sensitivity ####

# Compare selected fits against valid, non-singular candidate structures.

taxon_sensitivity <- imap_dfr(m_taxon_candidates, function(models, candidate) {
  eligible <- taxon_selection %>%
    filter(.data$candidate == .env$candidate,
           convergence == 0, positive_hessian, !singular) %>%
    pull(fish_group)
  
  map_dfr(models[eligible], get_contrasts, .id = "fish_group") %>%
    mutate(model = candidate)
})

if ("taxon_combined" %in% valid_models) {
  taxon_sensitivity <- bind_rows(
    taxon_sensitivity,
    emmeans(m_taxon_combined, ~method | fish_group) %>%
      contrast(method = "trt.vs.ctrl", ref = 1) %>%
      summarise_contrasts("dunnettx") %>%
      mutate(model = "Combined_NB2", comparison = "Video vs UVC")
  )
}

taxon_sensitivity <- taxon_sensitivity %>%
  group_by(model) %>%
  mutate(p_fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  mutate(
    fish_group = factor(fish_group, levels = fish_groups),
    method = factor(str_remove(as.character(contrast), " / UVC$"),
                    levels = video_methods)
  )

#### G. Damselfish abundance ####

# Separate two-minute count protocol.
# Expected abundance incorporates zero inflation.
# Ratio contrasts use the conditional component because the common
# intercept-only zero-inflation probability cancels in method ratios.

damsel_observed <- fish_matched %>%
  group_by(method) %>%
  summarise(
    n = sum(!is.na(damselcount)),
    mean = mean(damselcount, na.rm = TRUE),
    sd = sd(damselcount, na.rm = TRUE),
    median = median(damselcount, na.rm = TRUE),
    q25 = quantile(damselcount, 0.25, na.rm = TRUE),
    q75 = quantile(damselcount, 0.75, na.rm = TRUE),
    minimum = min(damselcount, na.rm = TRUE),
    maximum = max(damselcount, na.rm = TRUE),
    n_zero = sum(damselcount == 0, na.rm = TRUE),
    .groups = "drop"
  )

damsel_emmeans <- get_emmeans(m_damsel, component = "response")
damsel_tests <- get_model_tests(m_damsel)
damsel_contrasts <- get_contrasts(m_damsel, video_pairs = TRUE)

damsel_paired <- get_paired_counts(fish_matched, "damselcount")

damsel_agreement <- damsel_paired %>%
  group_by(method) %>%
  summarise_agreement()

damsel_diver_agreement <- get_diver_agreement(damsel_paired)

damsel_sensitivity <- list(
  Primary = m_damsel,
  Survey_only = m_damsel_zidisp,
  Replication = m_damsel_rep
) %>%
  map_dfr(get_contrasts, .id = "model")

#### Abundance discrepancy decomposition ####

taxon_decomposition <- bind_rows(
  taxon_paired,
  damsel_paired %>% mutate(fish_group = "damselfish")
) %>%
  filter(!is.na(uvc), !is.na(video)) %>%
  group_by(fish_group, method) %>%
  summarise(
    n_surveys = n(),
    n_uvc_positive = sum(uvc > 0),
    total_uvc = sum(uvc),
    total_video = sum(video),
    missed = -sum(uvc[video == 0]),
    joint_lower = sum(pmin(video - uvc, 0)[uvc > 0 & video > 0]),
    joint_higher = sum(pmax(video - uvc, 0)[uvc > 0 & video > 0]),
    video_only = sum(video[uvc == 0]),
    net_difference = total_video - total_uvc,
    .groups = "drop"
  ) %>%
  filter(total_uvc > 0) %>%
  mutate(across(c(missed, joint_lower, joint_higher, video_only, net_difference),
                ~.x / total_uvc * 100))


write_csv(taxon_decomposition,
          file.path(taxon_summary_dir, "taxon_abundance_decomposition.csv"))


#### H. Save results ####

print(taxon_detection, n = Inf, width = Inf)
print(taxon_agreement, n = Inf, width = Inf)
print(taxon_emmeans, n = Inf)
print(taxon_contrasts, n = Inf, width = Inf)

print(damsel_observed)
print(damsel_emmeans)
print(damsel_tests)
print(damsel_contrasts, width = Inf)
print(damsel_agreement, width = Inf)
print(damsel_diver_agreement)
print(damsel_sensitivity, n = Inf, width = Inf)

write_csv(taxon_detection, file.path(taxon_summary_dir, "taxon_detection.csv"))
write_csv(taxon_agreement, file.path(taxon_summary_dir, "taxon_agreement.csv"))
write_csv(taxon_emmeans, file.path(taxon_summary_dir, "taxon_emmeans.csv"))
write_csv(taxon_contrasts, file.path(taxon_summary_dir, "taxon_contrasts.csv"))
write_csv(taxon_sensitivity, file.path(taxon_summary_dir, "taxon_sensitivity.csv"))

write_csv(damsel_observed, file.path(taxon_summary_dir, "damsel_observed.csv"))
write_csv(damsel_emmeans, file.path(taxon_summary_dir, "damsel_emmeans.csv"))
write_csv(damsel_tests, file.path(taxon_summary_dir, "damsel_tests.csv"))
write_csv(damsel_contrasts, file.path(taxon_summary_dir, "damsel_contrasts.csv"))
write_csv(damsel_agreement, file.path(taxon_summary_dir, "damsel_agreement.csv"))
write_csv(damsel_diver_agreement, file.path(taxon_summary_dir, "damsel_diver_agreement.csv"))
write_csv(damsel_sensitivity, file.path(taxon_summary_dir, "damsel_sensitivity.csv"))

### 05. MANUSCRIPT TABLES ####

#### A. Shared formatting functions ####

format_ci <- function(estimate, lower, upper, digits = 2) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f–%.", digits, "f)"),
          estimate, lower, upper)
}

format_p <- function(p) {
  if_else(is.na(p), NA_character_,
          if_else(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

format_taxon <- function(x) str_to_sentence(str_replace_all(x, "_", " "))

#### B. General abundance and damselfish comparisons ####

table_abundance <- bind_rows(
  General_fish = abundance_contrasts,
  Damselfish = damsel_contrasts,
  .id = "response"
) %>%
  transmute(
    Response = format_taxon(response),
    Comparison = contrast,
    `Abundance ratio (95% CI)` = format_ci(ratio, lower, upper),
    `Change (%)` = round(percent_change, 1),
    `Adjusted p` = format_p(p_adjusted)
  )

write_csv(table_abundance,
          file.path(tables_dir, "manuscript", "abundance_comparisons.csv"))

#### C. Sampling effort ####

table_effort <- fish_matched %>%
  distinct(survey_code, site, depth_m, visibility_m) %>%
  group_by(site) %>%
  summarise(
    Surveys = n(),
    `Depth (m)` = sprintf("%.0f–%.0f", min(depth_m), max(depth_m)),
    `Visibility (m)` = sprintf("%.0f–%.0f", min(visibility_m), max(visibility_m)),
    .groups = "drop"
  ) %>%
  rename(Site = site)

write_csv(table_effort,
          file.path(tables_dir, "supplementary", "survey_effort.csv"))

#### D. Model specifications and diagnostics ####

table_model_diagnostics <- model_diagnostics %>%
  filter(role == "primary") %>%
  transmute(
    Response = format_taxon(str_remove(model, "^taxon_")),
    Distribution = case_when(
      model == "abundance" ~ "NB2",
      model == "damsel" ~ "Zero-inflated NB2",
      TRUE ~ if_else(
        str_remove(model, "^taxon_") %in%
          taxon_specs$fish_group[str_detect(taxon_specs$model, "^Poisson")],
        "Poisson", "NB2"
      )
    ),
    `Random effects` = case_when(
      model %in% c("abundance", "damsel") ~ "Site + survey",
      str_remove(model, "^taxon_") %in%
        taxon_specs$fish_group[str_detect(taxon_specs$model, "_site$")] ~ "Site + survey",
      TRUE ~ "Survey"
    ),
    AIC = round(AIC, 2),
    `Uniformity p` = format_p(uniformity_p),
    `Dispersion ratio` = round(dispersion_ratio, 3),
    `Dispersion p` = format_p(dispersion_p),
    `Zero ratio` = round(zero_ratio, 3),
    `Zero frequency p` = format_p(zero_inflation_p)
  )

write_csv(table_model_diagnostics,
          file.path(tables_dir, "supplementary", "model_diagnostics.csv"))

#### E. Assemblage pairwise comparisons ####

table_assemblage <- assemblage_pairwise %>%
  transmute(
    `Method 1` = method_1,
    `Method 2` = method_2,
    `Pseudo-F` = round(pseudo_F, 2),
    `R² (%)` = round(R2 * 100, 2),
    `Adjusted p` = format_p(p_adjusted)
  )

write_csv(table_assemblage,
          file.path(tables_dir, "supplementary", "assemblage_comparisons.csv"))

#### F. Taxon-specific detection and observed abundance ####

table_taxon_detection <- taxon_detection %>%
  left_join(
    select(taxon_agreement, fish_group, method, pooled_ratio,
           positive_ratio, median_relative_error),
    by = c("fish_group", "method")
  ) %>%
  transmute(
    `Fish group` = format_taxon(fish_group),
    Method = method,
    Surveys = n_surveys,
    `UVC occurrence` = n_uvc_positive,
    `Video occurrence` = n_video_positive,
    `Paired detection (%)` = round(detection * 100, 1),
    `Missed detections` = n_missed,
    `Video-only detections` = n_video_only,
    `Pooled abundance ratio` = round(pooled_ratio, 2),
    `Positive paired ratio` = round(positive_ratio, 2),
    `Median relative error (%)` = round(median_relative_error, 1)
  )

write_csv(table_taxon_detection,
          file.path(tables_dir, "supplementary", "taxon_detection_agreement.csv"))

#### G. Taxon-specific abundance contrasts ####

table_taxon_contrasts <- taxon_contrasts %>%
  transmute(
    `Fish group` = format_taxon(fish_group),
    Method = method,
    `Abundance ratio (95% CI)` = format_ci(ratio, lower, upper),
    `Change (%)` = round(percent_change, 1),
    `Within-taxon adjusted p` = format_p(p_adjusted),
    `Global FDR p` = format_p(p_fdr)
  )

write_csv(table_taxon_contrasts,
          file.path(tables_dir, "supplementary", "taxon_abundance_contrasts.csv"))

#### H. Taxon-specific abundance ratios: manuscript table ####

table_taxon_ratios <- bind_rows(
  taxon_contrasts %>% mutate(p_plot = p_fdr),
  damsel_contrasts %>%
    filter(comparison == "Video vs UVC") %>%
    mutate(fish_group = "damselfish", p_plot = p_adjusted)
) %>%
  mutate(
    fish_group = factor(fish_group, levels = c("damselfish", fish_groups)),
    method = factor(str_remove(contrast, " / UVC$"), levels = video_methods),
    result = sprintf("%.0f (%.0f–%.0f)%s",
                     ratio * 100, lower * 100, upper * 100,
                     if_else(p_plot < 0.05, " *", ""))
  ) %>%
  arrange(fish_group, method) %>%
  transmute(
    Taxon = unname(taxon_scientific[as.character(fish_group)]),
    method, result
  ) %>%
  pivot_wider(names_from = method, values_from = result)

print(table_taxon_ratios, n = Inf, width = Inf)

write_csv(table_taxon_ratios,
          file.path(tables_dir, "manuscript", "taxon_abundance_ratios.csv"))

cat("\nResults summaries and manuscript tables saved to:",
    analysis_dir, "\n")