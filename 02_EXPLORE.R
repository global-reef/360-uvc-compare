### 01. SURVEY CHARACTERISTICS ####

#### Survey effort ####

survey_effort <- fish_matched %>%
  group_by(site, depth_m) %>%
  summarise(
    n_surveys = n_distinct(survey_code),
    n_uvc = sum(method == "UVC"),
    n_video = sum(method != "UVC"),
    n_observations = n(),
    .groups = "drop"
  )

#### Environmental covariates ####

p_environment <- fish_matched %>%
  distinct(survey_code, site, depth_m, visibility_m) %>%
  ggplot(aes(depth_m, visibility_m, colour = site)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = "Depth (m)", y = "Visibility (m)", colour = "Site")


### 02. OVERALL ABUNDANCE ####

#### Abundance distributions ####

p_abundance_dist <- ggplot(fish_matched, aes(total_abundance, fill = method)) +
  geom_histogram(bins = 20, colour = "white", na.rm = TRUE) +
  facet_wrap(~ method, scales = "free_y") +
  scale_fill_manual(values = method_cols) +
  labs(x = "Total abundance", y = "Frequency") +
  theme(legend.position = "none")

#### UVC reference ####

# Average diver counts for descriptive agreement analyses only.
uvc_reference <- fish_matched %>%
  filter(method == "UVC") %>%
  arrange(survey_code, method_original) %>%
  group_by(survey_code) %>%
  summarise(
    uvc_abundance = mean(total_abundance),
    uvc_richness = mean(group_richness),
    diver_difference = diff(total_abundance),
    diver_abs_difference = abs(diver_difference),
    .groups = "drop"
  )

#### Preliminary method agreement ####

fish_agreement <- fish_matched %>%
  filter(method != "UVC") %>%
  left_join(uvc_reference, by = "survey_code") %>%
  mutate(
    signed_error = total_abundance - uvc_abundance,
    absolute_error = abs(signed_error),
    relative_error = if_else(uvc_abundance > 0,
                             signed_error / uvc_abundance * 100, NA_real_)
  )

p_agreement <- ggplot(fish_agreement, aes(uvc_abundance, total_abundance, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_point(size = 2.5, alpha = 0.8, na.rm = TRUE) +
  facet_wrap(~ method) +
  scale_colour_manual(values = method_cols) +
  coord_equal() +
  labs(x = "Mean UVC abundance", y = "Video abundance") +
  theme(legend.position = "none")

p_relative_error <- ggplot(fish_agreement, aes(method, relative_error, fill = method)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(outlier.shape = NA, alpha = 0.4, na.rm = TRUE) +
  geom_jitter(width = 0.1, alpha = 0.6, na.rm = TRUE) +
  scale_fill_manual(values = method_cols) +
  labs(x = NULL, y = "Signed relative error (%)") +
  theme(legend.position = "none")


### 03. ASSEMBLAGE COMPOSITION ####

#### Fish-group richness ####

p_richness <- ggplot(fish_matched, aes(method, group_richness, fill = method)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4, na.rm = TRUE) +
  geom_jitter(width = 0.1, alpha = 0.6, na.rm = TRUE) +
  scale_fill_manual(values = method_cols) +
  labs(x = NULL, y = "Fish-group richness") +
  theme(legend.position = "none")

#### Dominance of fish groups ####

p_composition <- fish_long %>%
  group_by(method, fish_group) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(method) %>%
  mutate(proportion = abundance / sum(abundance)) %>%
  ungroup() %>%
  ggplot(aes(fish_group, proportion, fill = method)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = method_cols) +
  scale_y_continuous(labels = scales::label_percent()) +
  coord_flip() +
  labs(x = NULL, y = "Proportion of recorded abundance", fill = "Method")


### 04. TAXON-SPECIFIC ABUNDANCE ####

#### A. Occurrence and sparsity ####

# Distinguish occurrence per observation from occurrence per survey.
# Survey-level UVC occurrence represents detection by either diver.

taxon_audit <- fish_long %>%
  group_by(fish_group, method) %>%
  summarise(
    n_valid = sum(!is.na(abundance)),
    n_positive = sum(abundance > 0, na.rm = TRUE),
    occurrence = n_positive / n_valid,
    n_surveys_valid = n_distinct(survey_code[!is.na(abundance)]),
    n_surveys_positive = n_distinct(survey_code[!is.na(abundance) & abundance > 0]),
    survey_occurrence = n_surveys_positive / n_surveys_valid,
    total = sum(abundance, na.rm = TRUE),
    mean = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  )

#### B. Taxon eligibility ####

# Ecological eligibility is independent of video performance.
# Entirely zero method combinations are flagged separately for estimability.

taxon_eligibility <- taxon_audit %>%
  filter(method == "UVC") %>%
  transmute(
    fish_group,
    n_surveys = n_surveys_valid,
    n_present = n_surveys_positive,
    occurrence = survey_occurrence,
    eligible = !is.na(occurrence) & occurrence >= 0.10
  ) %>%
  left_join(
    taxon_audit %>%
      group_by(fish_group) %>%
      summarise(all_methods_positive = all(n_positive > 0), .groups = "drop"),
    by = "fish_group"
  )

#### C. Occurrence heatmap ####

p_taxon_occurrence <- taxon_audit %>%
  mutate(fish_group = factor(fish_group, levels = rev(fish_groups))) %>%
  ggplot(aes(method, fish_group, fill = n_surveys_positive)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(
    label = n_surveys_positive,
    colour = n_surveys_positive > n_distinct(fish_matched$survey_code) * 0.65
  ), size = 3.5) +
  scale_fill_gradient(
    low = "#F2F2F2", high = "#288773",
    limits = c(0, n_distinct(fish_matched$survey_code)),
    name = "Surveys"
  ) +
  scale_colour_manual(values = c("FALSE" = "#333333", "TRUE" = "white"),
                      guide = "none") +
  scale_y_discrete(labels = ~ str_to_sentence(str_replace_all(.x, "_", " "))) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold"),
    legend.position = "right"
  )

#### D. Abundance distributions by fish group ####

p_taxon_dist <- ggplot(fish_long, aes(method, log1p(abundance), colour = method)) +
  geom_boxplot(outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1, na.rm = TRUE) +
  facet_wrap(~ fish_group, scales = "free_y") +
  scale_colour_manual(values = method_cols) +
  labs(x = NULL, y = "log(Abundance + 1)") +
  theme(
    legend.position = "bottom",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )


### 05. DAMSELFISH ABUNDANCE ####

p_damsel_dist <- ggplot(fish_matched, aes(method, log1p(damselcount), fill = method)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4, na.rm = TRUE) +
  geom_jitter(width = 0.1, alpha = 0.6, na.rm = TRUE) +
  scale_fill_manual(values = method_cols) +
  labs(x = NULL, y = "log(Damselfish abundance + 1)") +
  theme(legend.position = "none")


### 06. DESCRIPTIVE SUMMARIES ####

# Capture labelled summaries once for both console and text output.

eda_summaries <- capture.output({
  
  cat("\n### 01. SURVEY CHARACTERISTICS ###\n")
  
  fish_matched %>%
    summarise(
      n_surveys = n_distinct(survey_code),
      n_sites = n_distinct(site),
      n_observations = n(),
      date_start = min(date, na.rm = TRUE),
      date_end = max(date, na.rm = TRUE),
      depth_min = min(depth_m, na.rm = TRUE),
      depth_max = max(depth_m, na.rm = TRUE),
      vis_min = min(visibility_m, na.rm = TRUE),
      vis_max = max(visibility_m, na.rm = TRUE)
    ) %>% print(width = Inf)
  
  cat("\n--- Survey completeness ---\n")
  survey_audit %>% count(matched) %>% print()
  
  cat("\n--- Sampling effort by site ---\n")
  survey_effort %>%
    group_by(site) %>%
    summarise(across(starts_with("n_"), sum), .groups = "drop") %>%
    print(n = Inf)
  
  cat("\n--- Sampling effort by site and depth ---\n")
  print(survey_effort, n = Inf)
  
  cat("\n--- Observations by method and researcher ---\n")
  fish_matched %>%
    count(method_original, researcher) %>%
    print(n = Inf)
  
  cat("\n--- Environmental covariates ---\n")
  fish_matched %>%
    distinct(survey_code, depth_m, visibility_m) %>%
    summarise(
      depth_mean = mean(depth_m, na.rm = TRUE),
      depth_sd = sd(depth_m, na.rm = TRUE),
      vis_mean = mean(visibility_m, na.rm = TRUE),
      vis_sd = sd(visibility_m, na.rm = TRUE),
      correlation = cor(depth_m, visibility_m, use = "complete.obs")
    ) %>% print(width = Inf)
  
  
  cat("\n### 02. OVERALL ABUNDANCE ###\n")
  
  cat("\n--- General abundance by method ---\n")
  fish_matched %>%
    group_by(method) %>%
    summarise(
      n = sum(!is.na(total_abundance)),
      mean = mean(total_abundance, na.rm = TRUE),
      sd = sd(total_abundance, na.rm = TRUE),
      median = median(total_abundance, na.rm = TRUE),
      min = min(total_abundance, na.rm = TRUE),
      max = max(total_abundance, na.rm = TRUE),
      n_zero = sum(total_abundance == 0, na.rm = TRUE),
      .groups = "drop"
    ) %>% print(width = Inf)
  
  cat("\n--- Variance-to-mean ratios ---\n")
  fish_matched %>%
    group_by(method) %>%
    summarise(
      mean = mean(total_abundance, na.rm = TRUE),
      variance = var(total_abundance, na.rm = TRUE),
      variance_mean_ratio = variance / mean,
      .groups = "drop"
    ) %>% print()
  
  cat("\n--- Inter-diver variability ---\n")
  uvc_reference %>%
    summarise(
      median_difference = median(diver_abs_difference, na.rm = TRUE),
      mean_difference = mean(diver_abs_difference, na.rm = TRUE),
      max_difference = max(diver_abs_difference, na.rm = TRUE)
    ) %>% print()
  
  cat("\n--- Preliminary agreement with mean UVC abundance ---\n")
  fish_agreement %>%
    group_by(method) %>%
    summarise(
      mean_signed_error = mean(signed_error, na.rm = TRUE),
      mean_absolute_error = mean(absolute_error, na.rm = TRUE),
      median_relative_error = median(relative_error, na.rm = TRUE),
      .groups = "drop"
    ) %>% print(width = Inf)
  
  cat("\n--- Largest abundance observations ---\n")
  fish_matched %>%
    select(survey_code, site, method_original, total_abundance, fusilier) %>%
    slice_max(total_abundance, n = 10, with_ties = FALSE) %>%
    print(n = Inf)
  
  
  cat("\n### 03. ASSEMBLAGE COMPOSITION ###\n")
  
  cat("\n--- Taxonomic coverage and richness ---\n")
  fish_matched %>%
    group_by(method) %>%
    summarise(
      n_incomplete = sum(n_missing_groups > 0),
      n_empty = sum(total_abundance == 0, na.rm = TRUE),
      mean_richness = mean(group_richness, na.rm = TRUE),
      sd_richness = sd(group_richness, na.rm = TRUE),
      median_richness = median(group_richness, na.rm = TRUE),
      .groups = "drop"
    ) %>% print(width = Inf)
  
  cat("\n--- Surveys with incomplete taxonomic coverage ---\n")
  fish_long %>%
    filter(is.na(abundance)) %>%
    distinct(survey_code, fish_group) %>%
    print(n = Inf)
  
  cat("\n--- Surveys with empty assemblages ---\n")
  fish_matched %>%
    filter(total_abundance == 0) %>%
    select(survey_code, site, method_original) %>%
    print(n = Inf)
  
  
  cat("\n### 04. TAXON-SPECIFIC ABUNDANCE ###\n")
  
  cat("\n--- Number of surveys recording each fish group ---\n")
  taxon_audit %>%
    select(fish_group, method, n_surveys_positive) %>%
    pivot_wider(names_from = method, values_from = n_surveys_positive) %>%
    print(n = Inf)
  
  cat("\n--- Taxon eligibility and estimability ---\n")
  print(taxon_eligibility, n = Inf, width = Inf)
  
  cat("\n--- Summary of taxon eligibility ---\n")
  taxon_eligibility %>%
    count(eligible, all_methods_positive) %>%
    print()
  
  cat("\n--- Eligible groups with entirely zero method combinations ---\n")
  taxon_eligibility %>%
    filter(eligible, !all_methods_positive) %>%
    print(n = Inf)
  
  
  cat("\n### 05. DAMSELFISH ABUNDANCE ###\n")
  
  cat("\n--- Damselfish abundance by method ---\n")
  fish_matched %>%
    group_by(method) %>%
    summarise(
      n = sum(!is.na(damselcount)),
      mean = mean(damselcount, na.rm = TRUE),
      sd = sd(damselcount, na.rm = TRUE),
      median = median(damselcount, na.rm = TRUE),
      max = max(damselcount, na.rm = TRUE),
      n_zero = sum(damselcount == 0, na.rm = TRUE),
      .groups = "drop"
    ) %>% print(width = Inf)
  
  cat("\n--- Zero damselfish observations ---\n")
  fish_matched %>%
    filter(damselcount == 0) %>%
    select(survey_code, site, method_original, researcher) %>%
    print(n = Inf)
  
  cat("\n--- Missing damselfish surveys ---\n")
  fish_matched %>%
    filter(is.na(damselcount)) %>%
    distinct(survey_code, site) %>%
    print(n = Inf)
  
})

cat(eda_summaries, sep = "\n")


### 07. SAVE EXPLORATORY OUTPUTS ####

#### A. Descriptive summaries and audits ####

writeLines(eda_summaries, file.path(eda_dir, "descriptive_summaries.txt"))
write_csv(survey_effort, file.path(eda_dir, "survey_effort.csv"))
write_csv(taxon_audit, file.path(eda_dir, "taxon_occurrence.csv"))
write_csv(taxon_eligibility, file.path(eda_dir, "taxon_eligibility.csv"))

#### B. Exploratory plots ####

dir.create(file.path(eda_dir, "plots"), recursive = TRUE, showWarnings = FALSE)

pdf(file.path(eda_dir, "plots", "exploratory_plots.pdf"),
    width = 10, height = 8)

tryCatch({
  print(p_environment)
  print(p_abundance_dist)
  print(p_agreement)
  print(p_relative_error)
  print(p_richness)
  print(p_composition)
  print(p_taxon_occurrence)
  print(p_taxon_dist)
  print(p_damsel_dist)
}, finally = dev.off())

#### C. Environment cleanup ####

rm(eda_summaries, p_environment, p_abundance_dist, p_agreement,
   p_relative_error, p_richness, p_composition, p_taxon_occurrence,
   p_taxon_dist, p_damsel_dist)

cat("\nExploratory analysis complete. Outputs saved to:", eda_dir, "\n")