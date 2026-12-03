### 01. FIGURE SETUP ####

manuscript_plots <- file.path(plots_dir, "manuscript")
supplementary_plots <- file.path(plots_dir, "supplementary")


### 02. FIGURE 2: GENERAL FISH ABUNDANCE ####

abundance_trans <- scales::pseudo_log_trans(sigma = 1, base = 10)
abundance_breaks <- c(0, 10, 100, 1000)
abundance_max <- max(c(abundance_paired$uvc, abundance_paired$video), na.rm = TRUE)
#### A. Observed abundance ####

p2a <- ggplot(fish_matched, aes(method, total_abundance, colour = method)) +
  geom_boxplot(aes(fill = method), alpha = 0.15, width = 0.55,
               outlier.shape = NA, linewidth = 0.5) +
  geom_jitter(width = 0.14, height = 0, alpha = 0.5, size = 1.2) +
  scale_colour_manual(values = method_cols) +
  scale_fill_manual(values = method_cols) +
  scale_y_continuous(breaks = seq(0, 500, 50)) +
  scale_x_discrete(labels = c("Interactive 360" = "Interactive\n360"),
                   expand = expansion(add = 0.6)) +
  coord_cartesian(ylim = c(0, 500)) +
  labs(x = NULL, y = "Observed abundance") +
  theme(legend.position = "none")

#### B. Paired abundance agreement ####

p2b <- ggplot(abundance_paired, aes(uvc, video, colour = method)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              colour = "grey45", linewidth = 0.5) +
  geom_point(size = 1.2, alpha = 0.7) +
  facet_wrap(~method, nrow = 1) +
  scale_colour_manual(values = method_cols) +
  scale_x_continuous(transform = abundance_trans, breaks = c(0, 10, 100, 1000)) +
  scale_y_continuous(transform = abundance_trans, breaks = c(0, 10, 100, 1000)) +
  expand_limits(x = c(0, abundance_max), y = c(0, abundance_max)) +
  labs(x = "Mean UVC abundance", y = "Video abundance") +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 8),
    axis.text = element_text(size = 8),
    panel.spacing = unit(0.7, "lines")
  )

#### C. Model-estimated abundance ratios ####

p2c <- abundance_contrasts %>%
  filter(comparison == "Video vs UVC") %>%
  mutate(method = factor(str_remove(contrast, " / UVC$"),
                         levels = rev(video_methods))) %>%
  ggplot(aes(ratio, method, colour = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45") +
  geom_errorbar(aes(xmin = lower, xmax = upper),
                orientation = "y", width = 0.15, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_colour_manual(values = method_cols) +
  scale_x_continuous(breaks = seq(0, 1, 0.25),
                     labels = scales::label_percent()) +
  scale_y_discrete(labels = c("Interactive 360" = "Interactive\n360")) +
  expand_limits(x = c(0, 1)) +
  labs(x = "Estimated abundance (% of UVC)", y = NULL) +
  theme(legend.position = "none")

#### D. Combined figure ####

fig2 <- (p2a | (patchwork::free(p2b, side = "l") / p2c)) +
  plot_layout(widths = c(0.8, 1.2)) +
  plot_annotation(tag_levels = "a")

fig2

save_figure(fig2, "Fig02_Abundance", size = "half", dir = manuscript_plots)

### 03. FIGURE 3: ASSEMBLAGE COMPOSITION ####

#### A. NMDS ordination ####

p3a <- ggplot(assemblage_scores, aes(NMDS1, NMDS2, colour = method)) +
  stat_ellipse(aes(fill = method), geom = "polygon",
               level = 0.68, alpha = 0.05, colour = NA) +
  stat_ellipse(level = 0.68, linewidth = 0.7) +
  geom_point(size = 1.2, alpha = 0.6) +
  geom_point(
    data = assemblage_scores %>%
      group_by(method) %>%
      summarise(across(c(NMDS1, NMDS2), mean), .groups = "drop"),
    aes(fill = method),
    shape = 23, size = 2.5, colour = "black", stroke = 0.4) +
  annotate("text", x = Inf, y = Inf,
           label = sprintf("Stress = %.3f", community_nmds$stress),
           hjust = 1.1, vjust = 1.5, size = 3) +
  scale_colour_manual(values = method_cols) +
  scale_fill_manual(values = method_cols, guide = "none") +
  coord_equal() +
  labs(x = "NMDS1", y = "NMDS2", colour = NULL)

#### B. Paired assemblage similarity ####

agreement_cols <- c(method_cols, "UVC inter-diver" = method_cols[["UVC"]])

p3b <- bind_rows(assemblage_paired, assemblage_diver) %>%
  mutate(
    method = factor(method, levels = rev(c("UVC inter-diver", video_methods))),
    similarity = (1 - dissimilarity) * 100
  ) %>%
  ggplot(aes(similarity, method, colour = method)) +
  geom_jitter(height = 0.12, width = 0, size = 1.2, alpha = 0.3) +
  stat_summary(
    fun = median, fun.min = ~quantile(.x, 0.25), fun.max = ~quantile(.x, 0.75),
    geom = "errorbar", orientation = "y", width = 0.12, linewidth = 0.8
  ) +
  stat_summary(
    aes(fill = method), fun = median, geom = "point",
    shape = 23, size = 2.5, colour = "black", stroke = 0.5
  ) +
  scale_fill_manual(values = agreement_cols, guide = "none") +
  scale_colour_manual(values = agreement_cols, guide = "none") +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 100),
                     labels = ~paste0(.x, "%")) +
  scale_y_discrete(labels = c("UVC inter-diver" = "Between\ndivers",
                              "Interactive 360" = "Interactive\n360")) +
  labs(x = "Assemblage similarity", y = NULL) +
  theme(aspect.ratio = 1)

#### C. Combined figure ####

fig3 <- (p3a | p3b) +
  plot_layout(widths = c(1.5, 1), guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.key.width = unit(0.6, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0, "pt"),
    plot.margin = margin(5, 5, 5, 5)
  )

fig3

save_figure(fig3, "Fig03_Assemblage", size = "half",
            height = 3.8, dir = manuscript_plots)



### 04. FIGURE 4: TAXON ABUNDANCE DECOMPOSITION ####

#### A. Taxon ordering ####

# Retain original ecological ordering for eligible taxa.
decomposition_order <- rev(c(
  "damselfish",
  fish_groups[fish_groups %in% filter(taxon_eligibility, eligible)$fish_group]
))

# Alternative: order by mean net abundance discrepancy.
# decomposition_order <- taxon_decomposition %>%
#   semi_join(filter(taxon_eligibility, eligible), by = "fish_group") %>%
#   group_by(fish_group) %>%
#   summarise(mean_difference = mean(net_difference), .groups = "drop") %>%
#   arrange(desc(mean_difference)) %>%
#   pull(fish_group) %>%
#   as.character()
# decomposition_order <- c("damselfish", decomposition_order)

#### B. Abundance decomposition ####

fig4 <- taxon_decomposition %>%
  filter(fish_group %in% decomposition_order) %>%
  mutate(
    fish_group = factor(fish_group, levels = decomposition_order),
    method = factor(method, levels = video_methods)
  ) %>%
  ggplot(aes(y = fish_group)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "grey45", linewidth = 0.5) +
  geom_hline(yintercept = length(decomposition_order) - 0.5,
             colour = "grey75", linewidth = 0.4) +
  geom_col(
    data = ~.x %>%
      pivot_longer(c(missed, joint_lower, joint_higher, video_only),
                   names_to = "component", values_to = "difference") %>%
      mutate(component = factor(
        component,
        levels = c("missed", "joint_lower", "video_only", "joint_higher"),
        labels = names(decomposition_cols)[c(1, 2, 4, 3)]
      )),
    aes(x = difference, fill = component),
    width = 0.5, colour = "white", linewidth = 0.2
  ) +
  geom_point(aes(x = net_difference, shape = "Net difference"),
             size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
  facet_wrap(~method, nrow = 1) +
  scale_fill_manual(values = decomposition_cols,
                    breaks = names(decomposition_cols)) +
  scale_shape_manual(values = c("Net difference" = 23)) +
  scale_y_discrete(labels = taxon_labels) +
  scale_x_continuous(
    breaks = c(-100, -50, 0, 50),
    labels = ~if_else(.x > 0, paste0("+", .x, "%"), paste0(.x, "%"))
  ) +
  expand_limits(x = c(-100, 50)) +
  labs(x = "Abundance difference (% of UVC)", y = NULL,
       fill = NULL, shape = NULL) +
  guides(
    fill = guide_legend(nrow = 2, order = 1, byrow = TRUE),
    shape = guide_legend(order = 2)
  ) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.35, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 9),
    axis.title.x = element_text(margin = margin(t = 5)),
    strip.text = element_text(size = 10),
    panel.spacing = unit(0.7, "lines"),
    plot.margin = margin(5, 5, 5, 5)
  )

fig4

save_figure(fig4, "Fig04_Taxon_Decomposition",
            size = "full", dir = manuscript_plots)



##


#### B. Abundance decomposition: vertical alternative ####

fig4_vertical <- taxon_decomposition %>%
  filter(fish_group %in% decomposition_order) %>%
  mutate(
    fish_group = factor(fish_group, levels = rev(decomposition_order)),
    method = factor(method, levels = video_methods)
  ) %>%
  ggplot(aes(x = fish_group)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey45", linewidth = 0.5) +
  geom_vline(xintercept = 1.5, colour = "grey75", linewidth = 0.4) +
  geom_col(
    data = ~.x %>%
      pivot_longer(c(missed, joint_lower, joint_higher, video_only),
                   names_to = "component", values_to = "difference") %>%
      mutate(component = factor(
        component,
        levels = c("missed", "joint_lower", "video_only", "joint_higher"),
        labels = names(decomposition_cols)[c(1, 2, 4, 3)]
      )),
    aes(y = difference, fill = component),
    width = 0.65, colour = "white", linewidth = 0.2
  ) +
  geom_point(aes(y = net_difference, shape = "Net difference"),
             size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
  facet_wrap(~method, ncol = 1) +
  scale_fill_manual(values = decomposition_cols,
                    breaks = names(decomposition_cols)) +
  scale_shape_manual(values = c("Net difference" = 23)) +
  scale_x_discrete(labels = taxon_labels) +
  scale_y_continuous(
    breaks = c(-100, -50, 0, 50),
    labels = ~paste0(.x, "%")
  ) +
  expand_limits(y = c(-100, 50)) +
  labs(x = NULL, y = "Abundance difference (% of UVC)",
       fill = NULL, shape = NULL) +
  guides(
    fill = guide_legend(nrow = 2, order = 1, byrow = TRUE),
    shape = guide_legend(order = 2)
  ) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    legend.key.size = unit(0.35, "cm"),
    legend.margin = margin(0),
    legend.box.spacing = unit(2, "pt"),
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(size = 10),
    panel.spacing = unit(0.7, "lines"),
    plot.margin = margin(5, 5, 5, 5)
  )

fig4_vertical

save_figure(fig4_vertical, "Fig04_Taxon_Decomposition_vertical",
            size = "full", dir = manuscript_plots)



### 04. FIGURE 5: TAXON-SPECIFIC BIASES ####
# nvm

### 05. SUPPLEMENTARY FIGURES ####
#### A. Figure S1: Fish-group occurrence across survey methods ####

p_taxon_occurrence <- bind_rows(
  taxon_audit %>%
    select(fish_group, method, n_surveys_positive),
  damsel_paired %>%
    distinct(survey_code, uvc) %>%
    summarise(n_surveys_positive = sum(uvc > 0)) %>%
    mutate(fish_group = "damselfish", method = "UVC"),
  damsel_paired %>%
    group_by(method) %>%
    summarise(n_surveys_positive = sum(video > 0), .groups = "drop") %>%
    mutate(fish_group = "damselfish")
) %>%
  mutate(
    fish_group = factor(fish_group, levels = rev(c("damselfish", fish_groups))),
    method = factor(method, levels = methods)
  ) %>%
  ggplot(aes(method, fish_group, fill = n_surveys_positive)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(
    label = n_surveys_positive,
    colour = n_surveys_positive > n_distinct(fish_matched$survey_code) * 0.65
  ), size = 3.5) +
  geom_hline(yintercept = length(fish_groups) + 0.5,
             colour = "grey65", linewidth = 0.5) +
  scale_fill_gradient(
    low = "#F2F2F2", high = "#288773",
    limits = c(0, n_distinct(fish_matched$survey_code)),
    name = "Surveys"
  ) +
  scale_colour_manual(values = c("FALSE" = "#333333", "TRUE" = "white"),
                      guide = "none") +
  scale_y_discrete(labels = taxon_labels) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  coord_fixed(ratio = 0.4) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold"),
    legend.position = "right",
    legend.key.height = unit(1, "cm")
  )

p_taxon_occurrence

save_figure(p_taxon_occurrence, "Fig_S1_taxon_occurrence",
            size = "full", dir = supplementary_plots)
