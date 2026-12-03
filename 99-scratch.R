fish_matched %>%
  mutate(abundance = rowSums(pick(total_abundance, damselcount), na.rm = TRUE)) %>%
  group_by(method) %>%
  summarise(
    n = n(),
    total = sum(abundance),
    mean = mean(abundance),
    sd = sd(abundance),
    .groups = "drop"
  )
### 05. FIGURE 5: TAXON-SPECIFIC ABUNDANCE RATIOS ####
# not using 

#### A. Prepare model estimates ####

taxon_ratio_plot <- bind_rows(
  taxon_contrasts %>% mutate(p_plot = p_fdr),
  damsel_contrasts %>%
    filter(comparison == "Video vs UVC") %>%
    mutate(fish_group = "damselfish", p_plot = p_adjusted)
) %>%
  mutate(
    fish_group = factor(fish_group, levels = rev(c("damselfish", fish_groups))),
    method = factor(str_remove(contrast, " / UVC$"), levels = video_methods),
    label = paste0(round(ratio * 100), "%", if_else(p_plot < 0.05, "*", "")),
    significance = if_else(p_plot < 0.05, "bold", "plain")
  )

#### B. Model-estimated abundance heatmap ####

fig5 <- ggplot(taxon_ratio_plot, aes(method, fish_group, fill = ratio)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label, colour = ratio > 0.65,
                fontface = significance), size = 3.4) +
  geom_hline(
    yintercept = n_distinct(taxon_ratio_plot$fish_group) - 0.5,
    colour = "grey65", linewidth = 0.5
  ) +
  scale_fill_gradient(
    low = "#F2F2F2", high = "#288773",
    limits = c(0, 1), breaks = seq(0, 1, 0.25),
    labels = scales::label_percent()
  ) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"),
                      guide = "none") +
  scale_y_discrete(labels = taxon_labels) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, fill = "Estimated abundance\n(% of UVC)") +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 9),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 10),
    plot.margin = margin(5, 5, 5, 5)
  )

fig5

save_figure(fig5, "Fig05_Taxon_Abundance_Ratios",
            size = "half", dir = manuscript_plots)

