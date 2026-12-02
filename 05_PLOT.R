### SUPPLEMENTARY FIGURES ####

#### Fish-group occurrence across survey methods ####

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
  coord_fixed(ratio = 0.4) +
  theme_manuscript +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold"),
    legend.position = "right",
    legend.key.height = unit(1, "cm")
  )

p_taxon_occurrence

save_figure(p_taxon_occurrence, "Fig_S1_taxon_occurrence",
            size = "full", dir = file.path(plots_dir, "supplementary"))