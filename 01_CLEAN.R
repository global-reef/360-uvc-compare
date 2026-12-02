### 01. IMPORT AND CLEAN ####

#### Import ####
fish_raw <- read_csv(raw_file, show_col_types = FALSE) %>%
  clean_names() %>%
  mutate(across(where(is.character), str_squish)) %>%
  select(-total_abundance_n) %>% 
  mutate(survey_code = if_else(site == "South West" & survey_code == "WR04", "SW04", survey_code))

dim(fish_raw)
glimpse(fish_raw)

#### Fish groups ####
fish_groups <- c(
  "parrotfish", "rabbitfish", "batfish", "butterflyfish",
  "angelfish", "fusilier", "breams", "cleaner_wrasse",
  "thicklip_wrasse", "red_breast_wrasse", "slingjaw",
  "sweetlips", "squirrelfish_soldierfish", "triggerfish",
  "ray", "porcupine_puffer", "snapper", "eel", "trevally",
  "emperorfish", "grouper", "mackerels", "barracuda"
)

#### Raw data audit ####
fish_raw %>% count(method, researcher)
fish_raw %>% count(site, method)

fish_raw %>%
  summarise(across(everything(), ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "missing") %>%
  filter(missing > 0)

#### Survey completeness ####
survey_audit <- fish_raw %>%
  filter(!is.na(survey_code), survey_code != "REMOVE") %>%
  group_by(survey_code) %>%
  summarise(
    site = first(site),
    n_obs = n(),
    n_methods = n_distinct(method),
    matched = identical(sort(method, na.last = TRUE), sort(methods_raw)),
    .groups = "drop"
  )

survey_audit %>% count(matched)
survey_audit %>% count(site, matched)
survey_audit %>% filter(!matched)

#### Matched surveys ####
# Restrict analysis to surveys with all five original observations.
# Newly reconciled surveys are included automatically.
fish_matched <- fish_raw %>%
  semi_join(filter(survey_audit, matched), by = "survey_code")

#### Metadata consistency ####
fish_matched %>%
  group_by(survey_code) %>%
  summarise(across(c(site, date, depth_m, visibility_m, time_of_day),
                   n_distinct), .groups = "drop") %>%
  filter(if_any(-survey_code, ~ .x > 1))

#### Missing fish counts ####
fish_matched %>%
  select(survey_code, method, all_of(fish_groups), damselcount) %>%
  pivot_longer(-c(survey_code, method),
               names_to = "fish_group", values_to = "abundance") %>%
  filter(is.na(abundance))

#### Standardise missing counts ####
# Maintain equivalent taxonomic coverage across methods within each survey.
fish_matched <- fish_matched %>%
  group_by(survey_code) %>%
  mutate(across(all_of(c(fish_groups, "damselcount")),
                ~ if (anyNA(.x)) NA_real_ else .x)) %>%
  ungroup()

#### Calculate abundance and richness ####
fish_matched <- fish_matched %>%
  mutate(
    n_missing_groups = rowSums(is.na(across(all_of(fish_groups)))),
    total_abundance = rowSums(across(all_of(fish_groups)), na.rm = TRUE),
    group_richness = rowSums(across(all_of(fish_groups)) > 0, na.rm = TRUE),
    total_abundance = if_else(n_missing_groups == length(fish_groups), NA_real_, total_abundance),
    group_richness = if_else(n_missing_groups == length(fish_groups), NA_real_, group_richness)
  )

#### Standardise metadata ####
fish_matched <- fish_matched %>%
  mutate(
    date = mdy(date),
    depth_m = parse_number(depth_m),
    site = factor(site),
    current = factor(current),
    observation_id = paste(survey_code, method, sep = "_"),
    method_original = method,
    method = factor(if_else(method %in% c("BuddyA", "BuddyB"), "UVC", method),
                    levels = methods)
  )

#### Long-format data ####
fish_long <- fish_matched %>%
  pivot_longer(all_of(fish_groups),
               names_to = "fish_group", values_to = "abundance") %>%
  mutate(fish_group = factor(fish_group, levels = fish_groups))

str(fish_long)

#### Final checks ####
fish_matched %>% count(method)
fish_matched %>% count(site, survey_code)
fish_matched %>% distinct(depth_m) %>% arrange(depth_m)
fish_matched %>% summarise(across(c(depth_m, visibility_m), ~ sum(is.na(.x))))

#### Save clean data ####
write_csv(fish_matched, file.path(clean_dir, paste0(data_date, "_fish_matched.csv")))
write_csv(fish_long, file.path(clean_dir, paste0(data_date, "_fish_long.csv")))
write_csv(survey_audit, file.path(eda_dir, "survey_completeness.csv"))
