### 00. SETUP ####

#### Packages ####
suppressPackageStartupMessages(suppressWarnings({
  library(tidyverse)
  library(janitor)
  library(lubridate)
  library(glmmTMB)
  library(DHARMa)
  library(performance)
  library(emmeans)
  library(vegan)
  library(permute)
  library(patchwork)
  library(dplyr)
}))

set.seed(42)

#### Analysis settings ####
analysis_date <- "2026-12-03"
data_date <- "2026-12-02"

#### Directories ####
raw_dir <- "data/raw"
clean_dir <- "data/clean"
analysis_dir <- file.path("outputs", paste0("Analysis_", analysis_date))

raw_file <- file.path(raw_dir, paste0(data_date, "_S08_360_Fish_MASTER.csv"))

fits_dir <- file.path(analysis_dir, "fits")
plots_dir <- file.path(analysis_dir, "plots")
tables_dir <- file.path(analysis_dir, "tables")
stats_dir <- file.path(analysis_dir, "stats")
summaries_dir <- file.path(analysis_dir, "summaries")
eda_dir <- file.path(analysis_dir, "eda")


invisible(lapply(c(raw_dir, clean_dir, fits_dir, plots_dir, tables_dir,
                   stats_dir, summaries_dir, eda_dir,
                   file.path(plots_dir, c("diagnostics", "manuscript", "supplementary")),
                   file.path(tables_dir, c("manuscript", "supplementary"))),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

dir.create(file.path(eda_dir, "plots"), recursive = TRUE, showWarnings = FALSE)
abundance_summary_dir <- file.path(summaries_dir, "abundance")
assemblage_summary_dir <- file.path(summaries_dir, "assemblage")
taxon_summary_dir <- file.path(summaries_dir, "taxon")
walk(c(abundance_summary_dir, assemblage_summary_dir, taxon_summary_dir),
     dir.create, recursive = TRUE, showWarnings = FALSE)

#### Method definitions ####
methods_raw <- c("BuddyA", "BuddyB", "360 View", "Pan", "Interactive 360")
methods <- c("UVC", "360 View", "Pan", "Interactive 360")
video_methods <- methods[-1]

# tol pallete
method_cols <- c(
  "UVC"      = "#332288",
  "360 View" = "#88CCEE",
  "Pan"      = "#44AA99",
  "Interactive 360" = "#117733"
)


method_cols <- c(
  "UVC"      = "#DFC3A5",
  "360 View" = "#8FA888",
  "Pan"      = "#477F91",
  "Interactive 360"   = "#1F4E6B"
)

decomposition_cols <- c(
  "Non-detection" = "#B48C6A",
  "Lower paired counts" = "#DFC3A5",
  "Higher paired counts" = "#82B8A9",
  "Video-only counts" = "#288773"
)


#### Taxonomic lookup ####

taxon_lookup <- tribble(
  ~fish_group,                 ~common_name,                 ~scientific_name,               ~italicise,
  "parrotfish",                "Parrotfish",                 "Scarinae",                     FALSE,
  "rabbitfish",                "Rabbitfish",                 "Siganidae",                    FALSE,
  "batfish",                   "Batfish",                    "Ephippidae",                   FALSE,
  "butterflyfish",              "Butterflyfish",              "Chaetodontidae",               FALSE,
  "angelfish",                 "Angelfish",                  "Pomacanthidae",                FALSE,
  "fusilier",                  "Fusiliers",                  "Caesionidae",                  FALSE,
  "breams",                    "Breams",                     "Nemipteridae",                 FALSE,
  "cleaner_wrasse",             "Cleaner wrasse",             "Labroides",                    TRUE,
  "thicklip_wrasse",            "Thicklip wrasse",            "Hemigymnus",                   TRUE,
  "red_breast_wrasse",          "Red-breast wrasse",          "Cheilinus fasciatus",          TRUE,
  "slingjaw",                  "Slingjaw wrasse",            "Epibulus insidiator",          TRUE,
  "sweetlips",                 "Sweetlips",                  "Plectorhinchinae",             FALSE,
  "squirrelfish_soldierfish",   "Squirrelfish / soldierfish", "Holocentridae",                FALSE,
  "triggerfish",               "Triggerfish",                "Balistidae",                   FALSE,
  "ray",                       "Rays",                       "Batoidea",                     FALSE,
  "porcupine_puffer",           "Porcupinefish / pufferfish", "Diodontidae / Tetraodontidae", FALSE,
  "snapper",                   "Snapper",                    "Lutjanidae",                   FALSE,
  "eel",                       "Moray eels",                 "Muraenidae",                   FALSE,
  "trevally",                   "Trevally",                   "Carangidae",                   FALSE,
  "emperorfish",               "Emperorfish",                "Lethrinidae",                  FALSE,
  "grouper",                   "Grouper",                    "Epinephelidae",                FALSE,
  "mackerels",                 "Mackerels",                  "Scombridae",                   FALSE,
  "barracuda",                 "Barracuda",                  "Sphyraenidae",                 FALSE,
  "damselfish",                "Damselfish",                 "Pomacentridae",                FALSE
)

#### Taxonomic label helpers ####

taxon_common <- set_names(taxon_lookup$common_name, taxon_lookup$fish_group)
taxon_scientific <- set_names(taxon_lookup$scientific_name, taxon_lookup$fish_group)

taxon_labels <- function(x) {
  idx <- match(x, taxon_lookup$fish_group)
  scientific <- taxon_lookup$scientific_name[idx]
  parse(text = if_else(taxon_lookup$italicise[idx],
                       paste0("italic('", scientific, "')"),
                       paste0("'", scientific, "'")))
}

# method_cols <- c(
#   "UVC"             = "#91AD98",
#   "360 View"        = "#629E89",
#   "Pan"             = "#288773",
#   "Interactive 360" = "#145447"
# )
#### Plot settings ####
theme_manuscript <- theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    plot.tag = element_text(face = "bold")
  )

theme_set(theme_manuscript)

#### Publication dimensions ####

figure_width <- 7.2
half_page_height <- 4.5
full_page_height <- 8
figure_dpi <- 600

#### Figure export helper ####
save_figure <- function(plot,
                        filename,
                        size = c("half", "full"),
                        width = figure_width,
                        dir = plots_dir,
                        dpi = figure_dpi,
                        height = NULL,
                        bg = "white") {
  
  size <- match.arg(size)
  if (is.null(height)) height <- if (size == "half") half_page_height 
      else full_page_height
  
  png_path <- file.path(dir, paste0(filename, ".png"))
  pdf_path <- file.path(dir, paste0(filename, ".pdf"))
  
  ggsave(filename = png_path,plot = plot,
         width = width,height = height,
         units = "in", dpi = dpi, bg = bg)
  ggsave(filename = pdf_path, plot = plot, width = width,
         height = height, units = "in", bg = bg, device = "pdf")
}


### SESSION INFO AND CITATIONS ####

#### Session information ####

sessionInfo()
writeLines(capture.output(sessionInfo()), file.path(stats_dir, "session_info.txt"))

#### R and package citations ####

citation_packages <- c(
  "janitor", "lubridate", "readxl", "glmmTMB", "DHARMa",
  "performance", "emmeans", "vegan", "patchwork", "tidyverse",
  "mvabund", "dplyr", "sandwich", "lmtest"
)

writeLines(capture.output({
  print(citation(), style = "text")
  
  for (pkg in citation_packages) {
    cat("\n\n###", pkg, "- version", as.character(packageVersion(pkg)), "###\n")
    print(citation(pkg), style = "text")
  }
}), file.path(stats_dir, "citations.txt"))

rm(citation_packages, pkg)

