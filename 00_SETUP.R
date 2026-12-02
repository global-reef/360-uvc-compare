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
analysis_date <- "2026-12-02"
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

#### Method definitions ####
methods_raw <- c("BuddyA", "BuddyB", "360 View", "Pan", "Interactive 360")
methods <- c("UVC", "360 View", "Pan", "Interactive 360")
video_methods <- methods[-1]

method_cols <- c(
  "UVC" = "#555555",
  "360 View" = "#D18B59",
  "Pan" = "#468A9A",
  "Interactive 360" = "#7565A5"
)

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
                        bg = "white") {
  
  size <- match.arg(size)
  height <- if (size == "half") half_page_height else full_page_height
  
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

