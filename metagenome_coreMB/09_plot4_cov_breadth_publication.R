# Figure S10 style: genome coverage vs breadth for network MAGs (filtered genome list).
# Retained vs Dropped (coverM Filter): manuscript blues / reds from farrowAndBall palette.
#
# Run from anywhere:
#   Rscript 09_plot4_cov_breadth_publication.R
# Or open in RStudio with wd = 03_CoreMB_NetworkAnalysis.

args <- commandArgs(trailingOnly = FALSE)
idx <- grep("--file=", args)
if (length(idx) > 0) {
  setwd(dirname(normalizePath(sub("^--file=", "", args[idx]))))
}

library(ggplot2)
library(dplyr)

# --- Publication palette: retained = cool blue family, dropped = warm red family ---
# (Darker / more shifted than ST Giles + Incarnadine so they read clearly vs default ggplot hues.)
col_retained <- "#2c7fb8"  # saturated blue
col_dropped  <- "#d95f0e"  # saturated orange
col_text     <- "#444546" # Off-Black

coverm <- read.table(
  "data/coverM_Full_Stats_Filt.txt",
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)
metadata <- read.table(
  "data/sample_metadata.tsv",
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)
genome_info <- read.table(
  "data/Final_Genomes_Summary_wCore.txt",
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  stringsAsFactors = FALSE
)

sample_select <- subset(metadata, Experiment == "xylantimecourse")$Sample
mag_ids <- genome_info$Genome

plot_dat <- coverm %>%
  filter(Sample %in% sample_select, Genome %in% mag_ids) %>%
  mutate(
    filter_label = factor(Filter, levels = c("Retained", "Dropped")),
    # Keep original x-coordinate behavior; only color should reflect filtering.
    coverage_plot = pmax(Coverage, 1e-4),
    breadth_plot = pmax(Breadth, 1e-4)
  )

pal <- c(Retained = col_retained, Dropped = col_dropped)

p <- ggplot(plot_dat, aes(x = coverage_plot, y = breadth_plot, color = filter_label)) +
  geom_point(alpha = 0.42, size = 0.95, stroke = 0) +
  scale_x_log10(
    breaks = c(0.001, 0.01, 0.1, 1, 10, 100, 1000),
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  scale_y_log10(
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1),
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  scale_color_manual(values = pal, name = NULL) +
  labs(
    x = "log10(Coverage)",
    y = "log10(Breadth)",
    title = "Coverage vs. Breadth Relationship"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.text = element_text(color = col_text, size = 9),
    plot.title = element_text(color = col_text, face = "bold"),
    axis.title = element_text(color = col_text),
    axis.text = element_text(color = col_text),
    axis.line = element_line(color = col_text, linewidth = 0.35),
    panel.grid = element_blank()
  )

if (!dir.exists("plots")) dir.create("plots")

out_pdf <- "plots/plot4_cov-v-breadth_filtered.pdf"
ggsave(out_pdf, plot = p, width = 6.2, height = 4.8, dpi = 300, units = "in")
message("Wrote: ", normalizePath(out_pdf))
