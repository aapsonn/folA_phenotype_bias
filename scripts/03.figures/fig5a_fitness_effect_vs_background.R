# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 5A: fitness increase of beneficial mutations vs fitness of the genetic background.
# Code from 11.low10_balanced/figure_fitness_effect_vs_background.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig5a_fitness_effect_vs_background.R > stats/fig5a_fitness_effect_vs_background.txt

# --- notebook cell 0
options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
})

suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/plotting_helpers.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})

out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"

# --- notebook cell 1
get_es_data_de() %>%
    ggplot(aes(x = cut(Fitness_from, breaks = c(-0.51, -0.25, 0, 0.25, 0.5, 0.75, 1, 1.25, 1.4)), y = Fitness_diff)) +
    geom_point(shape = ".", position = position_jitter(width = 0.3, height = 0), color = "grey70") +
    geom_boxplot(outlier.shape = NA, fill = NA) +
    theme_linedraw2() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    xlab("Genetic background fitness") +
    ylab("Fitness increase")

# --- notebook cell 2
ggsave(sprintf("figures/fig5a_fitness_effect_vs_background.pdf"), width = 2.6, height = 2.8)
ggsave(sprintf("figures/fig5a_fitness_effect_vs_background.png"), width = 2.6, height = 2.8)
