# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 1C: distribution of phenotype abundance (genotypes per phenotype).
# Code from 05.analyse_sets/figure_phenotype_abundunce_distribution.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig1c_abundance_distribution.R > stats/fig1c_abundance_distribution.txt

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

# --- notebook cell 1

get_vs_data_de() %>%
    group_by(aa) %>%
    summarise(size = n()) %>%
    ggplot(aes(x = size)) +
    xlab("Phenotype abundance") +
    ylab("Count") +
    geom_histogram(binwidth = 2) +
    theme_linedraw2() +
    theme(axis.title.x = element_text(hjust = 1))

# --- notebook cell 2
ggsave("figures/fig1c_phenotype_abundance_distribution.pdf", width = 2, height = 2)
ggsave("figures/fig1c_phenotype_abundance_distribution.png", width = 2, height = 2)
